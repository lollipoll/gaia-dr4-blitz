"""Wave 4 Launch-Ready Runner: Measure Isolated Dark-Lens Masses via Gaia DR4 Astrometric Microlensing.

Once Gaia DR4 DataLink is live (Dec 2+), iterates over the highest-priority long-timescale
microlensing events (t_E >= 40 d — prime isolated BH/NS pool!) and short-timescale bright
events (t_E <= 10 d — free-floating planet pool!) from `gaia_dr3_vari_microlensing.parquet`,
downloads DR4 epoch astrometry, fits exact Einstein radii theta_E + dark-lens mass estimates,
and flags significant detections (SNR >= 5, dChi2 >= 30).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

sys.path.insert(0, str(Path(__file__).resolve().parent))
import astrometric_orbit_engine as eng
import wave1_launch_sweep as w1
import wave4_microlensing_engine as ml

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
WAVE4_DIR = ROOT / "data" / "wave4"
# Gaia DR4 relative_time_day origin is J2017.5 TCB = JD 2457936.875 = Gaia-day 2739.375
DR4_REF_GDAY = 2739.375


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 4 Gaia DR4 Astrometric Microlensing Sweep")
    parser.add_argument("--min-te", type=float, default=40.0, help="Min Einstein timescale t_E [days] for BH/NS pool")
    parser.add_argument("--max-targets", type=int, default=60)
    args = parser.parse_args()

    p_master = WAVE4_DIR / "wave4_master_targets.parquet"
    if p_master.exists():
        phys_cat = pd.read_parquet(p_master)
        # Exclude fitter-bound variables (te >= 750) and known AGN/Em*/AGB/LPV impostors
        bad_sim = phys_cat.get("simbad_top30_match", pd.Series("", index=phys_cat.index)).astype(str).str.contains(r"\(AGN\)|\(Em\*\)|\(AB\?\)|\(LP\?\)|\(YSO", regex=True, na=False)
        targets = phys_cat[(phys_cat["te"] >= args.min_te) & (phys_cat["te"] < 750.0) & (~bad_sim)].head(args.max_targets)
    else:
        cat = pd.read_parquet(WAVE4_DIR / "gaia_dr3_vari_microlensing.parquet")
        phys_cat = cat[(cat["te"] >= args.min_te) & (cat["te"] <= 800.0) & (cat["u0"] <= 2.0) & (cat["phot_g_mean_mag"] < 19.8)].copy()
        phys_cat["priority_score"] = phys_cat["te"] * np.clip(phys_cat["ruwe"].fillna(1.0), 1.0, 5.0) / np.maximum(1.0, 10.0 ** (0.2 * (phys_cat["phot_g_mean_mag"] - 16.0)))
        targets = phys_cat.sort_values("priority_score", ascending=False).head(args.max_targets)
    print(f"Selected {len(targets)} physical long-timescale (t_E >= {args.min_te} d, u0 <= 2) microlensing events for DR4 DataLink epoch astrometry.")

    results = []
    for row in targets.itertuples(index=False):
        sid = int(row.source_id)
        xml_out = WAVE4_DIR / "datalink" / f"dr4_epoch_{sid}.xml"
        if not xml_out.exists():
            try:
                w1.fetch_dr4_datalink_epoch_astrometry(sid, xml_out)
                time.sleep(0.35)
            except Exception as exc:
                print(f"  [SKIP {sid}]: {exc}")
                continue
        try:
            df = Table.read(xml_out, format="votable").to_pandas()
            ed = eng.load_source_from_gaiasupdate(df, sid)
            t0_rel_day = float(row.t0) - DR4_REF_GDAY
            fit = ml.fit_astrometric_microlensing(ed, t0_day=t0_rel_day, t_e_day=float(row.te), u0=float(row.u0), refine_phot_params=True)
            mass = ml.estimate_lens_mass_msun(fit["theta_e_mas"])
            rec = {
                "source_id": sid,
                "ra": float(row.ra),
                "dec": float(row.dec),
                "phot_g_mean_mag": float(row.phot_g_mean_mag),
                "dr3_te_day": float(row.te),
                "dr3_u0": float(row.u0),
                "dr3_fs0": float(row.fs0) if pd.notna(row.fs0) else None,
                "fit": {k: v for k, v in fit.items() if k not in ("resid_mas", "lens_al_mas")},
                "mass_estimate": mass,
                "significant_astrometric_lens": bool(fit["theta_e_snr"] >= 5.0 and fit["delta_chi2_vs_single"] >= 30.0),
            }
            results.append(rec)
            tag = "HIT!" if rec["significant_astrometric_lens"] else "null"
            print(f"  [{tag:4s}] sid={sid} tE={row.te:.1f}d -> theta_E={fit['theta_e_mas']:.2f}±{fit['theta_e_err_mas']:.2f} mas (SNR={fit['theta_e_snr']:.1f}, dChi2={fit['delta_chi2_vs_single']:.1f})")
        except Exception as exc:
            print(f"  [ERR {sid}]: {exc}")

    out = WAVE4_DIR / f"wave4_microlensing_results_{datetime.now(timezone.utc).strftime('%Y%m%d_%H%M')}.json"
    out.write_text(json.dumps({"utc": datetime.now(timezone.utc).isoformat(), "results": results}, indent=2) + "\n", encoding="utf-8")
    print(f"Wave 4 sweep complete -> {out}")


if __name__ == "__main__":
    main()
