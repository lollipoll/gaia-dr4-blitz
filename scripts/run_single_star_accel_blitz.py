"""Dedicated Single-Star `<50 pc` Cold-Jupiter Blitz on non-official curved Gaia DR4 accelerators.

Takes the ultra-clean single-star, on-MS, SIMBAD-scrubbed `nss_acceleration_astro` survivors
(`dr4_clean_single_star_accelerators.parquet`), fetches validated live DR4 epoch astrometry
(1-by-1 so ESA DataLink never times out), runs our full vetted Keplerian + Skeptic + archival RV
worker (`wave1_full_sweep._refit_and_audit_worker`), saves a manifest, and builds contact sheets.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
SCRIPTS = ROOT / "scripts"
WAVE1_DIR = ROOT / "data" / "wave1"
LOGS = ROOT / "logs"
PY = str(ROOT / ".venv" / "bin" / "python")
sys.path.insert(0, str(SCRIPTS))

import wave1_full_sweep as w1
import wave1_launch_sweep as probe_mod
import wave1_rank_candidates as ranker


def main() -> None:
    parser = argparse.ArgumentParser(description="Single-Star <50pc Cold-Jupiter DR4 Epoch Blitz")
    parser.add_argument("--max-targets", type=int, default=20)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--skip-manifest", type=str, default="", help="Skip source_ids already audited in this manifest JSON")
    args = parser.parse_args()

    in_path = WAVE1_DIR / "dr4_clean_single_star_accelerators.parquet"
    df = pd.read_parquet(in_path)
    # Exclude already-known exoplanet hosts & SIMBAD "Pl" tags
    is_pl_simbad = df["simbad_otypes"].fillna("").str.contains("Pl", regex=False)
    df = df[(~df["is_known_exo_host"]) & (~is_pl_simbad)].copy()

    if args.skip_manifest and Path(args.skip_manifest).exists():
        prev = json.loads(Path(args.skip_manifest).read_text(encoding="utf-8"))
        done_ids = {int(r["source_id"]) for r in prev.get("results", []) if r.get("tier") not in (None, "ERROR")}
        df = df[~df["source_id"].astype("int64").isin(done_ids)].copy()
        print(f"Skipped {len(done_ids)} already-audited targets from {Path(args.skip_manifest).name}; {len(df)} remaining.")

    # Prioritize shorter resolvable curvature periods (p_est_yr <= 10.5 yr) FIRST, then bright high-sig!
    df["short_curve"] = df["p_est_yr"].between(2.5, 10.5)
    df = df.sort_values(["short_curve", "significance"], ascending=[False, False]).reset_index(drop=True)
    shortlist = df.head(args.max_targets).copy()

    pass_id = f"single_accel_{datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')}_{os.getpid()}"
    print(f"=== Single-Star <50pc Cold-Jupiter Blitz (pass={pass_id}) — {len(shortlist)} targets ===")
    for i, r in shortlist.iterrows():
        print(
            f"  [{i+1:2d}] sid={int(r['source_id'])} ({r['simbad_id'] or 'unnamed':22s}) "
            f"d={1000.0/r['parallax']:.1f}pc G={r['phot_g_mean_mag']:.2f} "
            f"acc={r['acc_au_yr2']:.4f}AU/yr2 p_est={r['p_est_yr']:.1f}yr sig={r['significance']:.1f}"
        )

    sids = [int(x) for x in shortlist["source_id"].tolist()]
    print(f"\nPhase 1: Fetching live DR4 epoch astrometry (batch_size=1) for {len(sids)} targets...")
    dl_report = probe_mod.fetch_dr4_epoch_astrometry_batch(
        sids,
        WAVE1_DIR / "datalink",
        batch_size=1,
        pause_s=0.4,
        quiet=False,
    )
    print(f"  DataLink summary: {dl_report['counts']}")

    tasks: list[dict[str, Any]] = []
    used_labels: set[str] = set()
    for row in shortlist.to_dict(orient="records"):
        sid = int(row["source_id"])
        outcome = dl_report["outcomes"].get(sid, {})
        if outcome.get("status") not in ("CACHED_VALID", "DOWNLOADED_VALID"):
            print(f"  [SKIP] {sid}: {outcome.get('status')} {outcome.get('error', '')[:100]}")
            continue
        plx = float(row["parallax"])
        gmag = float(row["phot_g_mean_mag"])
        bprp = float(row["bp_rp"]) if pd.notna(row["bp_rp"]) else 1.2
        abs_g = gmag + 5.0 * np.log10(max(plx, 0.1) / 100.0)
        m1 = float(ranker.estimate_primary_mass_msun(abs_g, bprp))
        p_est_day = float(row["p_est_yr"]) * 365.25 if pd.notna(row["p_est_yr"]) else 2200.0
        p_seed = float(np.clip(p_est_day, 500.0, 5000.0))
        label = w1._make_candidate_label("W1", "1A_PLANET", sid, "ACCEL_DIRECT", p_seed, used_labels)
        task_key = w1._make_task_key("1A_PLANET", "ACCEL_DIRECT", sid, p_seed)
        tasks.append(
            {
                "pass_id": pass_id,
                "task_key": task_key,
                "source_branch": "ACCEL_DIRECT",
                "source_id": sid,
                "dr3_source_id": None,
                "prong": "1A_PLANET",
                "is_sniper": False,
                "is_control": False,
                "dr4_official_ok": True,
                "label": label,
                "ra": float(row["ra"]),
                "dec": float(row["dec"]),
                "phot_g_mean_mag": gmag,
                "bp_rp": bprp,
                "m1_est_msun": m1,
                "period_day": p_seed,
                "xml_path": outcome["xml_path"],
            }
        )

    out_manifest = WAVE1_DIR / f"wave1_live_results_{pass_id}.json"
    results: list[dict[str, Any]] = []

    def _save(status_str: str) -> None:
        payload = {
            "pass_id": pass_id,
            "status": status_str,
            "utc": datetime.now(timezone.utc).isoformat(),
            "config": {"branch": "SINGLE_STAR_ACCEL_DIRECT", "max_targets": args.max_targets},
            "funnel": {
                "shortlisted": len(shortlist),
                "datalink_counts": dl_report["counts"],
                "audited": len(results),
                "tier_counts": dict(Counter(r.get("tier", "UNKNOWN") for r in results)),
            },
            "results": results,
        }
        w1._atomic_write_json(out_manifest, payload)

    print(f"\nPhase 2: Running full Keplerian + Skeptic + Archival RV audit on {len(tasks)} targets (workers={args.workers})...")
    _save("RUNNING")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(w1._refit_and_audit_worker, t): t for t in tasks}
        for fut in as_completed(futs):
            t = futs[fut]
            try:
                res = fut.result()
            except Exception as exc:
                res = {
                    "task_key": t["task_key"],
                    "source_id": t["source_id"],
                    "label": t["label"],
                    "prong": "1A_PLANET",
                    "tier": "ERROR",
                    "error": str(exc)[:300],
                }
            results.append(res)
            _save("RUNNING")
            kep = res.get("keplerian", {})
            dm = kep.get("dark_mass", {})
            print(
                f"  [{res.get('tier','?'):28s}] {res.get('label')} | "
                f"P={kep.get('period_day',0):.1f}d M2={dm.get('m2_mjup',0):.2f}MJ "
                f"dChi2={res.get('delta_chi2',0):.1f} dChi2_vs_acc={res.get('delta_chi2_vs_acc',0):.1f} "
                f"| {res.get('tier_reasons',[])}"
            )

    _save("DONE")
    counts = Counter(r.get("tier", "UNKNOWN") for r in results)
    print(f"\n=== DONE! Funnel: {dict(counts)} -> {out_manifest} ===")

    # Build contact sheets for any Tier-1 finalists
    sheet_prefix = f"tier1_contact_sheet_{pass_id}"
    cmd = [PY, str(SCRIPTS / "build_tier1_contact_sheet.py"), "--manifest", str(out_manifest), "--prefix", sheet_prefix]
    subprocess.run(cmd, cwd=str(ROOT), check=False)


if __name__ == "__main__":
    main()
