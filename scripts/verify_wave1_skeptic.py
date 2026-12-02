"""End-to-end verification of the Wave 1 Skeptic Harness + Joint Astro-RV Fitter."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from astropy.table import Table

sys.path.insert(0, str(Path(__file__).resolve().parent))
import astrometric_orbit_engine as eng
import joint_astro_rv_fitter as joint
import wave1_skeptic as skep

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
XML_PATH = ROOT / "data" / "prerelease" / "gaia-dr4-prerelease-epoch-astrometry_2026-06-26" / "GAIA_DR4_PRERELEASE_EPOCH_ASTROMETRY_RAW.xml"


def main() -> None:
    df = Table.read(XML_PATH, format="votable").to_pandas()

    targets = [
        {"name": "Gaia BH3", "source_id": 4318465066420528000, "m1_msun": 0.76, "p_min": 500.0, "p_max": 6000.0},
        {"name": "Gaia-4b", "source_id": 1457486023639239296, "m1_msun": 0.644, "p_min": 100.0, "p_max": 2000.0},
        {"name": "HD 114762", "source_id": 3937211745905473024, "m1_msun": 0.83, "p_min": 30.0, "p_max": 500.0},
    ]

    audits = []
    for t in targets:
        raw_sub = df[df["source_id"] == t["source_id"]]
        ra0 = float(raw_sub["ra0"].iloc[0])
        dec0 = float(raw_sub["dec0"].iloc[0])
        g_mag = float(np.nanmedian(raw_sub["g_mag"].to_numpy(dtype=float)))
        ed = eng.load_source_from_gaiasupdate(df, t["source_id"])
        kep = eng.fit_keplerian_orbit(ed, m1_msun=t["m1_msun"], p_min_day=t["p_min"], p_max_day=t["p_max"])
        audit = skep.audit_candidate(
            name=t["name"],
            source_id=t["source_id"],
            ra_deg=ra0,
            dec_deg=dec0,
            g_mag=g_mag,
            m1_msun=t["m1_msun"],
            ed=ed,
            kep_fit=kep,
            raw_df=raw_sub,
        )
        audits.append(audit)
        print(f"\n--- Skeptic Audit: {t['name']} (G={g_mag:.2f}) ---")
        print("  SIMBAD matches:", audit["simbad"].get("n_matches"), [m.get("main_id") for m in audit["simbad"].get("matches", [])[:2]])
        print("  Exoplanet Archive:", audit["exoplanet_archive"].get("n_planets"), [p.get("pl_name") for p in audit["exoplanet_archive"].get("planets", [])[:2]])
        print("  SED Companion Test:", audit["sed_companion_test"]["verdict"],
              f"(F_single/F_obs={audit['sed_companion_test']['predicted_flux_ratio_single_vs_obs']}, F_triple/F_obs={audit['sed_companion_test']['predicted_flux_ratio_triple_vs_obs']})")
        print("  Scan Geometry:", audit["scan_geometry"]["scan_geometry_flag"], f"(R2={audit['scan_geometry']['axial_scan_rayleigh_R2']})")
        print("  Crowding (Gaia/PS1):", audit["crowding_blends"])

    # Synthetic Joint Astrometry+RV Recovery Test on Gaia BH3 (injecting 8 RVs from published orbit P=4253d, e=0.729)
    print("\n--- Joint Astrometry + RV Unit Test (Gaia BH3 DR4 astrometry + 8 synthetic RVs at published P=4253d) ---")
    ed_bh3 = eng.load_source_from_gaiasupdate(df, 4318465066420528000)
    kep_bh3 = eng.fit_keplerian_orbit(ed_bh3, m1_msun=0.76, p_min_day=500.0, p_max_day=6000.0)
    rng = np.random.default_rng(7)
    t_rv = np.linspace(-900.0, 1200.0, 8)
    rv_true = joint.predict_rv_kms(
        t_rv,
        period_day=4253.0,
        ecc=0.729,
        tp_day=kep_bh3["tp_day"],
        a0_mas=kep_bh3["campbell"]["a0_mas"],
        plx_mas=1.679,
        inc_rad=math.radians(kep_bh3["campbell"]["inc_deg"]),
        omega_rad=math.radians(kep_bh3["campbell"]["omega_deg"]),
        gamma_kms=-357.0,
    )
    rv_data = joint.RVData(t_day=t_rv, rv_kms=rv_true + rng.normal(0.0, 0.3, len(t_rv)), err_kms=np.full(len(t_rv), 0.3))
    jfit = joint.fit_joint_astrometry_rv(ed_bh3, rv_data, m1_msun=0.76, p_min_day=500.0, p_max_day=6500.0)
    print(
        f"  Joint Fit: P={jfit['period_day']:.1f} d, e={jfit['ecc']:.3f}, inc={jfit['inc_deg']:.1f} deg, "
        f"gamma={jfit['gamma_kms']:.2f} km/s, M2={jfit['dark_mass']['m2_msun']:.2f} Msun, "
        f"RMS_AL={jfit['rms_al_mas']:.3f} mas, RMS_RV={jfit['rms_rv_kms']:.3f} km/s"
    )

    out = ROOT / "logs" / "wave1_skeptic_verification.json"
    out.write_text(json.dumps({"audits": audits, "joint_rv_test": jfit}, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved skeptic verification to {out}")


if __name__ == "__main__":
    main()
