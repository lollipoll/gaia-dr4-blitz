"""Offline review evidence. Run from the project root with .venv/bin/python -B."""
import json
import os
from dataclasses import replace
from pathlib import Path
import sys
from unittest.mock import patch

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import pandas as pd
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import astrometric_orbit_engine as eng


def cache(name):
    return pd.read_parquet(ROOT / "data" / "caches" / (name + ".parquet"))


def original_ids(frame):
    return [int(value.split()[-1]) for value in frame.gaia_dr3_id]


def check_targets():
    exo = cache("exoplanet_hosts_150pc")
    ruwe = cache("gaia_dr3_nearby_high_ruwe_100pc")
    vip = cache("wave1a_confirmed_exo_ruwe_vip")
    toi = cache("wave1a_tess_ruwe_vip")
    rv = cache("wave1a_rv_msini_watchlist").dropna(subset=["dr3_id"]).iloc[:350]
    exact_confirmed = set(original_ids(exo.dropna(subset=["gaia_dr3_id"])))
    exact_vip = set(ruwe.source_id) & exact_confirmed
    current = set(map(int, vip.dr3_id)) | set(map(int, rv.dr3_id)) | set(toi.gaia_source_id)
    intended = set(original_ids(vip)) | set(original_ids(rv)) | set(toi.gaia_source_id)
    small = ruwe[(ruwe.parallax >= 40) & (ruwe.phot_g_mean_mag < 12)
                 & (ruwe.ipd_frac_multi_peak <= 2) & (ruwe.non_single_star == 0)]
    return {
        "confirmed_cache_rows": len(exo), "confirmed_hostnames": exo.hostname.nunique(),
        "confirmed_rows_missing_id": int(exo.gaia_dr3_id.isna().sum()),
        "vip_rows": len(vip), "vip_hostnames": vip.hostname.nunique(),
        "vip_rows_with_altered_query_id": sum(a != int(b) for a, b in zip(original_ids(vip), vip.dr3_id)),
        "exact_ruwe_intersection_ids": len(exact_vip),
        "exact_eligible_ids_missing_from_vip_input": len(exact_vip - set(original_ids(vip))),
        "extra_ids_in_vip_input": len(set(original_ids(vip)) - exact_vip),
        "rv_rows_with_altered_query_id_in_first_350": sum(a != int(b) for a, b in zip(original_ids(rv), rv.dr3_id)),
        "toi_vip_rows": len(toi), "toi_vip_unique_ids": toi.gaia_source_id.nunique(),
        "current_1a_distinct_ids": len(current), "intended_from_same_rows": len(intended),
        "intended_in_cached_confirmed_host_ids": len(intended & exact_confirmed),
        "intended_missing_from_current": len(intended - current), "current_extra": len(current - intended),
        "rv_rows_at_or_beyond_100pc_in_first_350": int((rv.sy_dist >= 100).sum()),
        "example_input_list_within_25pc": len(small),
        "example_input_list_after_cached_confirmed_host_exclusion": len(set(small.source_id) - exact_confirmed),
    }


def check_fit():
    xml_path, = (ROOT / "data" / "prerelease").glob("*/GAIA_DR4_PRERELEASE_EPOCH_ASTROMETRY_RAW.xml")
    frame = Table.read(xml_path, format="votable").to_pandas()
    # Astroquery can check archive status on import. These fits use only the local XML.
    with patch("socket.getaddrinfo", side_effect=OSError("offline review")):
        gaia4 = eng.load_source_from_gaiasupdate(frame, 1457486023639239296)
        reference = eng.load_source_from_gaiasupdate(frame, 4181040337841125632)

    def fit(ed, m1):
        single = eng.fit_single_star(ed)
        orbit = eng.fit_keplerian_orbit(ed, m1_msun=m1, p_min_day=40, p_max_day=3000)
        return {"period_d": round(orbit["period_day"], 2),
                "m2_mj": round(orbit["dark_mass"]["m2_mjup"], 2),
                "delta_chi2": round(single["chi2"] - orbit["chi2"], 2)}

    result = {"gaia4_fitted_40_to_3000d": fit(gaia4, 0.644)}
    # Retain real errors, scan geometry and residuals. Shift this example to 20 pc
    # and superimpose a circular orbit with a 2 au relative semimajor axis.
    plx = eng.fit_single_star(reference)["params"]["plx_mas"]
    baseline = reference.w_al + (50.0 - plx) * reference.f_plx
    for mass_j in [0, 1, 3]:
        mass_sun = mass_j / eng.MSUN_TO_MJUP
        period = 365.25 * np.sqrt(2**3 / (1 + mass_sun))
        amplitude = 50.0 * 2.0 * mass_sun / (1 + mass_sun)
        phase = 2 * np.pi * reference.t_day / period + 0.4
        # Node on the north axis, inclination 60 degrees.
        motion = amplitude * (np.cos(phase)*reference.cos_psi
                              + 0.5*np.sin(phase)*reference.sin_psi)
        case = fit(replace(reference, w_al=baseline + motion), 1.0)
        case["injected_period_d"] = round(period, 2) if mass_j else None
        result[f"illustration_{mass_j}mj"] = case
    return result


if __name__ == "__main__":
    print(json.dumps({"cache_checks": check_targets(), "astrometry_checks": check_fit()}, indent=2))
