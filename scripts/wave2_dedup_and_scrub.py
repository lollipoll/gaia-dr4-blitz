"""Wave 2 Phase 2: Spatial De-Duplication & Known-Object Deep Scrub (SIMBAD + NED).

Reads `data/wave2/euclid_novel_overdensities.jsonl`, clusters adjacent hits within 5 arcmin
(keeping the highest Li-Ma sigma peak per sky region), and cross-matches every unique peak against:
  1. CfA SIMBAD TAP (10' cone, ALL object types)
  2. IPAC NED Near Position Search (8' cone, capturing UFDs, GCs, nearby galaxies, and galaxy clusters)

Writes:
  - data/wave2/wave2_dedup_scrubbed.json
  - data/wave2/wave2_dedup_scrubbed.parquet
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
WAVE2_DIR = ROOT / "data" / "wave2"
HITS_PATH = WAVE2_DIR / "euclid_novel_overdensities.jsonl"
SIMBAD_TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
NED_URL = "https://ned.ipac.caltech.edu/cgi-bin/objsearch"

# SIMBAD object types that represent known stellar systems, foreground galaxies, or galaxy clusters
SIMBAD_CRITICAL_OTYPES = {
    "GlC", "Gl?", "OpC", "Cl*", "As*", "dSph", "G", "GiG", "GiC", "BiC",
    "ClG", "GrG", "IG", "PaG", "C?G", "LSB", "bCG", "Sy1", "Sy2", "LIN",
    "H2G", "SBG", "EmG", "AGN", "rG", "SCG", "CGG",
}

# NED object types of interest for vetoing
NED_CLUSTER_OR_GAL_TYPES = {"GClstr", "GGroup", "GPair", "GTrpl", "GlCl", "OClstr", "G", "PofG"}


def angular_sep_arcmin(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    r1, d1 = math.radians(ra1), math.radians(dec1)
    r2, d2 = math.radians(ra2), math.radians(dec2)
    sin_d = math.sin(0.5 * (d2 - d1))
    sin_r = math.sin(0.5 * (r2 - r1))
    a = sin_d * sin_d + math.cos(d1) * math.cos(d2) * sin_r * sin_r
    return math.degrees(2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))) * 60.0


def deduplicate_hits(hits: list[dict], radius_arcmin: float = 5.0) -> list[dict]:
    """Greedy peak clustering sorted by li_ma_sigma descending."""
    sorted_hits = sorted(
        hits,
        key=lambda h: (float(h.get("li_ma_sigma", 0.0)), float(h.get("excess_stars", 0.0))),
        reverse=True,
    )
    clusters: list[dict] = []
    for h in sorted_hits:
        ra, dec = float(h["cand_ra"]), float(h["cand_dec"])
        matched = None
        for c in clusters:
            if angular_sep_arcmin(ra, dec, c["cand_ra"], c["cand_dec"]) <= radius_arcmin:
                matched = c
                break
        if matched is None:
            entry = dict(h)
            entry["n_merged_hits"] = 1
            entry["merged_tiles"] = [int(h["tile_index"])]
            entry["merged_apertures"] = [float(h["aperture_arcmin"])]
            entry["max_excess_stars"] = float(h.get("excess_stars", 0.0))
            clusters.append(entry)
        else:
            matched["n_merged_hits"] += 1
            ti = int(h["tile_index"])
            if ti not in matched["merged_tiles"]:
                matched["merged_tiles"].append(ti)
            ap = float(h["aperture_arcmin"])
            if ap not in matched["merged_apertures"]:
                matched["merged_apertures"].append(ap)
            matched["max_excess_stars"] = max(matched["max_excess_stars"], float(h.get("excess_stars", 0.0)))
    for idx, c in enumerate(clusters, 1):
        c["cand_id"] = f"W2C_{idx:03d}"
    return clusters


def query_simbad_cone(ra: float, dec: float, radius_arcmin: float = 10.0) -> dict:
    radius_deg = radius_arcmin / 60.0
    adql = (
        f"SELECT TOP 50 main_id, otype, ra, dec, rvz_redshift, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f}))*60.0 AS sep_arcmin "
        f"FROM basic "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_deg:.5f})) = 1 "
        f"ORDER BY sep_arcmin ASC"
    )
    try:
        body, _ = am.tap_sync_query(SIMBAD_TAP, adql, fmt="json", timeout=20, retries=1)
        payload = json.loads(body.decode("utf-8"))
        cols = [m["name"] for m in payload.get("metadata", [])]
        rows = [dict(zip(cols, r)) for r in payload.get("data", [])]
    except Exception as exc:
        return {"status": "error", "error": str(exc)[:200], "n_total": 0, "hits": [], "critical_hits": [], "bright_stars": []}

    critical = []
    bright_stars = []
    for r in rows:
        ot = str(r.get("otype") or "")
        sep = float(r.get("sep_arcmin") or 99.0)
        mid_up = str(r.get("main_id", "")).upper()
        if ot in SIMBAD_CRITICAL_OTYPES or any(
            k in mid_up
            for k in (
                "ABELL", "ACO ", "NGC ", "IC ", "ESO ", "UGC ", "DWARF", "DSPH",
                "SPT-CL", "ACT-CL", "PSZ", "MCXC", "WHL", "RMJ", "ERASS",
                "AM 1", "AM  1", "ERIDANUS", "HOROLOGIUM", "RETICULUM", "FORNAX",
                "DRACO", "PHOENIX", "TUCANA", "SCULPTOR", "CARINA", "SEXTANS",
                "KMHK", "SL ", "LW ", "HODGE", "BSDL", "NGC",
            )
        ):
            critical.append(r)
        if ot in ("*", "PM*", "HD", "V*", "SB*", "RG*", "BD*", "HR") and sep <= 3.0 and any(mid_up.startswith(p) for p in ("HD ", "HR ", "* ", "HIP ", "TYC ", "CD-", "CPD-", "BD+")):
            bright_stars.append(r)
    return {
        "status": "ok",
        "n_total": len(rows),
        "hits": rows[:15],
        "critical_hits": critical[:20],
        "bright_stars": bright_stars[:10],
    }


def query_ned_cone(ra: float, dec: float, radius_arcmin: float = 8.0) -> dict:
    params = {
        "search_type": "Near Position Search",
        "in_csys": "Equatorial",
        "in_equinox": "J2000.0",
        "lon": f"{ra:.6f}d",
        "lat": f"{dec:.6f}d",
        "radius": f"{radius_arcmin:.2f}",
        "out_csys": "Equatorial",
        "out_equinox": "J2000.0",
        "obj_sort": "Distance to search center",
        "of": "ascii_tab",
        "list_limit": "50",
        "img_stamp": "NO",
    }
    url = f"{NED_URL}?{urlencode(params)}"
    try:
        body, _ = am.http_fetch(url, timeout=30, retries=2)
        text = body.decode("utf-8", errors="replace")
    except Exception as exc:
        return {"status": "error", "error": str(exc)[:200], "n_total": 0, "clusters_or_dwarfs": [], "nearest": []}

    lines = text.splitlines()
    header_idx = None
    for i, line in enumerate(lines):
        if line.startswith("No.\tObject Name") or ("Object Name" in line and "\t" in line):
            header_idx = i
            break
    if header_idx is None:
        return {"status": "ok", "n_total": 0, "clusters_or_dwarfs": [], "nearest": []}

    headers = [h.strip() for h in lines[header_idx].split("\t")]
    rows = []
    for line in lines[header_idx + 1:]:
        if not line.strip() or line.startswith("---"):
            continue
        parts = line.split("\t")
        if len(parts) < 5:
            continue
        rec = dict(zip(headers, [p.strip() for p in parts]))
        rows.append(rec)

    flagged = []
    for r in rows:
        otype = r.get("Type", "")
        name = r.get("Object Name", "")
        mag = r.get("Magnitude and Filter", "")
        z_str = r.get("Redshift", "")
        sep_str = r.get("Separation", "")
        try:
            sep_val = float(sep_str)
        except Exception:
            sep_val = 99.0
        try:
            z_val = float(z_str)
        except Exception:
            z_val = None

        is_cluster_type = otype in ("GClstr", "GGroup", "GlCl", "OClstr")
        is_named_major = any(
            name.upper().startswith(p)
            for p in ("NGC ", "IC ", "ESO ", "UGC ", "DDO ", "ABELL ", "ACO ", "SPT-CL", "ACT-CL", "PSZ", "MCXC", "WHL ", "RMJ", "RM ", "eRASS", "AM ", "KK ", "KKS", "UGCA", "PGC ", "DW", "DELVE", "DES ", "UNIONS", "HSC ", "EUCLID", "GAIA ", "LAEVENS", "KIM ", "BALBINOT", "KOPOSOV", "MUNOZ", "TORREALBA", "DRLICA", "CERNY", "MAU ")
        )
        is_nearby_gal = (otype == "G" and z_val is not None and z_val < 0.03 and sep_val <= 5.0)
        if is_cluster_type or (is_named_major and sep_val <= 6.0) or is_nearby_gal:
            flagged.append({
                "name": name,
                "type": otype,
                "sep_arcmin": sep_val,
                "redshift": z_val,
                "mag": mag,
            })

    nearest = [
        {
            "name": r.get("Object Name", ""),
            "type": r.get("Type", ""),
            "sep_arcmin": r.get("Separation", ""),
            "redshift": r.get("Redshift", ""),
            "mag": r.get("Magnitude and Filter", ""),
        }
        for r in rows[:10]
    ]
    return {
        "status": "ok",
        "n_total": len(rows),
        "clusters_or_dwarfs": flagged[:15],
        "nearest": nearest,
    }


def classify_scrub_status(cand: dict, sim: dict, ned: dict) -> tuple[str, str]:
    """Automatic preliminary scrub tag (still subject to visual audit for anything ambiguous)."""
    ra, dec = float(cand["cand_ra"]), float(cand["cand_dec"])

    # Check known major extended Local Group hosts first (Fornax, Draco, LMC, SMC)
    if angular_sep_arcmin(ra, dec, 39.997, -34.449) <= 45.0:
        return "KNOWN_DWARF_GALAXY", f"Inside Fornax dSph (sep={angular_sep_arcmin(ra, dec, 39.997, -34.449):.1f}')"
    if angular_sep_arcmin(ra, dec, 260.052, 57.915) <= 25.0:
        return "KNOWN_DWARF_GALAXY", f"Inside Draco dSph (sep={angular_sep_arcmin(ra, dec, 260.052, 57.915):.1f}')"

    # Check SIMBAD critical hits within 8'
    for h in sim.get("critical_hits", []):
        ot = str(h.get("otype") or "")
        sep = float(h.get("sep_arcmin") or 99.0)
        mid = str(h.get("main_id") or "")
        mid_up = mid.upper()
        if ot in ("GlC", "Gl?", "OpC", "Cl*", "dSph") and sep <= 6.0:
            return "KNOWN_STELLAR_SYSTEM", f"SIMBAD {mid} ({ot}) @ {sep:.2f}'"
        if any(k in mid_up for k in ("RETICULUM II", "HOROLOGIUM I", "HOROLOGIUM II", "ERIDANUS II", "PHOENIX DWARF", "AM 1", "AM  1", "ERIDANUS CLUSTER", "NAME ERIDANUS", "NAME FORNAX", "NAME DRACO", "NAME PHOENIX")) and sep <= 8.0:
            return "KNOWN_DWARF_OR_GC", f"SIMBAD {mid} ({ot}) @ {sep:.2f}'"
        if ot in ("ClG", "GrG", "C?G", "SCG", "CGG") and sep <= 5.0:
            return "KNOWN_GALAXY_CLUSTER", f"SIMBAD {mid} ({ot}) @ {sep:.2f}'"
        if ot in ("G", "GiG", "GiC", "LSB", "SBG", "Sy1", "Sy2") and sep <= 4.0:
            z = h.get("rvz_redshift")
            if (z is not None and z < 0.03) or any(mid_up.startswith(p) for p in ("NGC ", "IC ", "ESO ", "UGC ", "NAME ")):
                return "KNOWN_FOREGROUND_GALAXY", f"SIMBAD {mid} ({ot}, z={z}) @ {sep:.2f}'"

    # Check NED clusters/dwarfs within 6'
    for h in ned.get("clusters_or_dwarfs", []):
        ot = str(h.get("type") or "")
        sep = float(h.get("sep_arcmin") or 99.0)
        name = str(h.get("name") or "")
        if ot in ("GlCl", "OClstr") and sep <= 6.0:
            return "KNOWN_STELLAR_SYSTEM", f"NED {name} ({ot}) @ {sep:.2f}'"
        if ot in ("GClstr",) and sep <= 4.5:
            return "KNOWN_GALAXY_CLUSTER", f"NED {name} ({ot}) @ {sep:.2f}'"
        if ot == "G" and sep <= 4.0 and (h.get("redshift") is not None and h["redshift"] < 0.025):
            return "KNOWN_FOREGROUND_GALAXY", f"NED {name} ({ot}, z={h['redshift']}) @ {sep:.2f}'"

    # Flag LMC outer disk/halo (within 11 deg of LMC center) for explicit inspection
    dist_lmc = angular_sep_arcmin(ra, dec, 80.894, -69.756) / 60.0
    if dist_lmc <= 11.0:
        return "LMC_OUTER_PERIPHERY", f"LMC angular separation = {dist_lmc:.2f} deg (requires LMC gradient vs cluster check)"

    return "UNMATCHED_SURVIVOR", "No known cluster/dwarf/bright foreground galaxy match within veto cone"


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 2 Phase 2 deduplication & SIMBAD/NED deep scrub")
    parser.add_argument("--radius-arcmin", type=float, default=5.0)
    parser.add_argument("--sleep", type=float, default=0.35, help="Polite delay between NED/SIMBAD calls")
    args = parser.parse_args()

    if not HITS_PATH.exists():
        print(f"No hits file found at {HITS_PATH}")
        return

    raw_hits = []
    with HITS_PATH.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line:
                h = json.loads(line)
                h["sweep_tier"] = "primary_ge6sigma"
                raw_hits.append(h)

    # Also ingest clean 5.0-6.0 sigma / compact bonus hits from deep 5-sigma audit if present
    deep_path = WAVE2_DIR / "euclid_5sigma_deep_audit.json"
    n_bonus_raw = 0
    if deep_path.exists():
        deep = json.loads(deep_path.read_text(encoding="utf-8"))
        for r in deep.get("results", []):
            for p in r.get("peaks", []):
                if p.get("quad_pass") and p.get("n_on", 0) >= 15 and p.get("n_annulus", 0) >= 20:
                    p_copy = dict(p)
                    p_copy["sweep_tier"] = "bonus_5to6sigma"
                    raw_hits.append(p_copy)
                    n_bonus_raw += 1

    clusters = deduplicate_hits(raw_hits, radius_arcmin=args.radius_arcmin)
    print(f"Loaded {len(raw_hits)} raw hits ({len(raw_hits)-n_bonus_raw} primary >=6sig + {n_bonus_raw} bonus 5-6sig) -> {len(clusters)} unique deduplicated peaks (r={args.radius_arcmin}')")

    results = []
    for i, c in enumerate(clusters, 1):
        ra, dec = float(c["cand_ra"]), float(c["cand_dec"])
        sim = query_simbad_cone(ra, dec, radius_arcmin=10.0)
        ned = query_ned_cone(ra, dec, radius_arcmin=8.0)
        status, reason = classify_scrub_status(c, sim, ned)
        rec = dict(c)
        rec["scrub_status"] = status
        rec["scrub_reason"] = reason
        rec["simbad"] = sim
        rec["ned"] = ned
        results.append(rec)
        print(
            f"  [{i:3d}/{len(clusters)}] {c['cand_id']} RA={ra:.4f} Dec={dec:.4f} "
            f"sig={c['li_ma_sigma']:.2f} exc={c['excess_stars']:+.1f} -> {status} ({reason})",
            flush=True,
        )
        if args.sleep > 0:
            time.sleep(args.sleep)

    out_json = WAVE2_DIR / "wave2_dedup_scrubbed.json"
    out_json.write_text(
        json.dumps(
            {
                "utc": datetime.now(timezone.utc).isoformat(),
                "n_raw_hits": len(raw_hits),
                "n_unique_peaks": len(results),
                "candidates": results,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    flat_rows = []
    for r in results:
        flat_rows.append(
            {
                "cand_id": r["cand_id"],
                "sweep_tier": r.get("sweep_tier", "primary_ge6sigma"),
                "tile_index": r["tile_index"],
                "cand_ra": r["cand_ra"],
                "cand_dec": r["cand_dec"],
                "gal_b": r["gal_b"],
                "dist_lmc_deg": round(angular_sep_arcmin(r["cand_ra"], r["cand_dec"], 80.894, -69.756) / 60.0, 2),
                "dist_smc_deg": round(angular_sep_arcmin(r["cand_ra"], r["cand_dec"], 13.158, -72.800) / 60.0, 2),
                "li_ma_sigma": r["li_ma_sigma"],
                "excess_stars": r["excess_stars"],
                "max_excess_stars": r["max_excess_stars"],
                "n_on": r["n_on"],
                "n_annulus": r["n_annulus"],
                "aperture_arcmin": r["aperture_arcmin"],
                "n_merged_hits": r["n_merged_hits"],
                "nearest_known": r["nearest_known"],
                "nearest_known_arcmin": r["nearest_known_arcmin"],
                "scrub_status": r["scrub_status"],
                "scrub_reason": r["scrub_reason"],
                "n_simbad_10arcmin": r["simbad"]["n_total"],
                "n_ned_8arcmin": r["ned"]["n_total"],
            }
        )
    out_pq = WAVE2_DIR / "wave2_dedup_scrubbed.parquet"
    pd.DataFrame(flat_rows).to_parquet(out_pq, index=False)
    print(f"\nSaved {len(results)} scrubbed candidates -> {out_json} and {out_pq}")


if __name__ == "__main__":
    main()
