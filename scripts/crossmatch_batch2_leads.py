"""Fast CfA VizieR cross-match (HGCA Brandt+21, Kervella+22 PMa, HARPS RVBank, HIRES Butler+17, CLS Rosenthal+21) for all Batch 2 single-star leads!"""
from __future__ import annotations

import json, time
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import pandas as pd

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
MAN = ROOT / "data" / "wave1" / "wave1_live_results_single_accel_20261202_140949_1895296.json"
CAT_DF = pd.read_parquet(ROOT / "data" / "wave1" / "dr4_clean_single_star_accelerators.parquet")

def vq(cat: str, ra: float, dec: float, rad_as: float = 15.0) -> list[dict]:
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urlencode({
        "-source": cat, "-c": f"{ra:.6f} {dec:+.6f}", "-c.rs": str(rad_as), "-out.max": "5", "-out.form": "Tab-Separated-Values",
    })
    with urlopen(Request(url, headers={"User-Agent": "gaia-dr4-blitz/0.2"}), timeout=12) as r:
        txt = r.read().decode("utf-8", errors="replace")
    lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 4:
        return []
    hdr = [h.strip() for h in lines[0].split("\t")]
    return [dict(zip(hdr, [v.strip() for v in ln.split("\t")])) for ln in lines[3:] if len(ln.split("\t")) == len(hdr)]

d = json.load(open(MAN))
keep_tiers = {"PENDING_VERIFICATION", "SIDELINED_NEEDS_FOLLOWUP", "TIER_1_PLANET"}
targets = [r for r in d.get("results", []) if r.get("tier") in keep_tiers]
# Also add HD 205891 (6589329277812374784) in case it's still finishing!
have_sids = {int(r["source_id"]) for r in targets}
if 6589329277812374784 not in have_sids:
    r20 = CAT_DF[CAT_DF["source_id"] == 6589329277812374784].iloc[0]
    targets.append({"source_id": 6589329277812374784, "tier": "RUNNING", "ra_deg": float(r20["ra"]), "dec_deg": float(r20["dec"]), "g_mag": float(r20["phot_g_mean_mag"]), "keplerian": {}, "skeptic_audit": {"simbad": {"matches": [{"main_id": "HD 205891"}]}}})

print(f"Checking {len(targets)} Batch-2 planet leads across HGCA / Kervella+22 / HARPS / HIRES / CLS / SB9...")
out = []
for r in targets:
    sid = int(r["source_id"])
    ra, dec = float(r["ra_deg"]), float(r["dec_deg"])
    matches = r.get("skeptic_audit", {}).get("simbad", {}).get("matches", [])
    name = matches[0]["main_id"] if matches else f"Gaia_{sid}"
    hits = {}
    for cname, cat in [
        ("HGCA", "J/ApJS/254/42/table1"),
        ("Kerv22", "J/A+A/657/A7/tablea1"),
        ("HARPS", "J/A+A/636/A74/list"),
        ("HIRES", "J/AJ/153/208/table1"),
        ("CLS", "J/ApJS/255/8/table2"),
        ("SB9", "B/sb9/main"),
    ]:
        try:
            rows = vq(cat, ra, dec, 15.0)
            if rows:
                hits[cname] = rows[0]
        except Exception:
            pass
    # Fallback HGCA without table suffix
    if "HGCA" not in hits:
        try:
            rows = vq("J/ApJS/254/42", ra, dec, 15.0)
            if rows:
                hits["HGCA"] = rows[0]
        except Exception:
            pass
    kep = r.get("keplerian", {})
    m2 = kep.get("dark_mass", {}).get("m2_mjup", 0.0)
    per = kep.get("period_day", 0.0)
    parts = []
    if "HGCA" in hits:
        parts.append(f"HGCA(HIP={hits['HGCA'].get('HIP','?')}, chi2={hits['HGCA'].get('chi2','?')})")
    if "Kerv22" in hits:
        parts.append(f"Kerv22(snr={hits['Kerv22'].get('snrPMaH2EG3b','?')}, M2_5au={hits['Kerv22'].get('M25au','?')}MJ)")
    if "HARPS" in hits:
        parts.append(f"***HARPS(Nrv={hits['HARPS'].get('Nrv','?')}, {hits['HARPS'].get('Name','?')})***")
    if "HIRES" in hits:
        parts.append(f"***HIRES(Nobs={hits['HIRES'].get('Nobs','?')})***")
    if "CLS" in hits:
        parts.append(f"***CLS(NRV={hits['CLS'].get('NRV','?')}, Npl={hits['CLS'].get('Npl','?')})***")
    if "SB9" in hits:
        parts.append(f"!!!SB9_BINARY(P={hits['SB9'].get('Per','?')}d)!!!")
    print(f"  {name:24s} (sid={sid}, G={r.get('g_mag',0):5.2f}, P={per:6.0f}d, M2={m2:5.2f}MJ) -> {' | '.join(parts) if parts else 'no archival match'}")
    out.append({"name": name, "source_id": sid, "tier": r.get("tier"), "P_d": per, "M2_mj": m2, "hits": hits})
    time.sleep(0.08)

(ROOT / "data" / "wave1" / "batch2_rv_hgca_crossmatch.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
