"""Batch runner for Phase 3 Skeptic visual cutouts across all unmatched & LMC-periphery peaks
plus two blind positive-control benchmarks (Eridanus II & Horologium II)."""

from __future__ import annotations

import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
SCRUB_PATH = ROOT / "data" / "wave2" / "wave2_dedup_scrubbed.json"
PY_BIN = ROOT / ".venv" / "bin" / "python"
CUTOUT_SCRIPT = ROOT / "scripts" / "wave2_euclid_cutout.py"


def run_one(c: dict) -> dict:
    cid = c["cand_id"]
    ra = float(c["cand_ra"])
    dec = float(c["cand_dec"])
    r_on = float(c.get("aperture_arcmin", 3.5))
    cmd = [
        str(PY_BIN),
        str(CUTOUT_SCRIPT),
        "--label", cid,
        "--ra", f"{ra:.6f}",
        "--dec", f"{dec:.6f}",
        "--r-on", f"{r_on:.2f}",
    ]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        if proc.returncode != 0:
            return {"label": cid, "ra": ra, "dec": dec, "error": (proc.stderr or proc.stdout)[-300:]}
        meta = json.loads((ROOT / "candidates" / cid / "wave2_skeptic.json").read_text(encoding="utf-8"))
        meta["scrub_status"] = c["scrub_status"]
        meta["sweep_sigma"] = c["li_ma_sigma"]
        meta["sweep_tier"] = c.get("sweep_tier", "primary_ge6sigma")
        return meta
    except Exception as exc:
        return {"label": cid, "ra": ra, "dec": dec, "error": str(exc)[:200]}


def main() -> None:
    d = json.loads(SCRUB_PATH.read_text(encoding="utf-8"))
    targets = [
        c for c in d["candidates"]
        if c["scrub_status"] in ("UNMATCHED_SURVIVOR", "LMC_OUTER_PERIPHERY")
        or c["cand_id"] in ("W2C_003", "W2C_025")
    ]
    print(f"Running Phase 3 Skeptic cutouts on {len(targets)} candidates (19 survivors/LMC + 2 controls)...")
    t0 = time.monotonic()
    summaries = []
    # Run with 3 workers (each calls Euclid + Gaia + SIMBAD + LS DR10)
    with ThreadPoolExecutor(max_workers=3) as pool:
        futs = [pool.submit(run_one, c) for c in targets]
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            summaries.append(res)
            if "error" in res:
                print(f"  [{idx:2d}/{len(targets)}] {res['label']} ERROR: {res['error']}", flush=True)
            else:
                print(
                    f"  [{idx:2d}/{len(targets)}] {res['label']} ({res['scrub_status'][:14]}) "
                    f"star={res['star_li_ma_sigma']:+.1f}s (r2={res['star_li_ma_sigma_r20']:+.1f}, r3.5={res['star_li_ma_sigma_r35']:+.1f}) "
                    f"gal={res['galaxy_li_ma_sigma']:+.1f}s | VETO_PASS={res['galaxy_cluster_veto_pass']} (any={res['galaxy_cluster_veto_pass_any_ap']})",
                    flush=True,
                )
    summaries.sort(key=lambda r: str(r.get("label", "")))
    out = ROOT / "data" / "wave2" / "wave2_phase3_skeptic_summary.json"
    out.write_text(json.dumps(summaries, indent=2) + "\n", encoding="utf-8")
    print(f"\nPhase 3 cutouts complete in {time.monotonic()-t0:.1f}s -> {out}")


if __name__ == "__main__":
    main()
