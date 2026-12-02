"""Master Resumable Gaia DR4 Blitz Orchestrator (Token-Efficient Launch Runner).

Runs the full Wednesday-morning Gaia DR4 conveyor belt in one command, redirects verbose
per-target logs to `logs/run_<stage>.log`, prints only 1-line stage status updates, and
writes a single compact ~50-line agent brief at `logs/BLITZ_STATUS_BRIEF.md`.

Stages (`--mode live`):
  1. probe      : Probe live DR4 mirrors & generate compact `logs/schema_diff.md` + `dr4_schema_map.json`
  2. blocklist  : Refresh Day-1 arXiv Gaia DR4 novelty blocklist
  3. wave1      : Priority Sniper Strikes + Full-Width Exoplanet & Dormant BH sweep + Skeptic audit
  4. wave3      : Triple-Purged Wide-Binary Gravity Test (BLINDED by default; pass `--unblind-wave3` only after null check)
  5. wave4      : Astrometric Microlensing isolated BH/NS mass sweep
  6. wave5      : 6D Oort-Cloud Encounter & Hypervelocity Galactic Escaper blitz
  7. sheets     : Stitch Tier-1 orbit plots + 60" sky cutouts into compact visual contact sheets
  8. package    : Compile Tier-1 batch papers (`paper.pdf`), reproducibility zips, hero cards & tweets

Usage:
  ./.venv/bin/python scripts/run_dr4_blitz.py --mode dry-run
  ./.venv/bin/python scripts/run_dr4_blitz.py --mode live
  ./.venv/bin/python scripts/run_dr4_blitz.py --mode live --resume
  ./.venv/bin/python scripts/run_dr4_blitz.py --mode live --waves wave1,sheets,package
"""

from __future__ import annotations

import argparse
import json
import os
import signal
import subprocess
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
PY = str(ROOT / ".venv" / "bin" / "python")
SCRIPTS = ROOT / "scripts"
LOGS = ROOT / "logs"
DATA = ROOT / "data"
CAND_DIR = ROOT / "candidates"
OUTREACH_DIR = ROOT / "outreach"
STATE_PATH = LOGS / "blitz_state.json"
BRIEF_PATH = LOGS / "BLITZ_STATUS_BRIEF.md"
PC_TO_LY = 3.26156


def _load_state() -> dict[str, Any]:
    if STATE_PATH.exists():
        try:
            return json.loads(STATE_PATH.read_text(encoding="utf-8"))
        except Exception:
            pass
    return {"stages": {}}


def _save_state(state: dict[str, Any]) -> None:
    LOGS.mkdir(parents=True, exist_ok=True)
    tmp = STATE_PATH.with_name(f".{STATE_PATH.name}.tmp.{os.getpid()}")
    tmp.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, STATE_PATH)


def _tail_lines(path: Path, n: int = 8) -> str:
    if not path.exists():
        return ""
    lines = [ln.rstrip() for ln in path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    return " | ".join(lines[-n:]) if lines else ""


def _run_stage(
    name: str,
    cmd: list[str],
    state: dict[str, Any],
    resume: bool,
    config_sig: str = "",
    timeout_s: int = 1800,
    pass_tag: str = "",
) -> dict[str, Any]:
    prev = state.get("stages", {}).get(name)
    if resume and prev and prev.get("status") == "DONE" and prev.get("config_sig", "") == config_sig:
        print(f"  [SKIP] {name:12s} (already DONE for same config; use without --resume to re-run)")
        return prev

    log_name = f"run_{name}_{pass_tag}.log" if pass_tag else f"run_{name}.log"
    log_file = LOGS / log_name
    LOGS.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["MPLCONFIGDIR"] = str(LOGS / "mplconfig")
    for bv in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[bv] = "1"

    t0 = time.monotonic()
    with log_file.open("w", encoding="utf-8") as lf:
        lf.write(f"# Stage: {name}\n# UTC: {datetime.now(timezone.utc).isoformat()}\n# Cmd: {' '.join(cmd)}\n\n")
        lf.flush()
        proc = subprocess.Popen(
            cmd,
            cwd=str(ROOT),
            env=env,
            stdout=lf,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        try:
            rc = proc.wait(timeout=timeout_s)
        except subprocess.TimeoutExpired:
            lf.write(f"\n[TIMEOUT after {timeout_s}s — terminating process group {proc.pid}]\n")
            lf.flush()
            try:
                os.killpg(proc.pid, signal.SIGTERM)
                proc.wait(timeout=5)
            except Exception:
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except Exception:
                    pass
                try:
                    proc.wait(timeout=5)
                except Exception:
                    pass
            rc = 124
    elapsed = round(time.monotonic() - t0, 1)

    status = "DONE" if rc == 0 else ("BLOCKED" if rc in (2, 3) else "FAILED")
    summary_line = _tail_lines(log_file, n=2 if status == "DONE" else 6)
    rec = {
        "stage": name,
        "status": status,
        "config_sig": config_sig,
        "returncode": rc,
        "elapsed_s": elapsed,
        "log": str(log_file),
        "tail": summary_line[:300],
        "utc": datetime.now(timezone.utc).isoformat(),
    }
    state.setdefault("stages", {})[name] = rec
    _save_state(state)
    print(f"  [{status:7s}] {name:12s} ({elapsed:5.1f}s) -> {log_file.name}")
    return rec


def _latest_json(directory: Path, pattern: str) -> Path | None:
    if not directory.exists():
        return None
    matches = sorted(directory.glob(pattern), key=lambda p: p.stat().st_mtime, reverse=True)
    return matches[0] if matches else None


def _collect_tier1_records(include_demo: bool) -> tuple[list[dict[str, Any]], Counter]:
    tier1: list[dict[str, Any]] = []
    counts: Counter = Counter()
    if not CAND_DIR.exists():
        return tier1, counts
    for rec_path in sorted(CAND_DIR.glob("*/record.json")):
        folder = rec_path.parent.name
        if not include_demo and folder.startswith(("PRERELEASE_", "DEMO_", "CONTROL_")):
            continue
        if include_demo and not folder.startswith(("PRERELEASE_", "DEMO_", "W1_", "SNIPER_")):
            continue
        try:
            rec = json.loads(rec_path.read_text(encoding="utf-8"))
        except Exception:
            continue
        tier = str(rec.get("tier", "UNKNOWN"))
        counts[tier] += 1
        if tier.startswith("TIER_1_"):
            rec["_path"] = str(rec_path)
            tier1.append(rec)
    return tier1, counts


def write_status_brief(
    mode: str,
    stage_results: list[dict[str, Any]],
    include_demo: bool,
    pass_id: str = "",
    w1_manifest: Path | None = None,
    sheets_manifest_path: Path | None = None,
) -> Path:
    """Write a compact ~50-line markdown brief (plus frozen per-pass snapshot) so the agent never reads giant logs."""
    lines: list[str] = [
        f"# Gaia DR4 Blitz Status Brief (`mode={mode}`{f', pass={pass_id}' if pass_id else ''})",
        f"- **Generated (UTC):** {datetime.now(timezone.utc).isoformat()}",
        f"- **State File:** `logs/blitz_state.json`",
        "",
        "## 1. Pipeline Stage Summary",
        "| Stage | Status | Elapsed | Log / Note |",
        "| :--- | :--- | ---: | :--- |",
    ]
    failed_stages = []
    for r in stage_results:
        note = Path(r["log"]).name if r["status"] == "DONE" else f"`{Path(r['log']).name}`: {r['tail'][:120]}"
        lines.append(f"| `{r['stage']}` | **{r['status']}** | {r['elapsed_s']}s | {note} |")
        if r["status"] in ("FAILED", "BLOCKED"):
            failed_stages.append(r)

    # Schema diff summary (only expand if live mode and schema issue exists)
    probe_json = DATA / "wave1" / "dr4_schema_probe.json"
    if mode == "live" and probe_json.exists():
        try:
            p = json.loads(probe_json.read_text(encoding="utf-8"))
            sd = p.get("schema_diff", {})
            live = p.get("live_dr4_mirrors", [])
            lines.append("")
            lines.append("## 2. DR4 Mirror & Schema Status")
            lines.append(f"- **Live Mirrors:** `{', '.join(live) if live else 'NONE YET'}` | **Schema OK:** `{sd.get('schema_ok')}`")
            if not sd.get("schema_ok") and (LOGS / "schema_diff.md").exists():
                lines.append("- **Action Needed:** Read `logs/schema_diff.md` and patch `data/wave1/dr4_schema_map.json`, then re-run with `--resume`.")
            # Blocklist freshness check
            bl_path = DATA / "caches" / "day1_announced_source_ids.json"
            if bl_path.exists():
                bl_utc = json.loads(bl_path.read_text(encoding="utf-8")).get("utc", "")
                if bl_utc:
                    try:
                        age_h = (datetime.now(timezone.utc) - datetime.fromisoformat(bl_utc.replace("Z", "+00:00"))).total_seconds() / 3600.0
                        if age_h > 12.0:
                            lines.append(f"- **Blocklist Freshness Warning:** `day1_announced_source_ids.json` is `{age_h:.1f}h` old (`{bl_utc}`).")
                    except Exception:
                        pass
        except Exception:
            pass

    # Wave 1 Finalists Table (read strictly from current pass manifest in live mode!)
    w1_latest = w1_manifest or _latest_json(DATA / "wave1", "dry_run_full_sweep_results.json" if mode == "dry-run" else "wave1_live_results_*.json")
    w1_run_counts: Counter = Counter()
    tier1: list[dict[str, Any]] = []
    live_controls: list[dict[str, Any]] = []
    if w1_latest and w1_latest.exists():
        try:
            raw = json.loads(w1_latest.read_text(encoding="utf-8"))
            arr = raw.get("results", []) if isinstance(raw, dict) else raw
            w1_run_counts = Counter(x.get("tier", "UNKNOWN") for x in arr)
            if isinstance(raw, dict):
                live_controls = raw.get("funnel", {}).get("live_control_check", []) or []
            for x in arr:
                t_str = str(x.get("tier", ""))
                lbl_str = str(x.get("label", ""))
                if not include_demo and lbl_str.startswith(("PRERELEASE_", "DEMO_", "CONTROL_")):
                    continue
                if t_str.startswith(("TIER_1_", "IMPOSTOR_", "TOI_MASS_CONFIRMATION")):
                    tier1.append(x)
        except Exception:
            pass
    if not w1_latest:
        tier1, w1_run_counts = _collect_tier1_records(include_demo=include_demo)

    lines.append("")
    lines.append("## 3. Wave 1 Finalists (Exoplanets + Dormant BHs)")
    if w1_latest:
        lines.append(f"- **Pass Manifest:** `{w1_latest}`")
    lines.append(f"- **Latest Sweep Counts:** `{dict(w1_run_counts)}`")
    if live_controls:
        ctrl_summary = ", ".join(f"{c.get('label')}={c.get('tier')} (dChi2={c.get('delta_chi2')})" for c in live_controls)
        lines.append(f"- **Live Controls:** {ctrl_summary}")
    if tier1:
        lines.append("| Label | Tier | Gaia ID | Dist (ly) | P (d) | M2 | dChi2 | SED / Scan |")
        lines.append("| :--- | :--- | :--- | ---: | ---: | :--- | ---: | :--- |")
        for rec in tier1[:15]:
            kep = rec.get("keplerian", {})
            plx = max(float(kep.get("astrometry", {}).get("plx_mas", 1e-4)), 1e-4)
            d_ly = (1000.0 / plx) * PC_TO_LY
            dm = kep.get("dark_mass", {})
            m2_str = f"{dm.get('m2_mjup', 0):.1f} MJ" if rec.get("prong") == "1A_PLANET" else f"{dm.get('m2_msun', 0):.2f} Msun"
            aud = rec.get("skeptic_audit", {})
            sed_v = str(aud.get("sed_companion_test", {}).get("verdict", ""))[:22]
            scan_v = str(aud.get("scan_geometry", {}).get("scan_geometry_flag", ""))
            lines.append(
                f"| `{rec.get('label')}` | `{rec.get('tier')}` | `{rec.get('source_id')}` | {d_ly:.0f} | "
                f"{float(kep.get('period_day', 0)):.1f} | {m2_str} | {float(rec.get('delta_chi2') or 0):.0f} | `{sed_v}` / `{scan_v}` |"
            )
    else:
        lines.append("- No Tier-1 / Impostor / TOI-confirmation finalists in this pass.")

    # Waves 3, 4, 5 compact metrics
    lines.append("")
    lines.append("## 4. Waves 3, 4 & 5 Highlights")
    w3_json = _latest_json(DATA / "wave3", "wave3_*_gravity_test.json") or _latest_json(DATA / "wave3", "*.json")
    if w3_json:
        try:
            d3 = json.loads(w3_json.read_text(encoding="utf-8"))
            nc = d3.get("newtonian_null_control", {}).get("hwang2022", {})
            if nc:
                lines.append(
                    f"- **Wave 3 Gravity (`{w3_json.name}`):** clean={d3.get('n_clean_binaries')}, "
                    f"Newtonian Null (Hwang+22) gamma_g={nc.get('gamma_g_mle', float('nan')):.3f} +/- {nc.get('gamma_g_1sigma', float('nan')):.3f}"
                )
        except Exception:
            pass

    w4_json = _latest_json(DATA / "wave4", "wave4_microlensing_results_*.json")
    if w4_json:
        try:
            d4 = json.loads(w4_json.read_text(encoding="utf-8")).get("results", [])
            hits4 = [x for x in d4 if x.get("significant_astrometric_lens")]
            lines.append(f"- **Wave 4 Microlensing (`{w4_json.name}`):** evaluated={len(d4)}, significant_hits={len(hits4)}")
            for h in hits4[:5]:
                f = h.get("fit", {})
                lines.append(f"  - `sid={h['source_id']}`: theta_E={f.get('theta_e_mas', 0):.2f} mas (SNR={f.get('theta_e_snr', 0):.1f}, dChi2={f.get('delta_chi2_vs_single', 0):.1f})")
        except Exception:
            pass

    w5_json = _latest_json(DATA / "wave5_kinematics", "kinematics_*_results.json")
    if w5_json:
        try:
            d5 = json.loads(w5_json.read_text(encoding="utf-8"))
            oort = d5.get("oort_cloud_encounters", [])
            hvs = d5.get("hypervelocity_escapers", [])
            gc_hvs = [x for x in hvs if x.get("gc_origin_consistent")]
            lines.append(f"- **Wave 5 Kinematics (`{w5_json.name}`):** Oort<0.6pc={len(oort)}, Unbound HVS={len(hvs)} (GC-origin={len(gc_hvs)})")
        except Exception:
            pass

    if not any([w3_json, w4_json, w5_json]):
        lines.append("- Waves 3/4/5 not yet run in this mode.")

    # Contact Sheets & Release Kits
    lines.append("")
    lines.append("## 5. Visual Contact Sheets & Compiled Release Kits")
    sheets_json = sheets_manifest_path or (LOGS / "tier1_contact_sheets.json")
    if sheets_json.exists():
        try:
            sm = json.loads(sheets_json.read_text(encoding="utf-8"))
            for s in sm.get("sheets", []):
                lines.append(f"- **Contact Sheet:** `{s['sheet']}` ({', '.join(s['candidates'])})")
        except Exception:
            pass
    if OUTREACH_DIR.exists():
        recent_kits = sorted(
            [
                p for p in OUTREACH_DIR.iterdir()
                if p.is_dir()
                and (p / "paper.pdf").exists()
                and (include_demo or not p.name.startswith(("DEMO_", "TEST_CONVEYOR_", "DRYRUN_")))
            ],
            key=lambda p: p.stat().st_mtime,
            reverse=True,
        )[:4]
        for kit in recent_kits:
            lines.append(f"- **Release Kit:** `{kit}` (`paper.pdf`, `reproducibility_bundle.zip`, `social_hero_card.png`)")

    # Next Agent Actions
    lines.append("")
    lines.append("## 6. Next Agent Actions (Low-Token Protocol)")
    if failed_stages:
        lines.append(f"1. Inspect ONLY the failing stage log(s): {', '.join('`' + r['log'] + '`' for r in failed_stages)}.")
        lines.append("2. If schema mismatch, edit `data/wave1/dr4_schema_map.json` and re-run with `--resume`.")
    else:
        lines.append("1. Visually audit the pass-scoped contact sheets listed in Section 5 via `read_file` (Pass 2 uses its own prefix and will not delete Pass 1 sheets).")
        lines.append("2. Double-check Day-1 arXiv / A&A novelty for Tier-1 finalists and run any custom forensic audit needed.")
        lines.append("3. If Wave 3 Newtonian null control passed (`gamma_g ~ 1.00`), run Wave 3 with `--unblind`.")
        lines.append("4. Recommend `/compact` (or fresh chat) before deep forensic follow-ups or final paper polishing.")

    LOGS.mkdir(parents=True, exist_ok=True)
    text_out = "\n".join(lines) + "\n"
    if pass_id:
        scoped_brief = LOGS / f"BLITZ_STATUS_BRIEF_{pass_id}.md"
        tmp_sb = scoped_brief.with_name(f".{scoped_brief.name}.tmp.{os.getpid()}")
        tmp_sb.write_text(text_out, encoding="utf-8")
        os.replace(tmp_sb, scoped_brief)
    tmp_br = BRIEF_PATH.with_name(f".{BRIEF_PATH.name}.tmp.{os.getpid()}")
    tmp_br.write_text(text_out, encoding="utf-8")
    os.replace(tmp_br, BRIEF_PATH)
    return BRIEF_PATH


def main() -> None:
    parser = argparse.ArgumentParser(description="Master Gaia DR4 Blitz Orchestrator (Planets-First Land Rush Default)")
    parser.add_argument("--mode", choices=["dry-run", "live"], default="dry-run")
    parser.add_argument("--prong", choices=["1a", "1b", "both"], default="1a", help="Wave 1 science prong (default: 1a planets-first)")
    parser.add_argument("--waves", type=str, default="", help="Comma-separated subset of stages (default live: probe,blocklist,wave1,sheets; add wave3,wave4,wave5,package explicitly)")
    parser.add_argument("--all-waves", action="store_true", help="Include Waves 3, 4, 5 in live run (still excludes auto-packaging)")
    parser.add_argument("--resume", action="store_true", help="Skip stages already marked DONE for identical config in logs/blitz_state.json")
    parser.add_argument("--max-datalink", type=int, default=60)
    parser.add_argument("--batch-size", type=int, default=25, help="Source IDs per ESA DataLink batch request (<=45)")
    parser.add_argument("--sniper-only", action="store_true", help="Wave 1 runs fast sniper VIP pass only")
    parser.add_argument("--reuse-catalog", action="store_true", help="Reuse Pass-1 scored Parquet catalogs without re-querying TAP")
    parser.add_argument("--skip-audited", action="store_true", help="Skip targets already audited in prior live passes")
    parser.add_argument("--next-pass", action="store_true", help="Shorthand for Pass 2/3/4+: --reuse-catalog --skip-audited --waves wave1,sheets")
    parser.add_argument("--unblind-wave3", action="store_true", help="Unblind Wave 3 low-acceleration MOND bins")
    parser.add_argument("--models", type=str, default="Gemini 4 Neon/Antigravity")
    parser.add_argument("--no-fetch-cutouts", action="store_true", help="Skip remote cutout downloads during contact sheet build")
    args = parser.parse_args()

    if args.next_pass:
        args.reuse_catalog = True
        args.skip_audited = True
        if not args.waves:
            args.waves = "wave1,sheets"

    state = _load_state()
    if not args.resume and not args.next_pass:
        state = {"mode": args.mode, "started_utc": datetime.now(timezone.utc).isoformat(), "stages": {}}
        _save_state(state)

    if args.mode == "dry-run":
        stage_defs = [
            ("wave1_dry", [PY, str(SCRIPTS / "wave1_full_sweep.py"), "--mode", "dry-run", "--quiet"]),
            (
                "sheets_dry",
                [PY, str(SCRIPTS / "build_tier1_contact_sheet.py"), "--include-demo"]
                + (["--no-fetch"] if args.no_fetch_cutouts else []),
            ),
        ]
    else:
        w1_cmd = [
            PY, str(SCRIPTS / "wave1_full_sweep.py"),
            "--mode", "live",
            "--prong", args.prong,
            "--max-datalink", str(args.max_datalink),
            "--batch-size", str(args.batch_size),
            "--quiet",
        ]
        if args.sniper_only:
            w1_cmd.append("--sniper-only")
        if args.reuse_catalog:
            w1_cmd.append("--reuse-catalog")
        if args.skip_audited:
            w1_cmd.append("--skip-audited")
        w3_cmd = [PY, str(SCRIPTS / "wave3_dr4_gravity_test.py"), "--schema", "gaiadr4", "--d-max-pc", "180"]
        if args.unblind_wave3:
            w3_cmd.append("--unblind")
        all_live_stages = [
            ("probe", [PY, str(SCRIPTS / "wave1_launch_sweep.py"), "--mode", "run"]),
            ("blocklist", [PY, str(SCRIPTS / "fetch_day1_arxiv_blocklist.py")]),
            ("wave1", w1_cmd),
            ("wave3", w3_cmd),
            ("wave4", [PY, str(SCRIPTS / "wave4_launch_sweep.py"), "--min-te", "40", "--max-targets", "60"]),
            ("wave5", [PY, str(SCRIPTS / "wave5_kinematics_launch.py"), "--schema", "gaiadr4"]),
            (
                "sheets",
                [PY, str(SCRIPTS / "build_tier1_contact_sheet.py")]
                + (["--no-fetch"] if args.no_fetch_cutouts else []),
            ),
            # NOTE: `package` is intentionally NOT in default Phase A; defaults to candidate mode!
            ("package", [PY, str(SCRIPTS / "stage1_to_stage2_packager.py"), "--claim-mode", "candidate", "--models", args.models]),
        ]
        if args.waves:
            selected = {w.strip() for w in args.waves.split(",") if w.strip()}
            stage_defs = [s for s in all_live_stages if s[0] in selected]
        elif args.all_waves:
            stage_defs = [s for s in all_live_stages if s[0] != "package"]
        else:
            # Default Day-1 Planets-First Land Rush (Phase A only — no auto-packaging!)
            stage_defs = [s for s in all_live_stages if s[0] in ("probe", "blocklist", "wave1", "sheets")]

    run_pass_tag = f"{datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')}_{os.getpid()}"
    print(f"=== Gaia DR4 Blitz Orchestrator ({args.mode}, prong={args.prong}, pass={run_pass_tag}) — {len(stage_defs)} stages ===")
    results: list[dict[str, Any]] = []
    active_w1_manifest: Path | None = None
    active_sheets_manifest: Path | None = None
    for name, cmd in stage_defs:
        eff_cmd = list(cmd)
        # Never skip wave1/sheets on --next-pass even if --resume was also passed
        eff_resume = args.resume and not (args.next_pass and name in ("wave1", "sheets"))
        extra_sig = ""
        if name == "sheets" and args.mode == "live":
            active_w1_manifest = active_w1_manifest or _latest_json(DATA / "wave1", "wave1_live_results_*.json")
            if active_w1_manifest and active_w1_manifest.exists():
                sheet_prefix = f"tier1_contact_sheet_{run_pass_tag}"
                eff_cmd.extend(["--manifest", str(active_w1_manifest), "--prefix", sheet_prefix])
                active_sheets_manifest = LOGS / f"{sheet_prefix}.json"
                extra_sig = f" | manifest={active_w1_manifest.name}:{int(active_w1_manifest.stat().st_mtime)}"
        sig = " ".join(eff_cmd) + extra_sig
        rec = _run_stage(name, eff_cmd, state=state, resume=eff_resume, config_sig=sig, pass_tag=run_pass_tag if args.next_pass else "")
        results.append(rec)
        if name == "wave1" and rec["status"] == "DONE" and args.mode == "live":
            active_w1_manifest = _latest_json(DATA / "wave1", "wave1_live_results_*.json")
        # Hard-stop only if DR4 isn't live yet or schema probe failed in live mode
        if name == "probe" and rec["status"] != "DONE":
            print("  [HALT] Probe did not clear (DR4 not live yet or mirror error). Writing brief and exiting.")
            break
        if name == "probe" and args.mode == "live":
            probe_json = DATA / "wave1" / "dr4_schema_probe.json"
            if probe_json.exists():
                sd = json.loads(probe_json.read_text(encoding="utf-8")).get("schema_diff", {})
                if not sd.get("schema_ok", False):
                    rec["status"] = "BLOCKED"
                    rec["returncode"] = 3
                    rec["tail"] = "Schema mismatch — see logs/schema_diff.md & patch data/wave1/dr4_schema_map.json"
                    state["stages"][name] = rec
                    _save_state(state)
                    print("  [HALT] Schema mismatch detected! Patch data/wave1/dr4_schema_map.json then run --resume.")
                    break
        if name == "wave1" and rec["status"] != "DONE":
            print("  [HALT] Wave 1 did not succeed; stopping before sheets/downstream stages.")
            break

    brief = write_status_brief(
        args.mode,
        results,
        include_demo=(args.mode == "dry-run"),
        pass_id=run_pass_tag if args.mode == "live" else "",
        w1_manifest=active_w1_manifest,
        sheets_manifest_path=active_sheets_manifest,
    )
    print(f"=== Orchestrator finished -> read ONLY {brief} ===")

    # Propagate non-zero exit status on BLOCKED or FAILED stages!
    if any(r.get("status") == "FAILED" for r in results):
        sys.exit(1)
    if any(r.get("status") == "BLOCKED" for r in results):
        sys.exit(2)


if __name__ == "__main__":
    main()
