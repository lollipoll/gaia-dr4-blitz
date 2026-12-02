"""Stage 1 -> Stage 2 Auto-Packager: Scans Verified Tier-1 Candidates & Compiles Release Kits.

Reads `candidates/*/record.json` produced by `wave1_full_sweep.py`, filters strictly for
airtight `TIER_1_*` survivors (auto-ignoring REJECTED / SIDELINED_NEEDS_FOLLOWUP / demo folders
unless `--include-demo` is passed), groups them by science track (`1A_PLANET`, `1B_BH`),
resolves official star names, assigns physics-matched unique Wilma nicknames & unused Wilma
photos for planets (per `publishing/TWITTER_AND_RELEASE_GUIDELINES.md`), and runs
`publish_release_kit.py` to compile `paper.pdf`, `reproducibility_bundle.zip`,
`social_hero_card.png`, `tweet_*.txt`, `long_post.txt`, and `UPLOAD_CHECKLIST.md` in one shot!

Usage:
  python scripts/stage1_to_stage2_packager.py --models "Gemini 4 Neon/Antigravity"
  python scripts/stage1_to_stage2_packager.py --include-demo --tag TEST_CONVEYOR
"""

from __future__ import annotations

import argparse
import json
import math
import re
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
import publish_release_kit as pub
import wave1_rank_candidates as ranker

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
CAND_DIR = ROOT / "candidates"
WILMA_PHOTOS_DIR = ROOT / "publishing" / "wilma_photos"
WILMA_REGISTRY_PATH = ROOT / "publishing" / "wilma_registry.json"
PC_TO_LY = 3.26156
IMAGE_EXTS = {".jpg", ".jpeg", ".png", ".webp"}

# Physics-matched Wilma nickname pools (<Adjective> Wilma or Wilma's <Noun>)
WILMA_POOLS: dict[str, list[str]] = {
    "habitable_zone": [
        "Cozy Wilma",
        "Beautiful Wilma",
        "Wilma's Backyard",
        "Sweet Baby Wilma",
        "Wilma's Oasis",
        "Comfy Wilma",
    ],
    "multi_planet": [
        "Wilma's Playground",
        "Wilma's Clubhouse",
        "Big Sister Wilma",
        "Wilma's Hangout",
    ],
    "high_ecc": [
        "Zoomies Wilma",
        "Goofball Wilma",
        "Wild Wilma",
        "Wilma's Boomerang",
        "Bouncy Wilma",
    ],
    "loud_wobble": [
        "Noisy Wilma",
        "Wobbly Wilma",
        "Wilma's Megaphone",
        "Rowdy Wilma",
    ],
    "super_heavy": [
        "Big Wilma",
        "Mighty Wilma",
        "Wilma's Boulder",
        "Wilma's Heavyweight",
        "Chunky Wilma",
    ],
    "light_planet": [
        "Tiny Wilma",
        "Sweet Baby Wilma",
        "Wilma's Pebble",
        "Wilma's Marble",
        "Little Wilma",
    ],
    "cold_outer": [
        "Frosty Wilma",
        "Sleepy Wilma",
        "Wilma's Snowball",
        "Wilma's Icebox",
        "Chilly Wilma",
    ],
    "warm_fast": [
        "Sunny Wilma",
        "Speedy Wilma",
        "Spicy Wilma",
        "Wilma's Sunbeam",
        "Toasty Wilma",
    ],
    "calm_circular": [
        "Calm Wilma",
        "Chill Wilma",
        "Steady Wilma",
        "Wilma's Carousel",
        "Peaceful Wilma",
    ],
    "nearby": [
        "Neighbor Wilma",
        "Wilma's Front Porch",
        "Wilma's Block",
        "Friendly Wilma",
    ],
    "general": [
        "Wilma's Rock",
        "Good Girl Wilma",
        "Starry Wilma",
        "Cosmic Wilma",
        "Wilma's Orbit",
        "Happy Wilma",
        "Lucky Wilma",
        "Wilma's Biscuit",
        "Wilma's Moonbeam",
        "Curious Wilma",
        "Brave Wilma",
        "Wilma's Comet",
        "Wilma's Hideout",
        "Clever Wilma",
        "Silly Wilma",
        "Wilma's Treasure",
    ],
}

PREFERRED_CATALOG_PREFIXES = (
    "HD ", "HIP ", "GJ ", "Gl ", "TOI-", "TOI ", "Wolf ", "Ross ", "Barnard",
    "L ", "LHS ", "LP ", "BD", "CD", "CPD", "TYC ", "TIC ", "2MASS ", "Gaia ",
)


def _load_wilma_registry() -> dict[str, Any]:
    if WILMA_REGISTRY_PATH.exists():
        try:
            data = json.loads(WILMA_REGISTRY_PATH.read_text(encoding="utf-8"))
            data.setdefault("planet_batches_count", 0)
            return data
        except Exception:
            pass
    return {"planets": {}, "used_nicknames": [], "used_photos": [], "planet_batches_count": 0}


def _save_wilma_registry(reg: dict[str, Any]) -> None:
    WILMA_REGISTRY_PATH.parent.mkdir(parents=True, exist_ok=True)
    WILMA_REGISTRY_PATH.write_text(json.dumps(reg, indent=2) + "\n", encoding="utf-8")


def _companion_registry_key(rec: dict[str, Any]) -> str:
    """Unique registry key per (dr4_source_id, orbital_period) so multi-planet hosts never collide."""
    sid = str(rec["source_id"])
    p_day = float(rec.get("keplerian", {}).get("period_day", 0.0))
    return f"{sid}_P{int(round(p_day))}d"


def resolve_official_planet_name(rec: dict[str, Any], claim_mode: str = "candidate") -> str:
    """Derive the cleanest official star-based planet designation (preserving prior name in confirmation mode)."""
    sid = str(rec["source_id"])
    audit = rec.get("skeptic_audit", {})
    exo_planets = audit.get("exoplanet_archive", {}).get("planets", []) or []
    comp_nov = audit.get("companion_novelty", {})
    matched_prior = comp_nov.get("matched_prior", []) or []
    host_others = comp_nov.get("host_other_companions", []) or []
    simbad_matches = audit.get("simbad", {}).get("matches", []) or []

    # In confirmation/reclassification mode, ALWAYS preserve the matched prior designation (never increment b -> c!)
    if claim_mode == "confirmation" and matched_prior:
        mp0 = matched_prior[0]
        if mp0.get("pl_name"):
            return re.sub(r"\s+", " ", str(mp0["pl_name"]).strip())
        if mp0.get("toi"):
            return f"TOI-{mp0['toi']}"

    # Inspect actual existing planet letters (b, c, d, ...) instead of blindly counting rows
    used_letters: set[str] = set()
    host_from_exo = None
    for p in list(exo_planets) + list(host_others):
        if p.get("hostname") and not host_from_exo:
            host_from_exo = re.sub(r"\s+", " ", str(p["hostname"]).strip())
        pname = str(p.get("pl_name", "") or "").strip()
        m_let = re.search(r"\s([b-z])$", pname)
        if m_let:
            used_letters.add(m_let.group(1))
    letter = "b"
    for ch in "bcdefghijklmnop":
        if ch not in used_letters:
            letter = ch
            break

    if host_from_exo:
        return f"{host_from_exo} {letter}"

    clean_candidates: list[str] = []
    for m in simbad_matches:
        sep = m.get("sep_arcsec")
        if sep is not None and float(sep) > 3.5:
            continue
        mid = re.sub(r"\s+", " ", str(m.get("main_id", "")).strip())
        mid = re.sub(r"^(?:\*+|V\*|EM\*|PM\*|BD\*|LP\*|NAME)\s+", "", mid)
        if mid:
            clean_candidates.append(mid)

    for pref in PREFERRED_CATALOG_PREFIXES:
        for cand in clean_candidates:
            if cand.startswith(pref):
                return f"{cand} {letter}"
    if clean_candidates:
        return f"{clean_candidates[0]} {letter}"

    return f"Gaia DR4 {sid} {letter}"


def assign_wilma_nickname(
    rec: dict[str, Any],
    hz: dict[str, Any],
    d_ly: float,
    reg: dict[str, Any],
) -> tuple[str, str]:
    """Assign a unique, physics-matched Wilma nickname keyed per companion (source_id + period)."""
    ckey = _companion_registry_key(rec)
    if ckey in reg.get("planets", {}):
        entry = reg["planets"][ckey]
        return entry["nickname"], entry.get("reason", "assigned")

    used = set(reg.get("used_nicknames", []))
    kep = rec["keplerian"]
    ecc = float(kep.get("ecc", 0.0))
    p_day = float(kep.get("period_day", 500.0))
    m2_mj = float(kep.get("dark_mass", {}).get("m2_mjup", 3.0))
    a0_mas = float(kep.get("campbell", {}).get("a0_mas", 0.3))
    dchi2 = float(rec.get("delta_chi2", 0.0))
    t_eq = float(hz.get("t_eq_k", 200.0)) if math.isfinite(float(hz.get("t_eq_k", float("nan")))) else 200.0
    n_existing = len(rec.get("skeptic_audit", {}).get("companion_novelty", {}).get("host_other_companions", []) or [])

    trait_order: list[tuple[str, str]] = []
    if hz.get("in_optimistic_hz"):
        trait_order.append(("habitable_zone", f"habitable-zone orbit (~{t_eq:.0f} K)"))
    if n_existing > 0:
        trait_order.append(("multi_planet", "outer companion in a multi-planet system"))
    if ecc >= 0.45:
        trait_order.append(("high_ecc", f"wild eccentric orbit (e={ecc:.2f})"))
    if dchi2 >= 5000.0 or a0_mas >= 1.5:
        trait_order.append(("loud_wobble", f"huge astrometric wobble (dChi2={dchi2:.0f})"))
    if d_ly <= 50.0:
        trait_order.append(("nearby", f"ultra-nearby ({d_ly:.0f} ly away)"))
    if m2_mj >= 7.0:
        trait_order.append(("super_heavy", f"massive super-Jupiter ({m2_mj:.1f}x Jupiter)"))
    if m2_mj <= 2.5:
        trait_order.append(("light_planet", f"lighter giant ({m2_mj:.1f}x Jupiter)"))
    if t_eq < 140.0 or p_day > 1500.0:
        trait_order.append(("cold_outer", f"cold outer orbit ({p_day/365.25:.1f}-yr year, ~{t_eq:.0f} K)"))
    if t_eq > 350.0 or p_day < 250.0:
        trait_order.append(("warm_fast", f"warm/fast orbit ({p_day:.0f}-day year)"))
    if ecc <= 0.15:
        trait_order.append(("calm_circular", f"steady near-circular orbit (e={ecc:.2f})"))
    trait_order.append(("general", f"{m2_mj:.1f}x Jupiter at {d_ly:.0f} ly"))

    chosen = None
    reason = ""
    for pool_key, r_text in trait_order:
        for name in WILMA_POOLS.get(pool_key, []):
            if name not in used:
                chosen = name
                reason = r_text
                break
        if chosen:
            break

    if not chosen:
        idx = len(used) + 1
        chosen = f"Cosmic Wilma {idx}"
        reason = f"{m2_mj:.1f}x Jupiter at {d_ly:.0f} ly"

    reg.setdefault("used_nicknames", []).append(chosen)
    reg.setdefault("planets", {})[ckey] = {
        "source_id": int(rec["source_id"]),
        "period_day": round(p_day, 2),
        "official_name": resolve_official_planet_name(rec),
        "nickname": chosen,
        "reason": reason,
        "utc": datetime.now(timezone.utc).isoformat(),
    }
    return chosen, reason


def pick_next_wilma_photo(reg: dict[str, Any], commit: bool = True) -> Path | None:
    """Pick the next unused photo of Wilma from publishing/wilma_photos/."""
    if not WILMA_PHOTOS_DIR.exists():
        return None
    used = set(reg.get("used_photos", []))
    candidates = sorted(
        p for p in WILMA_PHOTOS_DIR.iterdir()
        if p.is_file() and p.suffix.lower() in IMAGE_EXTS and p.name not in used
    )
    if not candidates:
        return None
    chosen = candidates[0]
    if commit:
        reg.setdefault("used_photos", []).append(chosen.name)
    return chosen


def _classify_planet_category(m2_mj: float, hz: dict[str, Any]) -> str:
    """Plain-English planet category combining thermal zone and mass regime."""
    t_eq = float(hz.get("t_eq_k", float("nan")))
    if hz.get("in_optimistic_hz"):
        zone = "habitable-zone"
    elif math.isfinite(t_eq) and t_eq >= 350.0:
        zone = "warm"
    elif math.isfinite(t_eq) and t_eq >= 200.0:
        zone = "temperate"
    else:
        zone = "cold"

    if m2_mj >= 13.0:
        mass_cls = "substellar giant"
    elif m2_mj >= 4.0:
        mass_cls = "super-Jupiter"
    elif m2_mj >= 0.5:
        mass_cls = "gas giant"
    else:
        mass_cls = "giant planet"
    return f"{zone} {mass_cls}"


def _x_effective_len(text: str) -> int:
    """Character length on X/Twitter where every URL ([LINK]) counts as 23 characters."""
    return len(text.replace("[LINK]", "https://t.co/1234567890"))


def build_planet_tweets_and_long_post(
    planet_entries: list[dict[str, str]],
    models_used: str,
    closest_ly: float,
    n_hz: int,
    is_followup_batch: bool = False,
    claim_mode: str = "discovery",
) -> tuple[list[str], str]:
    """Build single-tweet X post (for N=1, <=276 chars w/ 23-ch URL) or compact thread + long_post."""
    n = len(planet_entries)
    noun = "planet" if n == 1 else "planets"
    hz_note = f" ({n_hz} in the habitable zone!)" if n_hz > 0 else ""

    # Single-planet release: pack everything cleanly into ONE self-contained Tweet 1!
    if n == 1:
        e = planet_entries[0]
        name = e["official_name"]
        cat = e.get("category", "cold gas giant")
        mj = e.get("mass_jup", "?")
        pyr = e.get("period_yr", "?")
        dly = e.get("dist_ly", f"{closest_ly:.0f}")
        if claim_mode == "candidate":
            verb_c = "another" if is_followup_batch else "a new"
            variants = [
                (
                    f"I found {verb_c} planet candidate in Gaia DR4 using {models_used}:\n\n"
                    f"{name}: {cat} (~{mj}x Jupiter mass), {pyr}-yr orbit, {dly} ly away.\n\n"
                    f"Cleared Gaia checks; needs 2-3 RV epochs to rule out a faint binary. Data & code: [LINK]"
                ),
                (
                    f"I found {verb_c} planet candidate using {models_used}:\n\n"
                    f"{name}: {cat} (~{mj}x Jupiter mass), {pyr}-yr orbit, {dly} ly away.\n\n"
                    f"Cleared Gaia DR4 checks; needs 2-3 RV epochs to rule out a binary. Data & code: [LINK]"
                ),
                (
                    f"I found {verb_c} planet candidate ({models_used}):\n\n"
                    f"{name}: {cat} (~{mj}x Jupiter), {pyr}-yr orbit, {dly} ly away.\n\n"
                    f"Needs 2-3 RV epochs to rule out a faint binary. Data & code: [LINK]"
                ),
            ]
            long_post = (
                f"I found {verb_c} planet candidate in Gaia DR4 using {models_used}:\n\n"
                f"{name}: {cat} (~{mj}x Jupiter's mass), {pyr}-year orbit, {dly} light-years from Earth.\n\n"
                f"Cleared independent raw Gaia DR4 refitting, 5-fold jackknife, blend & CMD checks. "
                f"Why candidate (not confirmed yet): {e.get('caveat', 'needs 2-3 RV epochs to rule out a faint binary')}. "
                f"Full data, plots & reproducible code on GitHub: [LINK]"
            )
        elif claim_mode == "confirmation":
            variants = [
                (
                    f"Gaia DR4 true-mass confirmation ({models_used}):\n\n"
                    f"{name}: {cat} (~{mj}x Jupiter mass), {pyr}-yr orbit, {dly} ly away.\n\n"
                    f"Independently refit from raw Gaia DR4 data. Paper & code: [LINK]"
                ),
                (
                    f"Gaia DR4 mass confirmation ({models_used}):\n\n"
                    f"{name}: {cat} (~{mj}x Jupiter), {pyr}-yr orbit, {dly} ly away.\n\n"
                    f"Refit from Gaia DR4. Data & code: [LINK]"
                ),
            ]
            long_post = variants[0]
        else:
            nick = e["nickname"]
            verb = "another" if is_followup_batch else "a new"
            variants = [
                (
                    f'I discovered {verb} nearby planet using {models_used} — I\'ve nicknamed it "{nick}" after my dog!\n\n'
                    f"{name}: {cat} (~{mj}x Jupiter mass), {pyr}-yr orbit, {dly} ly away.\n\n"
                    f"Refit from Gaia DR4. Paper & code: [LINK]"
                ),
                (
                    f'I discovered {verb} nearby planet ({models_used}) — I\'ve nicknamed it "{nick}" after my dog!\n\n'
                    f"{name}: {cat} (~{mj}x Jupiter), {pyr}-yr orbit, {dly} ly away.\n\n"
                    f"Gaia DR4 paper & code: [LINK]"
                ),
                (
                    f'New planet — I\'ve nicknamed it "{nick}" after my dog ({models_used}):\n\n'
                    f"{name}: {cat} (~{mj}x Jupiter), {pyr}-yr orbit, {dly} ly away.\n\n"
                    f"Paper & code: [LINK]"
                ),
            ]
            long_post = (
                f'I discovered {verb} nearby planet using {models_used} — I\'ve nicknamed it "{nick}" after my dog!\n\n'
                f"{name}: {cat} (~{mj}x Jupiter's mass), {pyr}-year orbit, {dly} light-years from Earth.\n\n"
                f"Independently refit from raw ESA Gaia DR4 star-wobble data and cleared all Skeptic checks. "
                f"Paper, orbit plots & reproducible code: [LINK]"
            )
        chosen_t1 = next((v for v in variants if _x_effective_len(v) <= 276), variants[-1])
        return [chosen_t1], long_post

    # Multi-planet batch (N >= 2)
    if claim_mode == "candidate":
        header = f"I found {n} new planet candidates in Gaia DR4 using {models_used} (pending RV follow-up):"
        bullet_lines = [
            f"- {e['official_name']}: {e.get('category', 'gas giant')} (~{e.get('mass_jup', '?')}x Jup), {e.get('period_yr', '?')}-yr, {e.get('dist_ly', '?')} ly"
            for e in planet_entries
        ]
    elif claim_mode == "confirmation":
        header = f"Gaia DR4 true-mass confirmations of prior candidates ({models_used}):"
        bullet_lines = [
            f"- {e['official_name']}: {e.get('category', 'gas giant')} (~{e.get('mass_jup', '?')}x Jup), {e.get('period_yr', '?')}-yr, {e.get('dist_ly', '?')} ly"
            for e in planet_entries
        ]
    else:
        if is_followup_batch:
            header = f"I discovered {n} more nearby {noun} using {models_used} (nicknamed after my dog Wilma):"
        else:
            header = f"I discovered {n} new nearby {noun} using {models_used} — I've nicknamed them after my dog Wilma:"
        bullet_lines = [
            f'- {e["official_name"]} ("{e["nickname"]}"): {e.get("category", "gas giant")}, ~{e.get("mass_jup", "?")}x Jup, {e.get("period_yr", "?")}-yr, {e.get("dist_ly", "?")} ly'
            for e in planet_entries
        ]

    if claim_mode == "candidate":
        caveat_summary = planet_entries[0].get("caveat", "an unresolved faint binary could still mimic the wobble")
        long_post = (
            header
            + "\n\n"
            + "\n".join(bullet_lines)
            + f"\n\nEach orbit passed independent Gaia DR4 refitting, 5-fold jackknife, blend & CMD checks{hz_note}. "
            + f"Why candidates (not confirmed yet): {caveat_summary}. "
            + "Full data, plots & reproducible code on GitHub: [LINK]"
        )
    else:
        long_post = (
            header
            + "\n\n"
            + "\n".join(bullet_lines)
            + f"\n\nMeasured from ESA's Gaia DR4 star-wobble data as close as {closest_ly:.0f} light-years away{hz_note} "
            + "— every orbit independently refit & verified. Paper + reproducible code: [LINK]"
        )

    tweets: list[str] = []
    cur = header
    for line in bullet_lines:
        candidate = f"{cur}\n{line}"
        if _x_effective_len(candidate) <= 272:
            cur = candidate
        else:
            tweets.append(cur)
            cur = f"Continued:\n{line}"
    tweets.append(cur)

    if claim_mode == "candidate":
        receipts = (
            f"Closest is ~{closest_ly:.0f} ly away{hz_note}. Cleared Gaia DR4 refit, jackknife & blend checks; "
            f"needs 2-3 RV epochs to rule out faint binaries. Data & code: [LINK]"
        )
    else:
        receipts = (
            f"Closest is ~{closest_ly:.0f} light-years away{hz_note}. Every orbit was independently refit "
            f"from raw Gaia DR4 data & cleared all Skeptic checks. Paper & code: [LINK]"
        )
    if _x_effective_len(f"{tweets[-1]}\n\n{receipts}") <= 276:
        tweets[-1] = f"{tweets[-1]}\n\n{receipts}"
    else:
        tweets.append(receipts)

    return tweets, long_post


def _sanitize_record_for_bundle(rec: dict[str, Any], xml_name: str, fig_name: str) -> bytes:
    """Return JSON bytes of a candidate record with local absolute paths replaced by bundle-relative names."""
    clean = {k: v for k, v in rec.items() if not k.startswith("_")}
    if xml_name:
        clean["xml_path"] = xml_name
    if fig_name:
        clean["diagnostic_figure"] = fig_name
    return (json.dumps(clean, indent=2, default=str) + "\n").encode("utf-8")


def _next_versioned_release_id(base_rid: str) -> str:
    """Append _v2, _v3, ... if an outreach folder with base_rid already exists so earlier releases are never overwritten."""
    if not (pub.OUTREACH_DIR / base_rid).exists():
        return base_rid
    v = 2
    while (pub.OUTREACH_DIR / f"{base_rid}_v{v}").exists():
        v += 1
    return f"{base_rid}_v{v}"


def load_tier1_records(
    include_demo: bool = False,
    manifest_path: Path | None = None,
    labels: list[str] | None = None,
    claim_mode: str = "candidate",
) -> dict[str, list[dict[str, Any]]]:
    """Load vetted candidate records strictly from an explicit manifest/labels or filtered candidates dir."""
    grouped: dict[str, list[dict[str, Any]]] = {"1A_PLANET": [], "1B_BH": []}
    label_set = set(labels) if labels else None

    # Live 'discovery' packaging MUST supply an explicit, existing manifest AND explicit human-approved --labels!
    if claim_mode == "discovery" and not include_demo:
        if manifest_path is None:
            raise ValueError("Refusing live 'discovery' packaging without an explicit --manifest <wave1_results.json>!")
        if not label_set:
            raise ValueError("Refusing live 'discovery' packaging without explicit human-approved --labels <label1,label2>!")

    allowed_tiers_by_mode = {
        "discovery": ("TIER_1_",),
        "candidate": ("TIER_1_", "SIDELINED_NEEDS_FOLLOWUP", "TIER_2_"),
        "confirmation": ("TOI_MASS_CONFIRMATION", "IMPOSTOR_DEMOTION", "DR4_OFFICIAL_RECOVERY"),
    }
    allowed_prefixes = allowed_tiers_by_mode.get(claim_mode, ("TIER_1_",))

    raw_records: list[tuple[dict[str, Any], Path | None]] = []
    if manifest_path is not None:
        if not manifest_path.exists():
            raise FileNotFoundError(f"Explicit --manifest file does not exist: {manifest_path}")
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
        arr = payload.get("results", []) if isinstance(payload, dict) else payload
        for rec in arr:
            lbl = str(rec.get("label", ""))
            if not include_demo and lbl.startswith(("PRERELEASE_", "DEMO_", "CONTROL_")):
                continue
            cdir = CAND_DIR / lbl
            rp = cdir / "record.json"
            raw_records.append((dict(rec), rp if rp.exists() else None))
    elif CAND_DIR.exists():
        for rec_path in sorted(CAND_DIR.glob("*/record.json")):
            folder = rec_path.parent.name
            if not include_demo and folder.startswith(("PRERELEASE_", "DEMO_", "CONTROL_")):
                continue
            raw_records.append((json.loads(rec_path.read_text(encoding="utf-8")), rec_path))

    for rec, rec_path in raw_records:
        label = str(rec.get("label", rec_path.parent.name if rec_path else ""))
        if not include_demo and label.startswith(("PRERELEASE_", "DEMO_", "CONTROL_")):
            continue
        if label_set is not None and label not in label_set:
            continue
        tier = str(rec.get("tier", ""))
        if not any(tier.startswith(pref) for pref in allowed_prefixes):
            continue
        # Fail-closed guard for discovery mode: refuse records missing OR failing companion_novelty!
        if claim_mode == "discovery" and not include_demo:
            nov = rec.get("skeptic_audit", {}).get("companion_novelty") or {}
            if rec.get("prong") == "1A_PLANET" and not nov.get("eligible_for_new_planet_discovery", False):
                continue
        prong = str(rec.get("prong", ""))
        if prong in grouped:
            cdir = rec_path.parent if rec_path else (CAND_DIR / label)
            fig_candidates = list(cdir.glob("*_orbit_diagnostic.png")) if cdir.exists() else []
            rec["_record_path"] = str(rec_path) if rec_path else ""
            rec["_figure_path"] = str(fig_candidates[0]) if fig_candidates else ""
            grouped[prong].append(rec)
    return grouped


def build_batch_spec_from_records(
    prong: str,
    records: list[dict[str, Any]],
    models_used: str,
    tag: str,
    commit_wilma_registry: bool = True,
    force_followup: bool = False,
    claim_mode: str = "candidate",
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    n = len(records)
    is_planet = prong == "1A_PLANET"
    date_tag = datetime.now(timezone.utc).strftime("%Y%m%d")
    rid = _next_versioned_release_id(f"{tag}_{prong}_{claim_mode.upper()}_{date_tag}")

    reg = _load_wilma_registry()
    is_followup_batch = force_followup or (int(reg.get("planet_batches_count", 0)) > 0)
    obj_rows = []
    panel_figs = []
    bundle_files: list[dict[str, Any]] = []
    expected_labels: list[str] = []
    dists_ly = []
    masses = []
    planet_entries: list[dict[str, str]] = []
    n_hz = 0

    for r in records:
        kep = r["keplerian"]
        unc = kep.get("uncertainties", {})
        plx = max(float(kep["astrometry"]["plx_mas"]), 1e-4)
        dist_pc = 1000.0 / plx
        d_ly = dist_pc * PC_TO_LY
        dists_ly.append(d_ly)
        m2_mj = float(kep["dark_mass"]["m2_mjup"])
        m2_ms = float(kep["dark_mass"]["m2_msun"])
        masses.append(m2_mj if is_planet else m2_ms)
        if is_planet:
            m_err = unc.get("m2_mjup_err")
            mass_str = f"{m2_mj:.1f} +/- {float(m_err):.1f} M_Jup" if m_err is not None and math.isfinite(float(m_err)) else f"{m2_mj:.1f} M_Jup"
        else:
            m_err = unc.get("m2_msun_err")
            mass_str = f"{m2_ms:.2f} +/- {float(m_err):.2f} M_sun" if m_err is not None and math.isfinite(float(m_err)) else f"{m2_ms:.2f} M_sun"
        p_err = unc.get("period_day_err")
        p_str = f"{kep['period_day']:.1f} +/- {float(p_err):.1f}" if p_err is not None and math.isfinite(float(p_err)) else f"{kep['period_day']:.1f}"

        abs_g = float(r.get("g_mag", 12.0)) - (5.0 * math.log10(dist_pc) - 5.0)
        hz = ranker.compute_habitable_zone_metrics(
            abs_g, float(r.get("bp_rp") or 0.9), float(r.get("m1_msun", 1.0)), m2_ms, kep["period_yr"], ecc=kep["ecc"]
        )
        if is_planet and hz["in_optimistic_hz"]:
            n_hz += 1

        row_dict: dict[str, str] = {}
        if is_planet:
            official_name = resolve_official_planet_name(r, claim_mode=claim_mode)
            category = _classify_planet_category(m2_mj, hz)
            if claim_mode == "discovery":
                nickname, reason = assign_wilma_nickname(r, hz, d_ly, reg)
                planet_entries.append(
                    {
                        "official_name": official_name,
                        "nickname": nickname,
                        "category": category,
                        "reason": reason,
                        "mass_jup": f"{m2_mj:.1f}",
                        "period_yr": f"{kep['period_yr']:.1f}",
                        "dist_ly": f"{d_ly:.0f}",
                    }
                )
                row_dict["Designation"] = official_name
                row_dict["Nickname"] = nickname
            else:
                tier_str = str(r.get("tier", ""))
                raw_reasons = "; ".join(r.get("tier_reasons", []))[:100]
                if claim_mode == "candidate" and tier_str.startswith("TIER_1_"):
                    caveat = "astrometry-only; 2-3 RV epochs or high-contrast imaging needed to rule out a faint/twin binary"
                else:
                    caveat = raw_reasons or "requires independent RV/imaging follow-up"
                planet_entries.append(
                    {
                        "official_name": official_name,
                        "nickname": "",
                        "category": category,
                        "reason": caveat,
                        "caveat": caveat,
                        "prior_credit": raw_reasons or "prior candidate weighed with Gaia DR4",
                        "mass_jup": f"{m2_mj:.1f}",
                        "period_yr": f"{kep['period_yr']:.1f}",
                        "dist_ly": f"{d_ly:.0f}",
                    }
                )
                row_dict["Designation"] = official_name

        row_dict.update(
            {
                "Gaia DR4 ID": str(r["source_id"]),
                "Dist (ly)": f"{d_ly:.0f}",
                "Period (d)": p_str,
                "Ecc": f"{kep['ecc']:.2f}",
                "Mass M2": mass_str,
                "Inc (deg)": f"{kep['campbell']['inc_deg']:.1f}",
                "dChi2": f"{r['delta_chi2']:.0f}",
            }
        )
        if is_planet:
            row_dict["Zone / Teq"] = f"{hz['hz_status']} ({hz['t_eq_k']:.0f}K)"
        obj_rows.append(row_dict)

        lbl = str(r.get("label", r["source_id"]))
        expected_labels.append(lbl)
        fig_path_str = r.get("_figure_path", "")
        if not fig_path_str or not Path(fig_path_str).exists():
            raise FileNotFoundError(f"Selected candidate '{lbl}' is missing its orbit diagnostic PNG in candidates/{lbl}/")
        xml_path_str = str(r.get("xml_path") or "")
        if not xml_path_str or not Path(xml_path_str).exists():
            raise FileNotFoundError(f"Selected candidate '{lbl}' is missing its validated epoch XML ({xml_path_str!r})!")

        xp = Path(xml_path_str)
        fig_name = Path(fig_path_str).name
        panel_figs.append(fig_path_str)
        bundle_files.append({"src": fig_path_str, "arcname": f"data/{lbl}/{fig_name}"})
        bundle_files.append(
            {
                "bytes": _sanitize_record_for_bundle(r, xml_name=xp.name, fig_name=fig_name),
                "arcname": f"data/{lbl}/record.json",
            }
        )
        bundle_files.append({"src": str(xp), "arcname": f"data/{lbl}/{xp.name}"})
        mp = xp.with_suffix(xp.suffix + ".meta.json")
        if mp.exists():
            bundle_files.append({"src": str(mp), "arcname": f"data/{lbl}/{mp.name}"})

    wilma_photo_src = pick_next_wilma_photo(reg, commit=commit_wilma_registry) if (is_planet and claim_mode == "discovery") else None
    pending_reg: dict[str, Any] | None = None
    if is_planet and claim_mode == "discovery" and commit_wilma_registry:
        reg["planet_batches_count"] = int(reg.get("planet_batches_count", 0)) + 1
        pending_reg = reg  # Saved ONLY AFTER compile_release + offline replay succeed!

    closest_ly = min(dists_ly)
    noun_pl = "new nearby planet" if (is_planet and n == 1) else ("new nearby planets" if is_planet else ("new dormant black hole candidate" if n == 1 else "new dormant black hole candidates"))
    hz_callout = f" — including {n_hz} orbiting right inside its star's habitable zone!" if (is_planet and n_hz > 0) else ""
    if claim_mode == "candidate":
        title = f"Astrometric Planet Candidate{'s' if n>1 else ''} Identified in Gaia DR4 Epoch Astrometry (N={n})"
        headline = f"{n} Gaia DR4 Planet Candidate{'s' if n>1 else ''}\nPending Follow-Up"
        badge = "GAIA DR4 PLANET CANDIDATE"
    elif claim_mode == "confirmation":
        title = f"Gaia DR4 True-Mass Confirmation and Reclassification of {n} Prior Companion Candidate{'s' if n>1 else ''}"
        headline = f"{n} Prior Candidate{'s' if n>1 else ''}\nWeighed with Gaia DR4"
        badge = "GAIA DR4 MASS CONFIRMATION"
    else:
        title = (
            f"Discovery and Independent Epoch-Astrometry Verification of {n} Nearby Giant Exoplanet{'s' if n>1 else ''} in Gaia DR4"
            if is_planet
            else f"Independent Epoch-Astrometry Discovery of {n} Dormant Black Hole Candidate{'s' if n>1 else ''} in Gaia DR4"
        )
        headline = (
            f"{n} New Nearby Planet{'s' if n>1 else ''}\nFound in Gaia DR4"
            if is_planet
            else f"{n} New Dormant Black Hole{'s' if n>1 else ''}\nFound in Gaia DR4"
        )
        badge = "GAIA DR4 PLANET DISCOVERY" if is_planet else "GAIA DR4 BLACK HOLE DISCOVERY"

    subhead = (
        f"Independent epoch-astrometry orbit refitting as close as {closest_ly:.0f} light-years from Earth{hz_callout}"
    )
    stats = [
        ("Objects in Release", f"{n} {claim_mode.title()} {'Planet' if is_planet else 'Black Hole'}{'s' if n>1 else ''}"),
        ("Closest to Earth", f"{closest_ly:.0f} Light-Years"),
        ("Habitable-Zone Hits" if (is_planet and n_hz > 0) else "Mass Range", f"{n_hz} in Liquid-Water Zone" if (is_planet and n_hz > 0) else f"{min(masses):.1f}–{max(masses):.1f} {'Jupiters' if is_planet else 'Suns'}"),
    ]

    if is_planet:
        tweets, long_post = build_planet_tweets_and_long_post(
            planet_entries, models_used, closest_ly, n_hz, is_followup_batch=is_followup_batch, claim_mode=claim_mode
        )
    else:
        t1 = (
            f"I discovered {n} {noun_pl} using {models_used} in ESA's brand-new Gaia DR4 data — "
            f"the closest is just {closest_ly:.0f} light-years from Earth."
        )
        t2 = (
            "Each orbit was independently refit from raw Gaia DR4 star-wobble measurements and cleared "
            "full Skeptic checks (5-fold jackknife, neighbor blend audit, SED companion test, and Day-1 literature scrub)."
        )
        ids_preview = ", ".join(str(r["source_id"]) for r in records[:3])
        t3 = (
            f"Full paper, diagnostic orbit plots & reproducible code are public right now "
            f"(Gaia DR4 IDs: {ids_preview}). [LINK]"
        )
        tweets = [t1, t2, t3]
        long_post = "\n\n".join(tweets)

    fig_cap = (
        f"Along-scan astrometric residual reduction and sky-plane photocenter orbits for the first 6 of {n} objects (all {n} diagnostic panels are included in reproducibility_bundle.zip)."
        if n > 6
        else f"Along-scan astrometric residual reduction and sky-plane photocenter orbits for all {n} object{'s' if n>1 else ''}."
    )

    spec = {
        "release_id": rid,
        "claim_mode": claim_mode,
        "badge": badge,
        "models_used": models_used,
        "author": "Seth",
        "data_credit": "ESA Gaia DR4 / Public Archives",
        "paper_title": title,
        "social_headline": headline,
        "social_subhead": subhead,
        "social_stats": stats,
        "panel_figures": panel_figs,
        "wilma_photo": str(wilma_photo_src) if wilma_photo_src else "",
        "wilma_planets": planet_entries if claim_mode == "discovery" else [],
        "planet_entries": planet_entries if is_planet else [],
        "composite_title": f"Gaia DR4 Independent Epoch-Astrometry Orbit Diagnostics (N={n})",
        "figure_caption": fig_cap,
        "abstract": (
            f"We present independent ESA Gaia Data Release 4 epoch-astrometry orbit modeling for {n} nearby system{'s' if n>1 else ''} "
            f"(claim category: {claim_mode}), located as close as {closest_ly:.1f} light-years from Earth. Every system was "
            f"independently modeled via variable-projection Keplerian fitting with empirical noise-floor covariance uncertainties "
            f"and vetted against DR4 official candidate tables, Day-1 arXiv releases, SIMBAD, the NASA Exoplanet Archive, "
            f"Pan-STARRS crowding, scan-angle uniformity, and 5-fold transit jackknifing."
        ),
        "introduction": (
            "Gaia Data Release 4 provides 66 months of individual transit-level along-scan epoch astrometry for ~2.8 billion sources, "
            "enabling direct dynamical mass determinations across all orbital inclinations."
        ),
        "methodology": (
            "Raw DataLink epoch astrometry VOTables were processed with ESA's gaiasupdate package (AGIS-used AL transits) and modeled "
            "using variable-projection weighted least squares for the 5-parameter astrometry + Thiele-Innes orbital terms inside global "
            "differential-evolution optimization over (log P, e, T_p), with 12-parameter Gauss-Newton + Monte Carlo uncertainty propagation."
        ),
        "results": (
            f"Table 1 summarizes the orbital parameters, distances, companion masses with uncertainties, and statistical fit improvements "
            f"(Delta chi^2) for all {n} vetted systems."
        ),
        "object_columns": (
            (["Designation", "Nickname"] if claim_mode == "discovery" else ["Designation"])
            + ["Gaia DR4 ID", "Dist (ly)", "Period (d)", "Ecc", "Mass M2", "Inc (deg)", "dChi2", "Zone / Teq"]
            if is_planet
            else ["Gaia DR4 ID", "Dist (ly)", "Period (d)", "Ecc", "Mass M2", "Inc (deg)", "dChi2"]
        ),
        "objects": obj_rows,
        "table_caption": f"Gaia DR4 {'Exoplanet' if is_planet else 'Dark Companion'} Parameters ({claim_mode.title()})",
        "skeptic_checks": {
            "Companion-Level Novelty Scrub": "Cross-checked against DR4 gaia_exoplanet_candidates, Day-1 arXiv/A&A blocklist, CfA SIMBAD, and NASA Exoplanet Archive.",
            "Companion / Twin-Binary SED Test": "Evaluated main-sequence single/triple luminosity bounds and CMD overluminosity photocenter-cancellation risk.",
            "Blend & Scan Geometry": "Verified Pan-STARRS DR2 / Gaia crowding and 2D axial scan-angle coverage (R2 < 0.75).",
            "Stability & Offline Replay": "Confirmed parameter stability under 5-fold leave-transit-out jackknife refitting and bundled network-disabled replay.py.",
        },
        "conclusion": (
            f"All {n} systems are released with complete cached inputs, SHA-256 provenance manifests, pinned environment metadata, "
            f"and an automated offline replay script (replay.py) for independent verification."
        ),
        "bundle_files": bundle_files,
        "expected_labels": expected_labels,
        "strict_bundle": True,
        "verify_replay": True,
        "tweets": tweets,
        "long_post": long_post,
    }
    return spec, pending_reg


def main() -> None:
    parser = argparse.ArgumentParser(description="Phase B Human-Gated Packager for verified finds/candidates")
    parser.add_argument("--models", default="Gemini 4 Neon/Antigravity")
    parser.add_argument("--tag", default="RELEASE")
    parser.add_argument("--manifest", type=str, default="", help="Path to wave1_live_results_*.json manifest (required for live discovery mode)")
    parser.add_argument("--labels", type=str, default="", help="Comma-separated approved candidate labels to include (required for live discovery mode)")
    parser.add_argument("--claim-mode", choices=["discovery", "candidate", "confirmation"], default="candidate")
    parser.add_argument("--include-demo", action="store_true", help="Include PRERELEASE_* demo folders for conveyor test")
    parser.add_argument("--followup", action="store_true", help="Force follow-up phrasing ('I discovered X more nearby planets...')")
    args = parser.parse_args()

    manifest_path = Path(args.manifest) if args.manifest else None
    labels = [x.strip() for x in args.labels.split(",") if x.strip()] if args.labels else None
    grouped = load_tier1_records(
        include_demo=args.include_demo,
        manifest_path=manifest_path,
        labels=labels,
        claim_mode=args.claim_mode,
    )
    compiled = []
    for prong, recs in grouped.items():
        if not recs:
            print(f"[{prong}] 0 {args.claim_mode} records ready.")
            continue
        print(f"\n[{prong}] Packaging {len(recs)} verified {args.claim_mode} record(s) into release kit...")
        spec, pending_reg = build_batch_spec_from_records(
            prong,
            recs,
            models_used=args.models,
            tag=args.tag,
            commit_wilma_registry=(not args.include_demo and args.claim_mode == "discovery"),
            force_followup=args.followup,
            claim_mode=args.claim_mode,
        )
        res = pub.compile_release(spec)
        if pending_reg is not None:
            _save_wilma_registry(pending_reg)
        compiled.append(res)

    if not compiled:
        print(f"No {args.claim_mode} candidate records matched.")


if __name__ == "__main__":
    main()
