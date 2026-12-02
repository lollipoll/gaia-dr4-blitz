"""Wave 1 Launch-Day Discovery Triage, Schema Auto-Discovery, Diff Map & Validated DataLink Batch Fetcher (Gaia DR4).

Run on Dec 2, 2026 once DR4 goes live on ESA ESAC, Gaia@AIP, or ARI Heidelberg:
  1. Probes active mirrors via IVOA PyVO TAP (works with both VOTable & CSV mirrors, including Gaia@AIP)
     and runs a 1-row canary check per live mirror.
  2. Compares live DR4 tables/columns against expected schema (`DEFAULT_SCHEMA_MAP`), auto-discovers
     `dr3_neighbourhood` and `gaia_exoplanet_candidates`, writes a compact agent-ready diff note
     (`logs/schema_diff.md`), and updates `data/wave1/dr4_schema_map.json`.
  3. Provides validated, atomic, batched ESA DataLink epoch-astrometry downloads hitting
     `/data-server/data` (up to 25-45 source_ids per single anonymous HTTP request, with
     `/data-server/datalink/links` access_url fallback and strict VOTable content validation).

Usage:
  python scripts/wave1_launch_sweep.py --mode probe
  python scripts/wave1_launch_sweep.py --mode run
"""

from __future__ import annotations

import argparse
import difflib
import io
import json
import os
import sys
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy.table import Table

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am
import astrometric_orbit_engine as eng
import gaia_id_utils as gid

CACHE_DIR = am.ROOT / "data" / "caches"
WAVE1_DIR = am.ROOT / "data" / "wave1"
LOGS_DIR = am.ROOT / "logs"
SCHEMA_MAP_PATH = WAVE1_DIR / "dr4_schema_map.json"
SCHEMA_DIFF_PATH = LOGS_DIR / "schema_diff.md"
EPOCH_CACHE_CONTRACT_VERSION = 2

DEFAULT_SCHEMA_MAP: dict[str, Any] = {
    "tables": {
        "gaia_source": "gaiadr4.gaia_source",
        "nss_two_body_orbit": "gaiadr4.nss_two_body_orbit",
        "nss_acceleration": "gaiadr4.nss_acceleration_astro",
        "dr3_neighbourhood": "gaiadr4.dr3_neighbourhood",
        "gaia_exoplanet_candidates": "gaiadr4.gaia_exoplanet_candidates",
    },
    "columns": {
        "gaia_source": {
            "source_id": "source_id",
            "ra": "ra",
            "dec": "dec",
            "parallax": "parallax",
            "parallax_error": "parallax_error",
            "parallax_over_error": "parallax_over_error",
            "pmra": "pmra",
            "pmra_error": "pmra_error",
            "pmdec": "pmdec",
            "pmdec_error": "pmdec_error",
            "phot_g_mean_mag": "phot_g_mean_mag",
            "bp_rp": "bp_rp",
            "ruwe": "ruwe",
            "ipd_frac_multi_peak": "ipd_frac_multi_peak",
            "non_single_star": "non_single_star",
            "radial_velocity": "radial_velocity",
            "radial_velocity_error": "radial_velocity_error",
            "rv_nb_transits": "rv_nb_transits",
        },
        "nss_two_body_orbit": {
            "source_id": "source_id",
            "period": "period",
            "eccentricity": "eccentricity",
            "a_thiele_innes": "a_thiele_innes",
            "b_thiele_innes": "b_thiele_innes",
            "f_thiele_innes": "f_thiele_innes",
            "g_thiele_innes": "g_thiele_innes",
            "significance": "significance",
        },
    },
    "datalink": {
        "data_url": "https://gea.esac.esa.int/data-server/data",
        "links_url": "https://gea.esac.esa.int/data-server/datalink/links",
        "release": "Gaia DR4",
        "id_prefix": "Gaia DR4 ",
        "retrieval_type": "EPOCH_ASTROMETRY",
        "data_structure": "DATAMODEL_GAIA",
        "format": "votable",
        "batch_size": 25,
    },
}


def load_schema_map() -> dict[str, Any]:
    """Load default DR4 schema map overlaid with any user/auto edits in data/wave1/dr4_schema_map.json."""
    merged = json.loads(json.dumps(DEFAULT_SCHEMA_MAP))
    if SCHEMA_MAP_PATH.exists():
        try:
            override = json.loads(SCHEMA_MAP_PATH.read_text(encoding="utf-8"))
            for section in ("tables", "datalink"):
                if isinstance(override.get(section), dict):
                    merged[section].update(override[section])
            # Guard against legacy broken base_url pointing to /datalink/links
            dl = merged["datalink"]
            if "data_url" not in dl or "/datalink/links" in str(dl.get("data_url", "")):
                dl["data_url"] = DEFAULT_SCHEMA_MAP["datalink"]["data_url"]
            if isinstance(override.get("columns"), dict):
                for tbl_key, col_map in override["columns"].items():
                    if isinstance(col_map, dict):
                        merged["columns"].setdefault(tbl_key, {}).update(col_map)
        except Exception:
            pass
    return merged


def save_schema_map(schema_map: dict[str, Any]) -> Path:
    SCHEMA_MAP_PATH.parent.mkdir(parents=True, exist_ok=True)
    SCHEMA_MAP_PATH.write_text(json.dumps(schema_map, indent=2) + "\n", encoding="utf-8")
    return SCHEMA_MAP_PATH


def _find_best_table(tables: list[str], patterns: list[str]) -> str | None:
    """Match TAP table names strictly: exact full name -> exact table basename -> unambiguous suffix."""
    low_map = {t.lower(): t for t in tables}
    base_map: dict[str, str] = {}
    for t in tables:
        base = t.split(".")[-1].lower()
        base_map.setdefault(base, t)
    # 1. Exact full match
    for pat in patterns:
        if pat.lower() in low_map:
            return low_map[pat.lower()]
    # 2. Exact table basename match (after schema dot)
    for pat in patterns:
        pbase = pat.split(".")[-1].lower()
        if pbase in base_map:
            return base_map[pbase]
    # 3. Basename startswith / unambiguous match excluding obvious aux/supplement/test tables
    bad_tokens = ("supplement", "aux", "test", "bak", "old", "crossmatch", "xmatch")
    for pat in patterns:
        pbase = pat.split(".")[-1].lower()
        if len(pbase) < 6:
            continue
        cands = [
            t for t in tables
            if pbase in t.split(".")[-1].lower() and not any(bt in t.lower() for bt in bad_tokens)
        ]
        if len(cands) == 1:
            return cands[0]
    return None


def _decode_table_bytes(body: bytes) -> pd.DataFrame:
    """Parse either VOTable XML or CSV bytes cleanly into a DataFrame."""
    head = body[:512].lstrip().lower()
    if head.startswith(b"<!doctype html") or head.startswith(b"<html"):
        raise RuntimeError(f"HTML maintenance/error page received ({len(body)} bytes)")
    if head.startswith(b"<?xml") or b"<votable" in head:
        return Table.read(io.BytesIO(body), format="votable").to_pandas()
    return pd.read_csv(io.BytesIO(body))


def _query_tap_df(mirror: dict[str, str], adql: str, timeout: int = 25) -> tuple[pd.DataFrame, float]:
    """Run sync TAP query via PyVO (handles VOTable mirrors like Gaia@AIP cleanly) with HTTP fallback."""
    try:
        return am.tap_sync_to_dataframe(mirror["tap_base"], adql, timeout=timeout)
    except Exception:
        body, elapsed = am.tap_sync_query(mirror["tap_sync"], adql, fmt="votable", timeout=timeout, retries=0)
        return _decode_table_bytes(body), elapsed


def discover_dr4_mirror(schema_name: str = "gaiadr4") -> dict:
    """Find all mirrors currently serving `schema_name`, list tables, and run a 1-row canary."""
    found = {}
    for m in am.GAIA_MIRRORS:
        name = m["name"]
        try:
            adql = f"SELECT table_name FROM tap_schema.tables WHERE schema_name = '{schema_name}' ORDER BY table_name"
            df, elapsed = _query_tap_df(m, adql, timeout=25)
            tables = [str(x).strip() for x in df["table_name"].dropna().tolist()] if "table_name" in df.columns else []
            if len(tables) > 0:
                canary_ok = False
                canary_err = None
                src_tbl = _find_best_table(tables, [f"{schema_name}.gaia_source", "gaia_source"])
                if src_tbl:
                    try:
                        cdf, _ = _query_tap_df(m, f"SELECT TOP 1 source_id FROM {src_tbl}", timeout=20)
                        canary_ok = len(cdf) >= 1 and "source_id" in cdf.columns
                    except Exception as cexc:
                        canary_err = str(cexc)[:180]
                found[name] = {
                    "tap_base": m["tap_base"],
                    "tap_sync": m["tap_sync"],
                    "elapsed_s": round(elapsed, 2),
                    "n_tables": int(len(tables)),
                    "canary_ok": canary_ok,
                    "canary_error": canary_err,
                    "tables": tables,
                }
            else:
                found[name] = {"status": "not_ready", "n_tables": 0, "canary_ok": False}
        except Exception as exc:
            found[name] = {"status": "not_ready", "canary_ok": False, "error": str(exc)[:200]}
    return found


def inspect_table_columns(mirror_or_url: dict[str, str] | str, table_name: str) -> list[str]:
    adql = f"SELECT column_name FROM tap_schema.columns WHERE table_name = '{table_name}'"
    if isinstance(mirror_or_url, dict):
        df, _ = _query_tap_df(mirror_or_url, adql, timeout=25)
    else:
        body, _ = am.tap_sync_query(mirror_or_url, adql, fmt="votable", timeout=25, retries=1)
        df = _decode_table_bytes(body)
    return [str(x).strip() for x in df["column_name"].dropna().tolist()]


# ---------------------------------------------------------------------------
# Validated, Atomic, Batched ESA DataLink Epoch-Astrometry Fetcher
# ---------------------------------------------------------------------------

def _is_datalink_links_table(cols_lower: set[str]) -> bool:
    """Detect IVOA DataLink links-manifest VOTables (which contain URLs, not epoch measurements)."""
    return ("access_url" in cols_lower or "service_def" in cols_lower) and "centroid_pos_al" not in cols_lower


def _extract_votable_payloads_from_bytes(body: bytes) -> list[tuple[str, bytes]]:
    """Return list of (name, xml_bytes) from either a raw VOTable or a ZIP bundle."""
    if not body or len(body) < 32:
        raise ValueError(f"Empty or truncated response ({len(body)} bytes)")
    head = body[:256].lstrip().lower()
    if head.startswith(b"<!doctype html") or head.startswith(b"<html"):
        raise ValueError(f"HTML error/maintenance page returned instead of VOTable ({len(body)} bytes)")
    if body[:4] == b"PK\x03\x04":
        out: list[tuple[str, bytes]] = []
        with zipfile.ZipFile(io.BytesIO(body), "r") as zf:
            for member in zf.namelist():
                if member.lower().endswith((".xml", ".vot", ".votable")):
                    out.append((member, zf.read(member)))
        if not out:
            raise ValueError("ZIP archive returned by DataLink contained zero VOTable XML files")
        return out
    if head.startswith(b"<?xml") or b"<votable" in head:
        return [("payload.xml", body)]
    raise ValueError(f"Unrecognized DataLink payload header: {body[:80]!r}")


def _table_to_normalized_df(tbl: Table) -> pd.DataFrame:
    """Convert an Astropy VOTable Table (including fixed-size 2D vector columns) to a lowercase-column DataFrame."""
    try:
        df = tbl.to_pandas()
    except ValueError:
        # Fallback for Astropy fixed-size multidimensional vector columns where Table.to_pandas() raises ValueError
        data: dict[str, Any] = {}
        for colname in tbl.colnames:
            col = tbl[colname]
            arr = np.asarray(col)
            if arr.ndim > 1:
                vals = []
                for row_v in col:
                    if np.ma.isMaskedArray(row_v):
                        vals.append(np.ma.filled(row_v, np.nan))
                    else:
                        vals.append(np.asarray(row_v))
                data[str(colname)] = vals
            elif np.ma.isMaskedArray(col):
                if col.dtype.kind in ("i", "u"):
                    data[str(colname)] = pd.Series(
                        [pd.NA if np.ma.is_masked(x) else int(x) for x in col], dtype="Int64"
                    )
                elif col.dtype.kind in ("S", "U", "O"):
                    data[str(colname)] = [
                        None if np.ma.is_masked(x) else (x.decode("utf-8", errors="replace") if isinstance(x, bytes) else x)
                        for x in col
                    ]
                else:
                    data[str(colname)] = np.ma.filled(col.astype(float), np.nan)
            else:
                if arr.dtype.kind == "S":
                    data[str(colname)] = [x.decode("utf-8", errors="replace") if isinstance(x, bytes) else str(x) for x in arr]
                else:
                    data[str(colname)] = arr
        df = pd.DataFrame(data)
    df.columns = [str(c).lower() for c in df.columns]
    return df


def validate_epoch_astrometry_table(
    tbl: Table,
    expected_source_id: int | None = None,
    min_obs: int = 5,
    min_transits: int = 5,
) -> dict[str, Any]:
    """Validate that an Astropy Table passes the EXACT epoch-astrometry contract used by the worker."""
    cols = list(tbl.colnames)
    cols_lower = {c.lower() for c in cols}
    if _is_datalink_links_table(cols_lower):
        raise ValueError(f"Received DataLink links manifest instead of epoch astrometry (columns={cols[:8]})")

    required_any = [
        {"source_id"},
        {"centroid_pos_al", "w_al"},
        {"centroid_pos_error_al", "err_al"},
        {"obs_time_tcb"},
        {"transit_id"},
    ]
    for group in required_any:
        if not (cols_lower & group):
            raise ValueError(f"Epoch astrometry table missing required column group {sorted(group)} (got {cols[:12]})")

    if len(tbl) == 0:
        raise ValueError("Epoch astrometry VOTable contains 0 rows")

    df = _table_to_normalized_df(tbl)
    sid_series = gid.extract_gaia_id_series(df["source_id"])
    sids = gid.exact_int_ids(df["source_id"])
    if not sids:
        raise ValueError("Epoch astrometry VOTable has no valid Gaia source_ids")
    if expected_source_id is not None and int(expected_source_id) not in sids:
        raise ValueError(f"Expected source_id {expected_source_id} not found in VOTable (found {sids[:5]})")

    if expected_source_id is not None:
        mask = (sid_series == int(expected_source_id)).fillna(False)
        sub = df.loc[mask].copy()
        # Validate through the exact same gaiasupdate loader the fitting worker executes!
        ed = eng.load_source_from_gaiasupdate(sub, int(expected_source_id))
        n_obs = int(len(ed.w_al))
        n_transits = int(len(np.unique(ed.transit_id)))
        if n_obs < min_obs:
            raise ValueError(f"Too few finite AGIS-used epoch observations ({n_obs} < {min_obs})")
        if n_transits < min_transits:
            raise ValueError(f"Too few distinct AGIS-used transits ({n_transits} < {min_transits})")
        return {
            "validated": True,
            "contract_version": EPOCH_CACHE_CONTRACT_VERSION,
            "source_ids": sids,
            "n_rows": int(len(sub)),
            "n_obs": n_obs,
            "n_transits": n_transits,
            "columns": cols,
        }

    # Batch-level validation (expected_source_id is None): check presence of non-empty AL values
    al_col = "centroid_pos_al" if "centroid_pos_al" in df.columns else "w_al"
    first_val = df[al_col].iloc[0]
    if isinstance(first_val, (np.ndarray, list, tuple)):
        n_obs = int(sum(len(v) for v in df[al_col] if v is not None))
    else:
        n_obs = int(len(df))
    if n_obs < min_obs:
        raise ValueError(f"Too few epoch astrometry observations ({n_obs} < {min_obs})")
    return {
        "validated": True,
        "contract_version": EPOCH_CACHE_CONTRACT_VERSION,
        "source_ids": sids,
        "n_rows": int(len(df)),
        "n_obs": n_obs,
        "columns": cols,
    }


def _meta_path_for(xml_path: Path) -> Path:
    return xml_path.with_suffix(xml_path.suffix + ".meta.json")


def is_validated_epoch_cache(xml_path: Path, expected_source_id: int) -> bool:
    """Return True ONLY if xml_path exists, matches current validation contract version, checksum, and ID."""
    meta_path = _meta_path_for(xml_path)
    if not xml_path.exists() or xml_path.stat().st_size < 200 or not meta_path.exists():
        return False
    try:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if not meta.get("validated"):
            return False
        if int(meta.get("contract_version", 0)) < EPOCH_CACHE_CONTRACT_VERSION:
            return False
        if int(meta.get("source_id", -1)) != int(expected_source_id):
            return False
        if int(meta.get("n_obs", 0)) < 5:
            return False
        actual_sha = am.sha256_bytes(xml_path.read_bytes())
        return actual_sha == meta.get("sha256")
    except Exception:
        return False


def _atomic_write_validated_source_xml(
    xml_bytes: bytes,
    out_xml: Path,
    source_id: int,
    validation: dict[str, Any],
    endpoint: str,
    elapsed_s: float,
) -> Path:
    """Write XML + validation metadata sidecar atomically so truncated files can never poison cache."""
    out_xml.parent.mkdir(parents=True, exist_ok=True)
    digest = am.sha256_bytes(xml_bytes)
    tmp_xml = out_xml.with_name(f".{out_xml.name}.tmp.{os.getpid()}")
    tmp_xml.write_bytes(xml_bytes)
    os.replace(tmp_xml, out_xml)

    meta = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "source_id": int(source_id),
        "validated": True,
        "contract_version": EPOCH_CACHE_CONTRACT_VERSION,
        "sha256": digest,
        "byte_size": len(xml_bytes),
        "n_rows": validation["n_rows"],
        "n_obs": validation["n_obs"],
        "n_transits": validation.get("n_transits"),
        "endpoint": endpoint,
        "elapsed_s": round(elapsed_s, 3),
    }
    meta_path = _meta_path_for(out_xml)
    tmp_meta = meta_path.with_name(f".{meta_path.name}.tmp.{os.getpid()}")
    tmp_meta.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp_meta, meta_path)

    am.log_provenance(
        endpoint,
        f"DR4 DataLink EPOCH_ASTROMETRY {source_id} (validated n_obs={validation['n_obs']})",
        out_xml,
        len(xml_bytes),
        digest,
        extra={"elapsed_s": round(elapsed_s, 2), "n_obs": validation["n_obs"]},
    )
    return out_xml


def _serialize_single_source_votable(raw_xml_bytes: bytes, source_id: int) -> bytes:
    """Slice a multi-source ESA VOTable to one source_id preserving BINARY2 variable-length arrays for gaiasupdate."""
    from astropy.io.votable import parse as vot_parse

    vf = vot_parse(io.BytesIO(raw_xml_bytes))
    t = vf.get_first_table()
    col_names = list(t.array.dtype.names or [])
    sid_col = next((c for c in col_names if c.lower() == "source_id"), None)
    if sid_col is None:
        raise ValueError("Batch VOTable missing source_id column")
    parsed_ids = [gid.parse_gaia_source_id(x.decode("utf-8", errors="replace") if isinstance(x, bytes) else x) for x in t.array[sid_col]]
    mask = np.asarray([pid == int(source_id) for pid in parsed_ids], dtype=bool)
    if not np.any(mask):
        raise ValueError(f"source_id {source_id} absent from batch VOTable")
    t.array = t.array[mask]
    buf = io.BytesIO()
    vf.to_xml(buf, tabledata_format="binary2")
    return buf.getvalue()


def _fetch_via_datalink_links_fallback(source_id: int, dl: dict[str, Any]) -> tuple[bytes, float, str]:
    """Fallback: query /data-server/datalink/links, parse access_url for EPOCH_ASTROMETRY, and download it."""
    links_url = dl.get("links_url", DEFAULT_SCHEMA_MAP["datalink"]["links_url"])
    id_param = f"{dl.get('id_prefix', 'Gaia DR4 ')}{int(source_id)}"
    body, _ = am.http_fetch(links_url, data={"ID": id_param}, timeout=45, retries=1)
    tbl = Table.read(io.BytesIO(body), format="votable")
    df = tbl.to_pandas()
    cols_low = {c.lower(): c for c in df.columns}
    url_col = cols_low.get("access_url")
    if not url_col:
        raise RuntimeError(f"DataLink links table for {source_id} has no access_url column")
    rtype = str(dl.get("retrieval_type", "EPOCH_ASTROMETRY")).lower()
    # Filter rows whose access_url or semantics/description mentions epoch_astrometry
    chosen_url = None
    for _, row in df.iterrows():
        u = str(row.get(url_col, "") or "")
        desc = " ".join(str(row.get(c, "") or "") for c in df.columns).lower()
        if u.startswith("http") and (rtype in u.lower() or "epoch_astrometry" in desc or "epoch astrometry" in desc):
            chosen_url = u
            break
    if not chosen_url:
        raise RuntimeError(f"No EPOCH_ASTROMETRY product advertised in DataLink links for {source_id}")
    data_body, elapsed = am.http_fetch(chosen_url, timeout=90, retries=2)
    return data_body, elapsed, chosen_url


def fetch_dr4_datalink_epoch_astrometry(
    source_id: int,
    out_xml: Path,
    datamodel: str | None = None,
    retrieval_type: str | None = None,
    release: str | None = None,
    auth_sess: Any = None,
) -> Path:
    """Download, validate, and atomically cache ESA DataLink epoch astrometry for one source_id."""
    sid = gid.parse_gaia_source_id(source_id)
    if sid is None:
        raise ValueError(f"Invalid source_id: {source_id!r}")
    if is_validated_epoch_cache(out_xml, sid):
        return out_xml

    dl = load_schema_map()["datalink"]
    data_url = dl.get("data_url", DEFAULT_SCHEMA_MAP["datalink"]["data_url"])
    params = {
        "RELEASE": release or dl.get("release", "Gaia DR4"),
        "ID": str(sid),
        "RETRIEVAL_TYPE": retrieval_type or dl.get("retrieval_type", "EPOCH_ASTROMETRY"),
        "DATA_STRUCTURE": datamodel or dl.get("data_structure", "DATAMODEL_GAIA"),
        "FORMAT": dl.get("format", "votable"),
        "USE_ZIP_ALWAYS": "false",
        "VALID_DATA": "false",
    }

    def _validate_and_write(payloads: list[tuple[str, bytes]], used_ep: str, el: float) -> Path:
        last_err: Exception | None = None
        for _, xml_bytes in payloads:
            try:
                tbl = Table.read(io.BytesIO(xml_bytes), format="votable")
                val = validate_epoch_astrometry_table(tbl, expected_source_id=sid)
                return _atomic_write_validated_source_xml(xml_bytes, out_xml, sid, val, used_ep, el)
            except Exception as exc:
                last_err = exc
        raise RuntimeError(f"No valid epoch astrometry VOTable found for {sid}: {last_err}")

    try:
        body, elapsed = _esa_post_fetch(data_url, params, timeout=75, auth_sess=auth_sess)
        payloads = _extract_votable_payloads_from_bytes(body)
        return _validate_and_write(payloads, data_url, elapsed)
    except Exception as primary_exc:
        # Fallback to /datalink/links -> advertised access_url (also catches links manifests returned by primary!)
        try:
            body, elapsed, used_endpoint = _fetch_via_datalink_links_fallback(sid, dl)
            payloads = _extract_votable_payloads_from_bytes(body)
            return _validate_and_write(payloads, used_endpoint, elapsed)
        except Exception as fb_exc:
            raise RuntimeError(f"DataLink fetch failed for {sid}: primary=({primary_exc}) | fallback=({fb_exc})")


def _get_esa_auth_session():
    """Return an authenticated requests.Session if GAIA_CREDENTIALS_FILE or GAIA_USER+GAIA_PASS is set, else None.

    An ESA Cosmos account (https://www.cosmos.esa.int/web/gaia-users/register) unlocks up to
    5,000 source IDs per DataLink batch (vs. 50 anonymous). Credentials are strictly user-supplied
    and NEVER stored inside the repository.
    """
    user = os.environ.get("GAIA_USER", "").strip()
    pwd = os.environ.get("GAIA_PASS", "").strip()
    cred_path = os.environ.get("GAIA_CREDENTIALS_FILE", str(Path.home() / ".gaia_credentials"))
    if (not user or not pwd) and cred_path and Path(cred_path).exists():
        lines = [ln.strip() for ln in Path(cred_path).read_text(encoding="utf-8").splitlines() if ln.strip()]
        if len(lines) >= 2:
            user, pwd = lines[0], lines[1]
    if not user or not pwd:
        return None
    try:
        import requests

        sess = requests.Session()
        sess.headers.update({"User-Agent": "gaia-dr4-blitz/0.2 (astrophysics-research)"})
        resp = sess.post(
            "https://gea.esac.esa.int/tap-server/login",
            data={"username": user, "password": pwd},
            timeout=30,
        )
        if resp.status_code == 200 and len(sess.cookies) > 0:
            return sess
    except Exception:
        pass
    return None


def _esa_post_fetch(url: str, params: dict[str, str], timeout: int = 120, auth_sess: Any = None) -> tuple[bytes, float]:
    """POST to ESA DataLink using authenticated session if available, else polite anonymous http_fetch."""
    if auth_sess is not None:
        t0 = time.monotonic()
        resp = auth_sess.post(url, data=params, timeout=timeout)
        if resp.status_code == 200:
            return resp.content, time.monotonic() - t0
        if resp.status_code in (429, 503):
            wait_s = am._parse_retry_after(resp.headers, 5.0)
            time.sleep(wait_s)
            resp = auth_sess.post(url, data=params, timeout=timeout)
            if resp.status_code == 200:
                return resp.content, time.monotonic() - t0
        raise RuntimeError(f"Authenticated ESA HTTP {resp.status_code}: {resp.text[:300]}")
    return am.http_fetch(url, data=params, timeout=timeout, retries=2)


def fetch_dr4_epoch_astrometry_batch(
    source_ids: list[int],
    out_dir: Path,
    batch_size: int | None = None,
    pause_s: float = 1.2,
    datamodel: str | None = None,
    quiet: bool = False,
) -> dict[str, Any]:
    """Batch-fetch validated DR4 epoch astrometry via ESA `/data-server/data`.

    Uses <=45 IDs per anonymous HTTP request (or up to 250 IDs/request when authenticated via
    `~/.gaia_credentials` or `GAIA_USER`/`GAIA_PASS`), cutting HTTP requests by 25x-250x while
    staying well under ESA's rate limits.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    dl = load_schema_map()["datalink"]
    auth_sess = _get_esa_auth_session()
    max_batch = 250 if auth_sess is not None else 45
    default_bs = 100 if auth_sess is not None else int(dl.get("batch_size", 25))
    bs = min(max_batch, max(1, int(batch_size or default_bs)))
    data_url = dl.get("data_url", DEFAULT_SCHEMA_MAP["datalink"]["data_url"])

    unique_ids = list(dict.fromkeys(int(x) for x in source_ids))
    outcomes: dict[int, dict[str, Any]] = {}
    to_fetch: list[int] = []

    for sid in unique_ids:
        xml_out = out_dir / f"dr4_epoch_{sid}.xml"
        if is_validated_epoch_cache(xml_out, sid):
            outcomes[sid] = {"status": "CACHED_VALID", "xml_path": str(xml_out)}
        else:
            to_fetch.append(sid)

    for i in range(0, len(to_fetch), bs):
        chunk = to_fetch[i : i + bs]
        params = {
            "RELEASE": dl.get("release", "Gaia DR4"),
            "ID": ",".join(str(x) for x in chunk),
            "RETRIEVAL_TYPE": dl.get("retrieval_type", "EPOCH_ASTROMETRY"),
            "DATA_STRUCTURE": datamodel or dl.get("data_structure", "DATAMODEL_GAIA"),
            "FORMAT": dl.get("format", "votable"),
            "USE_ZIP_ALWAYS": "true",
            "VALID_DATA": "false",
        }
        try:
            body, elapsed = _esa_post_fetch(data_url, params, timeout=120, auth_sess=auth_sess)
            payloads = _extract_votable_payloads_from_bytes(body)
            found_in_batch: set[int] = set()
            member_errors: list[str] = []
            for member_name, xml_bytes in payloads:
                try:
                    tbl = Table.read(io.BytesIO(xml_bytes), format="votable")
                    val_batch = validate_epoch_astrometry_table(tbl, expected_source_id=None)
                except Exception as exc_mem:
                    member_errors.append(f"{member_name}: {str(exc_mem)[:140]}")
                    continue
                batch_sids = set(val_batch["source_ids"])
                for sid in chunk:
                    if sid not in batch_sids or sid in found_in_batch:
                        continue
                    try:
                        single_bytes = xml_bytes if len(batch_sids) == 1 else _serialize_single_source_votable(xml_bytes, sid)
                        single_tbl = Table.read(io.BytesIO(single_bytes), format="votable")
                        val_one = validate_epoch_astrometry_table(single_tbl, expected_source_id=sid)
                        xml_out = out_dir / f"dr4_epoch_{sid}.xml"
                        _atomic_write_validated_source_xml(single_bytes, xml_out, sid, val_one, data_url, elapsed)
                        outcomes[sid] = {"status": "DOWNLOADED_VALID", "xml_path": str(xml_out), "n_obs": val_one["n_obs"]}
                        found_in_batch.add(sid)
                    except Exception as exc_one:
                        outcomes[sid] = {"status": "INVALID_PAYLOAD", "error": str(exc_one)[:220]}

            # Bounded single-source retry for missing/invalid IDs in a partial batch (max 5 retries per chunk)
            retry_sids = [sid for sid in chunk if sid not in found_in_batch]
            for sid in retry_sids[:5]:
                xml_out = out_dir / f"dr4_epoch_{sid}.xml"
                try:
                    fetch_dr4_datalink_epoch_astrometry(sid, xml_out, datamodel=datamodel, auth_sess=auth_sess)
                    outcomes[sid] = {"status": "DOWNLOADED_VALID", "xml_path": str(xml_out)}
                    found_in_batch.add(sid)
                except Exception as exc_r:
                    prev_st = outcomes.get(sid, {}).get("status")
                    outcomes[sid] = {
                        "status": prev_st or "MISSING_PRODUCT",
                        "error": f"Absent/invalid in batch; single retry failed: {str(exc_r)[:180]}",
                    }
                time.sleep(0.35)

            for sid in chunk:
                if sid not in outcomes:
                    err_note = f"Not present in ESA DataLink batch response ({'; '.join(member_errors[:2])})" if member_errors else "Not present in ESA DataLink batch response"
                    outcomes[sid] = {"status": "MISSING_PRODUCT", "error": err_note[:220]}
        except Exception as batch_exc:
            if not quiet:
                print(f"  [WARN DataLink batch {i}-{i+len(chunk)} failed: {batch_exc}; falling back per-source]")
            for sid in chunk:
                if sid in outcomes and outcomes[sid].get("status") in ("CACHED_VALID", "DOWNLOADED_VALID"):
                    continue
                xml_out = out_dir / f"dr4_epoch_{sid}.xml"
                try:
                    fetch_dr4_datalink_epoch_astrometry(sid, xml_out, datamodel=datamodel, auth_sess=auth_sess)
                    outcomes[sid] = {"status": "DOWNLOADED_VALID", "xml_path": str(xml_out)}
                except Exception as exc_s:
                    outcomes[sid] = {"status": "FETCH_FAILED", "error": str(exc_s)[:220]}
                time.sleep(0.5)

        if i + bs < len(to_fetch):
            time.sleep(pause_s)

    summary_counts: dict[str, int] = {}
    for rec in outcomes.values():
        st = rec["status"]
        summary_counts[st] = summary_counts.get(st, 0) + 1

    return {"requested": len(unique_ids), "counts": summary_counts, "outcomes": outcomes}


def build_schema_diff_and_update_map(status: dict[str, Any]) -> dict[str, Any]:
    """Compare live DR4 schema against expected map, auto-resolve obvious table names, write compact diff note."""
    smap = load_schema_map()
    live = status.get("live_dr4_mirrors", [])
    diff_report: dict[str, Any] = {
        "live_mirrors": live,
        "schema_ok": False,
        "table_matches": {},
        "missing_columns": {},
        "auto_updated_map": False,
    }
    lines = [
        "# Gaia DR4 Schema Diff Note",
        f"- **UTC:** {status['utc']}",
        f"- **Live Mirrors:** `{', '.join(live) if live else 'NONE (DR4 not live yet)'}`",
        f"- **Override Map:** `data/wave1/dr4_schema_map.json`",
        "",
    ]
    if not live:
        lines.append("DR4 is not live on any mirror yet. No schema checks performed.")
        LOGS_DIR.mkdir(parents=True, exist_ok=True)
        SCHEMA_DIFF_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
        if not SCHEMA_MAP_PATH.exists():
            save_schema_map(smap)
        return diff_report

    table_patterns = {
        "gaia_source": [smap["tables"]["gaia_source"], "gaiadr4.gaia_source", "gaia_source"],
        "nss_two_body_orbit": [smap["tables"]["nss_two_body_orbit"], "gaiadr4.nss_two_body_orbit", "nss_two_body_orbit", "two_body_orbit"],
        "nss_acceleration": [smap["tables"]["nss_acceleration"], "gaiadr4.nss_acceleration_astro", "nss_acceleration_astro", "nss_acceleration", "nss_nonlinear"],
        "dr3_neighbourhood": [smap["tables"].get("dr3_neighbourhood", "gaiadr4.dr3_neighbourhood"), "gaiadr4.dr3_neighbourhood", "dr3_neighbourhood"],
        "gaia_exoplanet_candidates": [smap["tables"].get("gaia_exoplanet_candidates", "gaiadr4.gaia_exoplanet_candidates"), "gaiadr4.gaia_exoplanet_candidates", "exoplanet_candidates"],
    }

    # Choose the live mirror with the most matched tables (breaking ties by partner-first order)
    def _mirror_table_score(m_name: str) -> tuple[int, int, int]:
        mtbls = status["mirrors"].get(m_name, {}).get("tables", [])
        req_hits = sum(1 for k in ("gaia_source", "nss_two_body_orbit") if _find_best_table(mtbls, table_patterns[k]))
        opt_hits = sum(1 for k in ("gaia_exoplanet_candidates", "dr3_neighbourhood", "nss_acceleration") if _find_best_table(mtbls, table_patterns[k]))
        pref = -(am.PARTNER_FIRST_TAP_ORDER.index(m_name) if m_name in am.PARTNER_FIRST_TAP_ORDER else 99)
        return (req_hits, opt_hits, pref)

    best = max(live, key=_mirror_table_score)
    best_mirror = status["mirrors"][best]
    tables: list[str] = best_mirror["tables"]
    key_cols: dict[str, list[str]] = status.get("key_table_columns", {})
    diff_report["schema_mirror"] = best

    lines.append("## Table Match Check")
    lines.append(f"- **Schema Reference Mirror:** `{best}`")
    all_required_tables_ok = True
    for logical, pats in table_patterns.items():
        matched = _find_best_table(tables, pats)
        diff_report["table_matches"][logical] = matched
        if matched:
            if matched != smap["tables"].get(logical):
                smap["tables"][logical] = matched
                diff_report["auto_updated_map"] = True
                lines.append(f"- `{logical}`: AUTO-MAPPED -> `{matched}`")
            else:
                lines.append(f"- `{logical}`: OK (`{matched}`)")
        else:
            suggestions = difflib.get_close_matches(smap["tables"].get(logical, logical), tables, n=4, cutoff=0.35)
            lines.append(f"- `{logical}`: **MISSING** (closest: `{suggestions}`)")
            if logical in ("gaia_source", "nss_two_body_orbit"):
                all_required_tables_ok = False

    lines.append("")
    lines.append("## Column Diff Check")
    known_col_aliases: dict[str, list[str]] = {
        "parallax_over_error": ["parallax_snr", "plx_over_err"],
        "phot_g_mean_mag": ["g_mag", "phot_g_mag"],
        "bp_rp": ["bp_minus_rp", "phot_bp_rp_colour"],
        "period": ["orbital_period", "period_day", "p_orb"],
        "eccentricity": ["ecc", "orbit_eccentricity"],
        "a_thiele_innes": ["thiele_innes_a", "a_ti", "a_thiele_innes_mas"],
        "b_thiele_innes": ["thiele_innes_b", "b_ti", "b_thiele_innes_mas"],
        "f_thiele_innes": ["thiele_innes_f", "f_ti", "f_thiele_innes_mas"],
        "g_thiele_innes": ["thiele_innes_g", "g_ti", "g_thiele_innes_mas"],
        "significance": ["orbit_significance", "solution_significance", "nss_significance"],
        "ipd_frac_multi_peak": ["ipd_multi_peak_frac", "frac_multi_peak"],
    }
    required_cols_by_table: dict[str, set[str]] = {
        "gaia_source": {"source_id", "ra", "dec", "parallax", "parallax_error", "parallax_over_error", "phot_g_mean_mag", "bp_rp"},
        "nss_two_body_orbit": {"source_id", "period", "eccentricity", "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes", "significance"},
    }
    any_missing_required_cols = False
    for logical in ("gaia_source", "nss_two_body_orbit"):
        live_tbl = diff_report["table_matches"].get(logical)
        if not live_tbl:
            continue
        actual_cols = key_cols.get(live_tbl)
        if not actual_cols or (len(actual_cols) == 1 and str(actual_cols[0]).startswith("ERROR:")):
            last_exc = None
            candidate_mirrors = [best] + [m for m in live if m != best and live_tbl in status["mirrors"].get(m, {}).get("tables", [])]
            for m_try in candidate_mirrors:
                try:
                    actual_cols = inspect_table_columns(status["mirrors"][m_try], live_tbl)
                    key_cols[live_tbl] = actual_cols
                    last_exc = None
                    break
                except Exception as exc:
                    last_exc = exc
            if last_exc is not None:
                lines.append(f"- `{logical}` (`{live_tbl}`): ERROR fetching columns: `{last_exc}`")
                any_missing_required_cols = True
                continue
        actual_set = set(actual_cols)
        actual_low = {c.lower(): c for c in actual_cols}
        missing_for_tbl: dict[str, list[str]] = {}
        auto_mapped_cols: list[str] = []
        req_set = required_cols_by_table.get(logical, set())
        resolved_map: dict[str, str] = {}
        for canon_col, mapped_col in list(smap["columns"][logical].items()):
            # 1. Always prefer exact canonical column name first (prevents stale poisoned overrides!)
            resolved = None
            if canon_col in actual_set:
                resolved = canon_col
            elif canon_col.lower() in actual_low:
                resolved = actual_low[canon_col.lower()]
            elif mapped_col in actual_set:
                resolved = mapped_col
            elif mapped_col.lower() in actual_low:
                resolved = actual_low[mapped_col.lower()]
            # 2. Explicit vetted alias list ONLY (NO fuzzy difflib auto-writes for scientific columns!)
            if not resolved:
                for alias in known_col_aliases.get(canon_col, []):
                    if alias.lower() in actual_low:
                        resolved = actual_low[alias.lower()]
                        break
            if resolved:
                resolved_map[canon_col] = resolved
                if resolved != mapped_col:
                    smap["columns"][logical][canon_col] = resolved
                    diff_report["auto_updated_map"] = True
                    auto_mapped_cols.append(f"`{canon_col}` -> `{resolved}`")
            else:
                close = difflib.get_close_matches(canon_col, actual_cols, n=4, cutoff=0.45)
                missing_for_tbl[canon_col] = close
                if canon_col in req_set:
                    any_missing_required_cols = True

        # 3. Duplicate-mapping guard: distinct logical columns MUST map to distinct physical columns!
        rev_seen: dict[str, list[str]] = {}
        for c_canon, c_phys in resolved_map.items():
            rev_seen.setdefault(c_phys.lower(), []).append(c_canon)
        dup_collisions = {phys: canons for phys, canons in rev_seen.items() if len(canons) > 1}
        if dup_collisions:
            any_missing_required_cols = True
            diff_report.setdefault("duplicate_column_mappings", {})[logical] = dup_collisions
            lines.append(f"- `{logical}` (`{live_tbl}`): **DUPLICATE COLUMN MAPPING COLLISION**: `{dup_collisions}`")

        if auto_mapped_cols:
            lines.append(f"- `{logical}` (`{live_tbl}`): AUTO-MAPPED {len(auto_mapped_cols)} column(s): {', '.join(auto_mapped_cols)}")
        if missing_for_tbl:
            diff_report["missing_columns"][logical] = missing_for_tbl
            req_miss = [c for c in missing_for_tbl if c in req_set]
            opt_miss = [c for c in missing_for_tbl if c not in req_set]
            lines.append(
                f"- `{logical}` (`{live_tbl}`): **{len(req_miss)} required / {len(opt_miss)} optional column mismatch(es)**"
            )
            for c_name, sugg in missing_for_tbl.items():
                tag = "REQUIRED" if c_name in req_set else "optional"
                lines.append(f"  - [{tag}] expected `{smap['columns'][logical][c_name]}` (for `{c_name}`) -> closest live: `{sugg}`")
        elif not auto_mapped_cols and not dup_collisions:
            lines.append(f"- `{logical}` (`{live_tbl}`): ALL {len(smap['columns'][logical])} expected columns OK")

    # 4. Real 1-row orbit-projection canary when schema looks OK and mirror has tap_base
    orbit_canary_ok = True
    orb_tbl = diff_report["table_matches"].get("nss_two_body_orbit")
    if all_required_tables_ok and not any_missing_required_cols and orb_tbl and best_mirror.get("tap_base"):
        oc = smap["columns"]["nss_two_body_orbit"]
        canary_adql = (
            f"SELECT TOP 1 {oc['source_id']} AS source_id, {oc['period']} AS period, "
            f"{oc['a_thiele_innes']} AS a_thiele_innes, {oc['b_thiele_innes']} AS b_thiele_innes, "
            f"{oc['f_thiele_innes']} AS f_thiele_innes, {oc['g_thiele_innes']} AS g_thiele_innes "
            f"FROM {orb_tbl}"
        )
        canary_mirrors = [best] + [m for m in live if m != best and orb_tbl in status["mirrors"].get(m, {}).get("tables", [])]
        last_oc_exc = None
        for m_try in canary_mirrors:
            try:
                cdf_orb, _ = _query_tap_df(status["mirrors"][m_try], canary_adql, timeout=20)
                diff_report["orbit_canary"] = {"ok": True, "rows": int(len(cdf_orb)), "mirror": m_try}
                last_oc_exc = None
                break
            except Exception as exc_oc:
                last_oc_exc = exc_oc
        if last_oc_exc is not None:
            orbit_canary_ok = False
            diff_report["orbit_canary"] = {"ok": False, "error": str(last_oc_exc)[:180]}
            lines.append(f"- `nss_two_body_orbit` **1-row projection canary FAILED**: `{str(last_oc_exc)[:160]}`")

    diff_report["schema_ok"] = bool(all_required_tables_ok and not any_missing_required_cols and orbit_canary_ok)
    lines.append("")
    lines.append(f"**Overall Schema Status:** `{'OK' if diff_report['schema_ok'] else 'NEEDS_MAP_EDIT'}`")

    if (diff_report["auto_updated_map"] and not diff_report.get("duplicate_column_mappings")) or not SCHEMA_MAP_PATH.exists():
        save_schema_map(smap)

    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    SCHEMA_DIFF_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return diff_report


def run_probe(schema_name: str = "gaiadr4") -> dict:
    WAVE1_DIR.mkdir(parents=True, exist_ok=True)
    status = {"utc": datetime.now(timezone.utc).isoformat(), "schema": schema_name, "mirrors": discover_dr4_mirror(schema_name=schema_name)}
    # ONLY promote mirrors whose 1-row canary actually succeeded!
    live = [k for k, v in status["mirrors"].items() if v.get("n_tables", 0) > 0 and v.get("canary_ok", False)]
    tables_only = [k for k, v in status["mirrors"].items() if v.get("n_tables", 0) > 0 and not v.get("canary_ok", False)]
    # Prefer partner mirrors first for TAP queries
    live = sorted(live, key=lambda m: am.PARTNER_FIRST_TAP_ORDER.index(m) if m in am.PARTNER_FIRST_TAP_ORDER else 99)
    status["live_dr4_mirrors"] = live
    status["tables_only_mirrors"] = tables_only
    if live:
        # Inspect columns on the mirror with the richest table inventory
        best = max(
            live,
            key=lambda m: (
                int(status["mirrors"][m].get("n_tables", 0)),
                -(am.PARTNER_FIRST_TAP_ORDER.index(m) if m in am.PARTNER_FIRST_TAP_ORDER else 99),
            ),
        )
        best_mirror = status["mirrors"][best]
        tables = best_mirror["tables"]
        smap_init = load_schema_map()
        priority_tables = [t for t in smap_init.get("tables", {}).values() if t in tables]
        other_key_tables = [
            t for t in tables
            if t not in priority_tables and any(k in t.lower() for k in ("gaia_source", "nss_two_body", "nss_masses", "exoplanet", "neighbourhood"))
        ]
        key_tables = (priority_tables + other_key_tables)[:8]
        status["key_table_columns"] = {}
        for tbl in key_tables:
            last_exc = None
            for m_try in [best] + [m for m in live if m != best and tbl in status["mirrors"].get(m, {}).get("tables", [])]:
                try:
                    status["key_table_columns"][tbl] = inspect_table_columns(status["mirrors"][m_try], tbl)
                    last_exc = None
                    break
                except Exception as exc:
                    last_exc = exc
            if last_exc is not None:
                status["key_table_columns"][tbl] = [f"ERROR: {last_exc}"]
    diff = build_schema_diff_and_update_map(status)
    status["schema_diff"] = diff
    probe_fname = "dr4_schema_probe.json" if schema_name == "gaiadr4" else f"{schema_name}_schema_probe.json"
    out = WAVE1_DIR / probe_fname
    out.write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "schema": schema_name,
                "live_dr4_mirrors": live,
                "tables_only_mirrors": tables_only,
                "schema_ok": diff["schema_ok"],
                "diff_note": str(SCHEMA_DIFF_PATH),
                "schema_map": str(SCHEMA_MAP_PATH),
                "saved": str(out),
            },
            indent=2,
        )
    )
    return status


def main() -> None:
    parser = argparse.ArgumentParser(description="Gaia DR4 Wave 1 launch sweep & schema probe")
    parser.add_argument("--mode", choices=["probe", "run"], default="probe")
    parser.add_argument("--schema", default="gaiadr4", help="TAP schema to probe (default: gaiadr4; use gaiadr3 for pre-launch rehearsal)")
    args = parser.parse_args()

    probe = run_probe(schema_name=args.schema)
    if args.mode == "probe":
        return

    live = probe.get("live_dr4_mirrors", [])
    if not live:
        print(f"Schema {args.schema} is not yet live on any configured mirror. Re-run after Dec 2 12:00 CET.")
        sys.exit(2)

    print(f"Schema {args.schema} LIVE on mirrors: {live}! Compact diff -> {SCHEMA_DIFF_PATH}")


if __name__ == "__main__":
    main()
