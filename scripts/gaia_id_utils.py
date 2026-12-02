"""Exact 64-bit Gaia source_id parsing, validation, and DR3->DR4 neighbourhood mapping.

Prevents silent float64 precision loss on 18-19 digit Gaia source_ids (IEEE 754 float64
has only 53 bits / ~15.95 decimal digits of significand) and enforces explicit DR3->DR4
identity resolution via `gaiadr4.dr3_neighbourhood`.
"""

from __future__ import annotations

import re
from typing import Any, Iterable

import numpy as np
import pandas as pd

_GAIA_ID_RE = re.compile(r"(?<!\d)(\d{15,19})(?!\d)")


def parse_gaia_source_id(val: Any) -> int | None:
    """Parse an exact 64-bit Gaia source_id from str or integer.

    Explicitly rejects floating-point inputs so precision-corrupted float64 IDs
    can never silently enter queries or joins.
    """
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return None
    if pd.isna(val):
        return None
    if isinstance(val, (bool, np.bool_)):
        raise TypeError(f"Boolean is not a valid Gaia source_id: {val!r}")
    if isinstance(val, (float, np.floating)):
        raise TypeError(
            f"Refusing to convert float {val!r} to Gaia source_id (18-19 digit IDs lose precision in float64). "
            "Parse from original decimal string or int64/Int64 column instead."
        )
    if isinstance(val, (int, np.integer)):
        iv = int(val)
        return iv if iv > 0 else None
    s = str(val).strip()
    if not s or s.lower() in ("nan", "none", "<na>", "null"):
        return None
    m = _GAIA_ID_RE.search(s)
    if not m:
        return None
    return int(m.group(1))


def extract_gaia_id_series(series: pd.Series) -> pd.Series:
    """Return nullable 64-bit integer Series (`dtype='Int64'`) with exact Gaia source_ids."""
    if pd.api.types.is_float_dtype(series.dtype):
        raise TypeError(
            f"Column '{series.name}' has float dtype ({series.dtype}); "
            "refusing float->int conversion for Gaia source_ids. Rebuild from raw string/int64 source."
        )
    parsed = [parse_gaia_source_id(v) for v in series.tolist()]
    return pd.Series(parsed, index=series.index, dtype="Int64")


def extract_gaia_id_str_series(series: pd.Series) -> pd.Series:
    """Return exact decimal string Series (with pd.NA for missing) for JSON/Parquet safety."""
    ids = extract_gaia_id_series(series)
    return ids.map(lambda x: str(int(x)) if pd.notna(x) else pd.NA).astype("string")


def exact_int_ids(series: pd.Series, limit: int | None = None) -> list[int]:
    """Return deduplicated exact Python `int` source_ids preserving order."""
    ids = extract_gaia_id_series(series)
    out: list[int] = []
    seen: set[int] = set()
    for val in ids.dropna().tolist():
        iv = int(val)
        if iv not in seen:
            seen.add(iv)
            out.append(iv)
            if limit is not None and len(out) >= limit:
                break
    return out


def format_adql_id_list(ids: Iterable[int]) -> str:
    """Format exact 64-bit integer IDs as a comma-separated ADQL IN (...) string."""
    cleaned: list[str] = []
    for x in ids:
        iv = parse_gaia_source_id(x)
        if iv is None:
            raise ValueError(f"Invalid Gaia source_id in ADQL list: {x!r}")
        cleaned.append(str(iv))
    if not cleaned:
        raise ValueError("Cannot format empty ADQL ID list")
    return ",".join(cleaned)


def resolve_dr3_to_dr4_neighbourhood(
    dr3_ids: list[int],
    neighbourhood_table: str,
    live_mirrors: list[str],
    query_fn: Any,
    chunk_size: int = 250,
    max_ang_dist_arcsec: float = 1.0,
    max_abs_dmag: float = 1.0,
    old_id_col: str = "dr3_source_id",
    new_id_col: str = "dr4_source_id",
) -> dict[str, Any]:
    """Map DR3 source_ids to DR4 source_ids using `gaiadr4.dr3_neighbourhood`.

    Returns:
      - `mapping`: dict[int, int] of unambiguously resolved dr3_id -> dr4_id
      - `dr4_to_dr3`: dict[int, int] reverse mapping for resolved stars
      - `identity_ledger`: list[dict] recording every requested DR3 ID's exact outcome
        ('EXACT_ID_MATCH', 'REASSIGNED_UNIQUE', 'AMBIGUOUS_SPLIT', 'UNMATCHED')
      - `ambiguous_queue`: list[dict] for human/forensic identity review
      - `counts`: summary counts per outcome
    """
    unique_dr3 = list(dict.fromkeys(int(x) for x in dr3_ids))
    if not unique_dr3:
        return {"mapping": {}, "dr4_to_dr3": {}, "identity_ledger": [], "ambiguous_queue": [], "counts": {}}

    frames: list[pd.DataFrame] = []
    query_errors: list[str] = []
    for i in range(0, len(unique_dr3), chunk_size):
        chunk = unique_dr3[i : i + chunk_size]
        id_str = format_adql_id_list(chunk)
        adql = (
            f"SELECT {old_id_col} AS old_id, {new_id_col} AS new_id, angular_distance, magnitude_difference "
            f"FROM {neighbourhood_table} "
            f"WHERE {old_id_col} IN ({id_str})"
        )
        try:
            _, df_chunk, _ = query_fn(adql, preferred_mirrors=live_mirrors, timeout=75)
            if len(df_chunk) > 0:
                frames.append(df_chunk)
        except Exception as exc:
            # Handle alternate column naming if DR4 uses `source_id` instead of `dr4_source_id`
            try:
                adql_alt = (
                    f"SELECT {old_id_col} AS old_id, source_id AS new_id, angular_distance, magnitude_difference "
                    f"FROM {neighbourhood_table} "
                    f"WHERE {old_id_col} IN ({id_str})"
                )
                _, df_chunk, _ = query_fn(adql_alt, preferred_mirrors=live_mirrors, timeout=75)
                if len(df_chunk) > 0:
                    frames.append(df_chunk)
            except Exception as exc2:
                query_errors.append(f"chunk {i}-{i+len(chunk)}: {exc} | alt: {exc2}")

    nb = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(
        columns=["old_id", "new_id", "angular_distance", "magnitude_difference"]
    )
    if len(nb) > 0:
        # Normalize column names from either aliased or raw mock DataFrames
        rename_map = {}
        if "old_id" not in nb.columns and old_id_col in nb.columns:
            rename_map[old_id_col] = "old_id"
        if "new_id" not in nb.columns and new_id_col in nb.columns:
            rename_map[new_id_col] = "new_id"
        if rename_map:
            nb = nb.rename(columns=rename_map)
        nb["old_id"] = extract_gaia_id_series(nb["old_id"])
        nb["new_id"] = extract_gaia_id_series(nb["new_id"])

    by_dr3: dict[int, list[dict[str, Any]]] = {}
    for row in nb.itertuples(index=False):
        if pd.isna(row.old_id) or pd.isna(row.new_id):
            continue
        k = int(row.old_id)
        by_dr3.setdefault(k, []).append(
            {
                "dr4_source_id": int(row.new_id),
                "angular_distance_mas": float(getattr(row, "angular_distance", np.nan)),
                "magnitude_difference": float(getattr(row, "magnitude_difference", np.nan)),
            }
        )

    mapping: dict[int, int] = {}
    dr4_to_dr3: dict[int, int] = {}
    identity_ledger: list[dict[str, Any]] = []
    ambiguous_queue: list[dict[str, Any]] = []
    counts = {"EXACT_ID_MATCH": 0, "REASSIGNED_UNIQUE": 0, "AMBIGUOUS_SPLIT": 0, "UNMATCHED": 0}

    for dr3_id in unique_dr3:
        cands = by_dr3.get(dr3_id, [])
        if not cands:
            counts["UNMATCHED"] += 1
            entry = {"dr3_source_id": dr3_id, "dr4_source_id": None, "status": "UNMATCHED", "candidates": []}
            identity_ledger.append(entry)
            ambiguous_queue.append(entry)
            continue

        # Filter plausible counterparts (note: Gaia neighbourhood angular_distance is in mas or arcsec depending on table;
        # detect units gracefully: if max < 30 assume arcsec unless clearly mas, use conservative check)
        # In ESA DR2/DR3 neighbourhood tables, `angular_distance` is in mas!
        plausible = []
        for c in cands:
            ang = c["angular_distance_mas"]
            dmag = c["magnitude_difference"]
            ang_ok = (not np.isfinite(ang)) or (ang <= max_ang_dist_arcsec * 1000.0)
            mag_ok = (not np.isfinite(dmag)) or (abs(dmag) <= max_abs_dmag)
            if ang_ok and mag_ok:
                plausible.append(c)

        if len(plausible) == 1:
            dr4_id = plausible[0]["dr4_source_id"]
            status = "EXACT_ID_MATCH" if dr4_id == dr3_id else "REASSIGNED_UNIQUE"
            counts[status] += 1
            mapping[dr3_id] = dr4_id
            dr4_to_dr3[dr4_id] = dr3_id
            identity_ledger.append(
                {
                    "dr3_source_id": dr3_id,
                    "dr4_source_id": dr4_id,
                    "status": status,
                    "n_plausible": 1,
                    "n_total_neighbours": len(cands),
                    "match": plausible[0],
                }
            )
        else:
            # Check if one candidate has exact identical source_id AND is clearly closest + closest mag
            exact_hits = [c for c in plausible if c["dr4_source_id"] == dr3_id]
            others = [c for c in plausible if c["dr4_source_id"] != dr3_id]
            clearly_dominant = (
                len(exact_hits) == 1
                and all(
                    np.isfinite(c["angular_distance_mas"])
                    and np.isfinite(exact_hits[0]["angular_distance_mas"])
                    and c["angular_distance_mas"] > max(200.0, 5.0 * exact_hits[0]["angular_distance_mas"])
                    for c in others
                )
            )
            if clearly_dominant:
                dr4_id = exact_hits[0]["dr4_source_id"]
                counts["EXACT_ID_MATCH"] += 1
                mapping[dr3_id] = dr4_id
                dr4_to_dr3[dr4_id] = dr3_id
                identity_ledger.append(
                    {
                        "dr3_source_id": dr3_id,
                        "dr4_source_id": dr4_id,
                        "status": "EXACT_ID_MATCH",
                        "n_plausible": len(plausible),
                        "n_total_neighbours": len(cands),
                        "match": exact_hits[0],
                        "note": "Exact ID dominant over distant neighbour(s)",
                    }
                )
            else:
                counts["AMBIGUOUS_SPLIT"] += 1
                entry = {
                    "dr3_source_id": dr3_id,
                    "dr4_source_id": None,
                    "status": "AMBIGUOUS_SPLIT",
                    "n_plausible": len(plausible),
                    "n_total_neighbours": len(cands),
                    "candidates": cands,
                }
                identity_ledger.append(entry)
                ambiguous_queue.append(entry)

    return {
        "mapping": mapping,
        "dr4_to_dr3": dr4_to_dr3,
        "identity_ledger": identity_ledger,
        "ambiguous_queue": ambiguous_queue,
        "counts": counts,
        "query_errors": query_errors,
    }
