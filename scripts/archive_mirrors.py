"""Resilient multi-mirror archive client & provenance logger for gaia-dr4-blitz."""

from __future__ import annotations

import hashlib
import json
import os
import threading
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.error import HTTPError
from urllib.parse import urlencode, urlparse
from urllib.request import Request, urlopen

ROOT = Path("/home/seth/Astronomy/gaia-dr4-blitz")
PROVENANCE_FILE = ROOT / "data" / "provenance.jsonl"
_PROV_LOCK = threading.Lock()

GAIA_MIRRORS: list[dict[str, str]] = [
    {
        "name": "esa_esac",
        "tap_sync": "https://gea.esac.esa.int/tap-server/tap/sync",
        "tap_base": "https://gea.esac.esa.int/tap-server/tap",
        "datalink": "https://gea.esac.esa.int/data-server/data",
        "datalink_links": "https://gea.esac.esa.int/data-server/datalink/links",
        "notes": "Primary ESA archive (opens Dec 2 12:00 CET; 5 concurrent / 50 queued job cap; 50 IDs/batch anonymous DataLink)",
    },
    {
        "name": "gaia_aip",
        "tap_sync": "https://gaia.aip.de/tap/sync",
        "tap_base": "https://gaia.aip.de/tap",
        "notes": "AIP Potsdam Partner Data Centre (preferred for heavy TAP catalog queries; supports Parquet)",
    },
    {
        "name": "ari_heidelberg",
        "tap_sync": "https://gaia.ari.uni-heidelberg.de/tap/sync",
        "tap_base": "https://gaia.ari.uni-heidelberg.de/tap",
        "notes": "ARI Heidelberg Partner Data Centre (preferred for heavy TAP catalog queries)",
    },
    {
        "name": "cds_vizier",
        "tap_sync": "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync",
        "tap_base": "https://tapvizier.cds.unistra.fr/TAPVizieR/tap",
        "notes": "CDS Strasbourg TAPVizieR",
    },
]

# Prefer Partner Data Centres for TAP SQL so ESA ESAC quota stays free for DataLink epoch astrometry
PARTNER_FIRST_TAP_ORDER: list[str] = ["gaia_aip", "ari_heidelberg", "esa_esac", "cds_vizier"]

EXTERNAL_ENDPOINTS: dict[str, dict[str, str]] = {
    "euclid_dr1": {
        "url": "https://eas.esac.esa.int/tap-server/tap/sync",
        "test_adql": "SELECT TOP 1 object_id, right_ascension, declination FROM dr1.mer_catalogue_wide_survey",
        "format": "json",
    },
    "exoplanet_archive": {
        "url": "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        "test_adql": "SELECT TOP 1 pl_name, hostname, sy_dist FROM pscomppars WHERE sy_dist IS NOT NULL",
        "format": "csv",
    },
    "noirlab_datalab": {
        "url": "https://datalab.noirlab.edu/tap/sync",
        "test_adql": "SELECT TOP 1 schema_name FROM tap_schema.schemas",
        "format": "csv",
    },
    "simbad_cfa": {
        "url": "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
        "test_adql": "SELECT TOP 1 main_id, ra, dec FROM basic WHERE main_id = 'M 31'",
        "format": "json",
    },
    "irsa_gator": {
        "url": "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=allwise_p3as_psd&spatial=cone&objstr=11.306146+41.542541&radius=5&radunits=arcsec&outfmt=1",
        "mode": "get",
    },
    "mast_ps1": {
        "url": "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra=11.306146&dec=41.542541&radius=0.002&pagesize=2",
        "mode": "get",
    },
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def log_provenance(
    endpoint: str,
    query_summary: str,
    output_path: Path | None,
    byte_size: int,
    sha256: str,
    status: str = "ok",
    extra: dict[str, Any] | None = None,
) -> None:
    PROVENANCE_FILE.parent.mkdir(parents=True, exist_ok=True)
    record: dict[str, Any] = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "endpoint": endpoint,
        "query_summary": query_summary,
        "output_path": str(output_path) if output_path else None,
        "byte_size": byte_size,
        "sha256": sha256,
        "status": status,
    }
    if extra:
        record["extra"] = extra
    with _PROV_LOCK:
        PROVENANCE_FILE.parent.mkdir(parents=True, exist_ok=True)
        with PROVENANCE_FILE.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(record) + "\n")


def project_disk_usage_bytes() -> int:
    total = 0
    for p in ROOT.rglob("*"):
        if ".venv" in p.parts:
            continue
        if p.is_file():
            total += p.stat().st_size
    return total


def _parse_retry_after(headers: Any, default_s: float) -> float:
    """Respect HTTP Retry-After header (seconds) with a safe upper cap."""
    try:
        raw = headers.get("Retry-After") if headers else None
        if raw is not None:
            return min(60.0, max(1.0, float(str(raw).strip())))
    except Exception:
        pass
    return default_s


def _get_gaia_aip_token() -> str | None:
    """Read Gaia@AIP API token from GAIA_AIP_TOKEN env var or ~/.gaia_aip_token (outside repo)."""
    raw = os.environ.get("GAIA_AIP_TOKEN", "").strip()
    if not raw:
        tok_path = Path(os.environ.get("GAIA_AIP_TOKEN_FILE", str(Path.home() / ".gaia_aip_token")))
        if tok_path.exists():
            try:
                raw = tok_path.read_text(encoding="utf-8").strip()
            except Exception:
                raw = ""
    if not raw:
        return None
    # Strip optional 'Authorization:' / 'Token ' prefix cleanly
    for pref in ("Authorization:", "authorization:", "Token ", "token "):
        if raw.startswith(pref):
            raw = raw[len(pref) :].strip()
    return raw or None


def _auth_headers_for_url(url: str) -> dict[str, str]:
    """Attach Gaia@AIP Authorization header ONLY for requests strictly targeting gaia.aip.de."""
    try:
        host = (urlparse(url).hostname or "").lower()
    except Exception:
        host = ""
    if host == "gaia.aip.de":
        tok = _get_gaia_aip_token()
        if tok:
            return {"Authorization": f"Token {tok}"}
    return {}


def http_fetch(
    url: str,
    data: dict[str, str] | None = None,
    timeout: int = 45,
    retries: int = 2,
    user_agent: str = "gaia-dr4-blitz/0.2 (astrophysics-research)",
) -> tuple[bytes, float]:
    encoded = urlencode(data).encode("utf-8") if data is not None else None
    headers = {"User-Agent": user_agent, **_auth_headers_for_url(url)}
    last_err: Exception | None = None
    for attempt in range(retries + 1):
        t0 = time.monotonic()
        try:
            req = Request(url, data=encoded, headers=headers)
            with urlopen(req, timeout=timeout) as resp:
                body = resp.read()
            return body, time.monotonic() - t0
        except HTTPError as exc:
            detail = exc.read().decode("utf-8", errors="replace")[:400]
            last_err = RuntimeError(f"HTTP {exc.code} from {url}: {detail}")
            if exc.code in (400, 401, 403, 404):
                raise last_err
            if attempt < retries:
                base_wait = 2.0 * (2**attempt)
                wait_s = _parse_retry_after(exc.headers, base_wait) if exc.code in (429, 503) else base_wait
                time.sleep(wait_s)
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(1.5 * (2**attempt))
    assert last_err is not None
    raise last_err


def tap_sync_query(
    tap_sync_url: str,
    adql: str,
    fmt: str = "csv",
    out_path: Path | None = None,
    timeout: int = 60,
    retries: int = 2,
) -> tuple[bytes, float]:
    params = {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": fmt,
        "QUERY": adql,
    }
    body, elapsed = http_fetch(tap_sync_url, data=params, timeout=timeout, retries=retries)
    head = body[:256].lstrip().lower()
    if head.startswith(b"<!doctype html") or head.startswith(b"<html"):
        raise RuntimeError(f"Endpoint returned HTML maintenance/error page ({len(body)} bytes)")
    digest = sha256_bytes(body)
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(body)
    log_provenance(
        endpoint=tap_sync_url,
        query_summary=adql[:240],
        output_path=out_path,
        byte_size=len(body),
        sha256=digest,
        extra={"elapsed_s": round(elapsed, 3), "format": fmt},
    )
    return body, elapsed


def query_gaia_with_failover(
    adql: str,
    fmt: str = "csv",
    out_path: Path | None = None,
    preferred_mirrors: list[str] | None = None,
    timeout: int = 60,
) -> tuple[str, bytes, float]:
    mirrors = GAIA_MIRRORS
    if preferred_mirrors:
        by_name = {m["name"]: m for m in GAIA_MIRRORS}
        mirrors = [by_name[n] for n in preferred_mirrors if n in by_name]
    errors: list[str] = []
    for mirror in mirrors:
        try:
            body, elapsed = tap_sync_query(
                mirror["tap_sync"], adql=adql, fmt=fmt, out_path=out_path, timeout=timeout, retries=0
            )
            return mirror["name"], body, elapsed
        except Exception as exc:
            errors.append(f"{mirror['name']}: {exc}")
    raise RuntimeError("All Gaia mirrors failed: " + " | ".join(errors))


def _hash_dataframe(df: Any) -> str:
    """Compute a real deterministic SHA-256 digest of a DataFrame's contents."""
    try:
        csv_bytes = df.to_csv(index=False).encode("utf-8")
        return sha256_bytes(csv_bytes)
    except Exception:
        return sha256_bytes(repr(df.shape).encode("utf-8"))


def _build_pyvo_session(tap_base_url: str, timeout: int = 60):
    """Create a requests.Session with explicit timeout and domain-scoped Gaia@AIP auth token."""
    import requests

    sess = requests.Session()
    auth_hdrs = _auth_headers_for_url(tap_base_url)
    if auth_hdrs:
        sess.headers.update(auth_hdrs)
    orig_req = sess.request

    def _req_with_timeout(method, url, **kwargs):
        kwargs.setdefault("timeout", timeout)
        return orig_req(method, url, **kwargs)

    sess.request = _req_with_timeout  # type: ignore[method-assign]
    return sess


def tap_sync_to_dataframe(tap_base_url: str, adql: str, timeout: int = 60):
    """Run a fast IVOA Sync TAP query via pyvo with explicit HTTP timeout."""
    import pyvo

    t0 = time.monotonic()
    sess = _build_pyvo_session(tap_base_url, timeout=timeout)
    service = pyvo.dal.TAPService(tap_base_url, session=sess)
    result = service.search(adql)
    overflow = False
    try:
        status_info = getattr(result, "status", None)
        overflow = bool(status_info and "OVERFLOW" in str(status_info).upper())
    except Exception:
        overflow = False
    table = result.to_table()
    df = table.to_pandas()
    elapsed = time.monotonic() - t0
    log_provenance(
        endpoint=tap_base_url,
        query_summary=f"[SYNC-PYVO] {adql[:220]}",
        output_path=None,
        byte_size=int(df.memory_usage(deep=True).sum()),
        sha256=_hash_dataframe(df),
        extra={"elapsed_s": round(elapsed, 2), "rows": int(len(df)), "overflow": overflow},
    )
    return df, elapsed


def _order_mirrors_partner_first(preferred_mirrors: list[str] | None) -> list[dict[str, str]]:
    by_name = {m["name"]: m for m in GAIA_MIRRORS}
    if preferred_mirrors:
        # Keep only requested mirrors, but prefer partner centres before esa_esac if both are present
        req_set = set(preferred_mirrors)
        ordered = [by_name[n] for n in PARTNER_FIRST_TAP_ORDER if n in req_set and n in by_name]
        for n in preferred_mirrors:
            if n in by_name and by_name[n] not in ordered:
                ordered.append(by_name[n])
        return ordered
    return [by_name[n] for n in PARTNER_FIRST_TAP_ORDER if n in by_name]


def query_gaia_sync_df_with_failover(
    adql: str,
    preferred_mirrors: list[str] | None = None,
    timeout: int = 60,
):
    mirrors = _order_mirrors_partner_first(preferred_mirrors)
    errors: list[str] = []
    for mirror in mirrors:
        try:
            df, elapsed = tap_sync_to_dataframe(mirror["tap_base"], adql, timeout=timeout)
            return mirror["name"], df, elapsed
        except Exception as exc:
            errors.append(f"{mirror['name']}: {exc}")
    raise RuntimeError("All Gaia sync-df mirrors failed: " + " | ".join(errors))


def tap_async_to_dataframe(
    tap_base_url: str,
    adql: str,
    poll_interval: float = 2.0,
    max_wait_s: int = 300,
):
    """Run an IVOA Async TAP job via pyvo (ideal for large all-sky Gaia queries)."""
    import pyvo

    t0 = time.monotonic()
    sess = _build_pyvo_session(tap_base_url, timeout=90)
    service = pyvo.dal.TAPService(tap_base_url, session=sess)
    job = service.submit_job(adql)
    job.run()
    try:
        while job.phase in ("QUEUED", "EXECUTING", "PENDING"):
            if time.monotonic() - t0 > max_wait_s:
                job.abort()
                raise TimeoutError(f"Async TAP job exceeded {max_wait_s}s on {tap_base_url}")
            time.sleep(poll_interval)
        if job.phase != "COMPLETED":
            raise RuntimeError(f"Async TAP job ended in phase={job.phase} on {tap_base_url}")
        result = job.fetch_result()
        overflow = False
        try:
            status_info = getattr(result, "status", None)
            overflow = bool(status_info and "OVERFLOW" in str(status_info).upper())
        except Exception:
            overflow = False
        table = result.to_table()
        df = table.to_pandas()
        elapsed = time.monotonic() - t0
        log_provenance(
            endpoint=tap_base_url,
            query_summary=f"[ASYNC] {adql[:220]}",
            output_path=None,
            byte_size=int(df.memory_usage(deep=True).sum()),
            sha256=_hash_dataframe(df),
            extra={"elapsed_s": round(elapsed, 2), "rows": int(len(df)), "overflow": overflow},
        )
        return df, elapsed
    finally:
        try:
            job.delete()
        except Exception:
            pass


def query_gaia_async_with_failover(
    adql: str,
    preferred_mirrors: list[str] | None = None,
    max_wait_s: int = 300,
):
    mirrors = _order_mirrors_partner_first(preferred_mirrors)
    errors: list[str] = []
    for mirror in mirrors:
        try:
            df, elapsed = tap_async_to_dataframe(mirror["tap_base"], adql, max_wait_s=max_wait_s)
            return mirror["name"], df, elapsed
        except Exception as exc:
            errors.append(f"{mirror['name']}: {exc}")
    raise RuntimeError("All Gaia async mirrors failed: " + " | ".join(errors))
