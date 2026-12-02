"""Preflight smoke test for Gaia mirrors, external archives, and local guardrails."""

from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am


def check_gaia_mirrors() -> dict[str, dict]:
    results: dict[str, dict] = {}
    for m in am.GAIA_MIRRORS:
        name = m["name"]
        try:
            adql = "SELECT TOP 3 schema_name FROM tap_schema.schemas WHERE schema_name LIKE '%gaia%'"
            if name == "cds_vizier":
                adql = "SELECT TOP 1 table_name FROM tap_schema.tables WHERE table_name = 'I/355/gaiadr3'"
            body, elapsed = am.tap_sync_query(m["tap_sync"], adql, fmt="csv", timeout=20, retries=0)
            preview = body.decode("utf-8", errors="replace").strip().splitlines()[:5]
            results[name] = {
                "status": "ok",
                "elapsed_s": round(elapsed, 2),
                "bytes": len(body),
                "preview": preview,
            }
        except Exception as exc:
            results[name] = {"status": "unavailable", "error": str(exc)}
    return results


def check_external_endpoints() -> dict[str, dict]:
    results: dict[str, dict] = {}
    for name, cfg in am.EXTERNAL_ENDPOINTS.items():
        try:
            if cfg.get("mode") == "get":
                body, elapsed = am.http_fetch(cfg["url"], timeout=20, retries=0)
            else:
                body, elapsed = am.tap_sync_query(
                    cfg["url"], cfg["test_adql"], fmt=cfg["format"], timeout=25, retries=0
                )
            preview = body.decode("utf-8", errors="replace").strip().splitlines()[:3]
            results[name] = {
                "status": "ok",
                "elapsed_s": round(elapsed, 2),
                "bytes": len(body),
                "preview": [line[:140] for line in preview],
            }
        except Exception as exc:
            results[name] = {"status": "unavailable", "error": str(exc)}
    return results


def main() -> None:
    report = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "project_disk_mb": round(am.project_disk_usage_bytes() / (1024 * 1024), 3),
        "disk_cap_gb": 50.0,
        "gaia_mirrors": check_gaia_mirrors(),
        "external_endpoints": check_external_endpoints(),
    }
    out = am.ROOT / "logs" / "preflight_report.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
