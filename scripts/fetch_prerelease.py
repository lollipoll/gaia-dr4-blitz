"""Fetch ESA Gaia DR4 pre-release sample data and official tutorial references."""

from __future__ import annotations

import json
import re
import sys
import zipfile
from pathlib import Path
from urllib.parse import urljoin

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

PRERELEASE_DIR = am.ROOT / "data" / "prerelease"
PRERELEASE_URL = "https://www.cosmos.esa.int/web/gaia/dr4-prerelease"


def fetch_and_save(url: str, dest: Path, label: str, timeout: int = 90) -> Path:
    body, elapsed = am.http_fetch(url, timeout=timeout, retries=2)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(body)
    am.log_provenance(
        endpoint=url,
        query_summary=label,
        output_path=dest,
        byte_size=len(body),
        sha256=am.sha256_bytes(body),
        extra={"elapsed_s": round(elapsed, 2)},
    )
    return dest


def main() -> None:
    PRERELEASE_DIR.mkdir(parents=True, exist_ok=True)
    summary: dict = {"prerelease_page": PRERELEASE_URL, "downloaded": [], "discovered_links": []}

    # 1. Fetch ESA DR4 pre-release page and discover data download links
    html_path = fetch_and_save(PRERELEASE_URL, PRERELEASE_DIR / "dr4_prerelease.html", "ESA DR4 prerelease page")
    html = html_path.read_text(encoding="utf-8", errors="replace")
    hrefs = sorted(set(re.findall(r'href=["\']([^"\']+)["\']', html, flags=re.I)))
    data_links = []
    for h in hrefs:
        full = urljoin(PRERELEASE_URL, h)
        if any(
            tok in full.lower()
            for tok in (".xml", ".zip", ".tar", ".tgz", ".gz", ".csv", ".fits", ".parquet", "zenodo", "github.com/esa", "cdn.gea")
        ):
            data_links.append(full)
    summary["discovered_links"] = data_links

    # 2. Download any direct archive/XML files linked on the ESA pre-release page
    for link in data_links:
        lower = link.lower()
        if any(lower.endswith(ext) for ext in (".xml", ".zip", ".tar.gz", ".tgz", ".csv", ".gz")):
            fname = Path(link.split("?")[0]).name or "prerelease_artifact"
            dest = PRERELEASE_DIR / fname
            try:
                fetch_and_save(link, dest, f"ESA DR4 prerelease artifact: {fname}")
                summary["downloaded"].append(str(dest))
                if lower.endswith(".zip"):
                    extract_dir = PRERELEASE_DIR / dest.stem
                    with zipfile.ZipFile(dest) as zf:
                        zf.extractall(extract_dir)
                    summary["downloaded"].append(f"extracted:{extract_dir}")
            except Exception as exc:
                summary.setdefault("errors", []).append(f"{link}: {exc}")

    # 3. Fetch ESA gaia-bhthree (gaia-dr4-prerelease branch) zipball for official BH3 DR4 notebook/data
    bhthree_url = "https://github.com/esa/gaia-bhthree/archive/refs/heads/gaia-dr4-prerelease.zip"
    try:
        zpath = fetch_and_save(bhthree_url, PRERELEASE_DIR / "gaia-bhthree-dr4-prerelease.zip", "ESA gaia-bhthree DR4 prerelease branch")
        extract_dir = PRERELEASE_DIR / "gaia-bhthree"
        with zipfile.ZipFile(zpath) as zf:
            zf.extractall(extract_dir)
        summary["downloaded"].append(str(extract_dir))
    except Exception as exc:
        summary.setdefault("errors", []).append(f"gaia-bhthree: {exc}")

    # 4. Query GitHub API for esa/gaia-jupyter-notebooks DR4 tutorials
    tut_api = "https://api.github.com/repos/esa/gaia-jupyter-notebooks/contents/data-release-4-tutorials"
    try:
        jpath = fetch_and_save(tut_api, PRERELEASE_DIR / "dr4_tutorials_index.json", "ESA DR4 Jupyter tutorials index")
        items = json.loads(jpath.read_text(encoding="utf-8"))
        summary["dr4_tutorials"] = [it.get("name") for it in items if isinstance(it, dict)]
    except Exception as exc:
        summary.setdefault("errors", []).append(f"dr4_tutorials: {exc}")

    out_summary = PRERELEASE_DIR / "fetch_summary.json"
    out_summary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
