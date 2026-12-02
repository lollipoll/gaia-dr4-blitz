"""Fetch Day-1 arXiv Gaia DR4 papers to build an automated novelty blocklist.

Run at T+1h on Dec 2, 2026 (and periodically thereafter) to extract any 17-19 digit
Gaia source_ids announced in Day-1 DR4 release papers so our blitz targets genuine whitespace.
"""

from __future__ import annotations

import json
import re
import sys
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode

sys.path.insert(0, str(Path(__file__).resolve().parent))
import archive_mirrors as am

OUT_PATH = am.ROOT / "data" / "caches" / "day1_announced_source_ids.json"


def main() -> None:
    params = urlencode(
        {
            "search_query": '(ti:"Gaia DR4" OR abs:"Gaia DR4") AND (cat:astro-ph.SR OR cat:astro-ph.EP OR cat:astro-ph.GA)',
            "start": 0,
            "max_results": 200,
            "sortBy": "submittedDate",
            "sortOrder": "descending",
        }
    )
    url = f"https://export.arxiv.org/api/query?{params}"
    body, elapsed = am.http_fetch(url, timeout=45, retries=2)
    root = ET.fromstring(body)
    ns = {"atom": "http://www.w3.org/2005/Atom"}

    papers = []
    source_ids: set[int] = set()
    id_re = re.compile(r"\b(\d{16,19})\b")

    for entry in root.findall("atom:entry", ns):
        title = (entry.findtext("atom:title", "", ns) or "").strip().replace("\n", " ")
        summary = (entry.findtext("atom:summary", "", ns) or "").strip().replace("\n", " ")
        published = (entry.findtext("atom:published", "", ns) or "").strip()
        arxiv_id = (entry.findtext("atom:id", "", ns) or "").strip()
        found = [int(m) for m in id_re.findall(title + " " + summary)]
        source_ids.update(found)
        papers.append({"arxiv_id": arxiv_id, "published": published, "title": title, "extracted_source_ids": found})

    payload = {
        "utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(elapsed, 2),
        "n_papers": len(papers),
        "n_unique_source_ids": len(source_ids),
        "source_ids": sorted(source_ids),
        "papers": papers[:50],
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    am.log_provenance(url, "arXiv Gaia DR4 novelty blocklist", OUT_PATH, len(body), am.sha256_bytes(body))
    print(f"Indexed {len(papers)} arXiv DR4 papers -> {len(source_ids)} unique source_ids saved to {OUT_PATH}")


if __name__ == "__main__":
    main()
