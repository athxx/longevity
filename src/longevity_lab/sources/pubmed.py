"""PubMed bibliographic metadata via NCBI E-utilities (ESummary).

Used only to display title / journal / year for PubMed IDs that DrugAge already cites. Raw JSON
responses are stored unmodified in a snapshot directory with a manifest, like every other source.

Privacy: no e-mail address is sent. Users may opt in by setting NCBI_EMAIL and/or NCBI_API_KEY.
"""

from __future__ import annotations

import json
import os
import shutil
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import requests

from longevity_lab import __version__
from longevity_lab.provenance import file_record, snapshot_id_for, utc_now, write_manifest
from longevity_lab.sources.http import Client

SOURCE = "pubmed"
ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
TOOL = "longevity-lab"
BATCH_SIZE = 200
TERMS_URL = "https://www.ncbi.nlm.nih.gov/books/NBK25497/"


def _params(ids: list[str]) -> dict[str, str]:
    p = {"db": "pubmed", "id": ",".join(ids), "retmode": "json", "tool": TOOL}
    if email := os.environ.get("NCBI_EMAIL"):
        p["email"] = email
    if key := os.environ.get("NCBI_API_KEY"):
        p["api_key"] = key
    return p


def fetch(
    pmids: Iterable[str],
    dest_root: Path,
    session: requests.Session | None = None,
    delay: float | None = None,
    timeout: int = 60,
) -> Path:
    ids = sorted({str(p).strip() for p in pmids if str(p).strip().isdigit()}, key=int)
    if not ids:
        raise ValueError("No valid PubMed IDs to fetch")
    session = session or requests.Session()
    session.headers.setdefault("User-Agent", f"longevity-lab/{__version__}")
    # NCBI: max 3 requests/second without an API key, 10 with one.
    if delay is None:
        delay = 0.15 if os.environ.get("NCBI_API_KEY") else 0.4

    client = Client(session=session, delay=delay, timeout=timeout)
    ts = utc_now()
    snapshot_id = snapshot_id_for(ts)
    final_dir = dest_root / snapshot_id
    partial = dest_root / f".partial-{snapshot_id}"
    partial.mkdir(parents=True, exist_ok=False)
    try:
        files = []
        for n, start in enumerate(range(0, len(ids), BATCH_SIZE)):
            batch = ids[start : start + BATCH_SIZE]
            rec = client.request("POST", ESUMMARY_URL, data=_params(batch))
            if rec["status"] != 200:  # after retries (5xx / 429 are retried by Client)
                raise requests.HTTPError(f"ESummary batch {n} failed: "
                                         f"{rec['status'] or rec['error']}")
            json.loads(rec["body"])  # fail early on non-JSON
            path = partial / f"esummary_{n:03d}.json"
            path.write_text(rec["body"], encoding="utf-8")
            files.append(path)
        manifest = {
            "source": SOURCE,
            "source_name": "PubMed (NCBI E-utilities ESummary)",
            "snapshot_id": snapshot_id,
            "download_url": ESUMMARY_URL,
            "downloaded_at_utc": ts.isoformat(),
            "requested_pmids": len(ids),
            "files": [file_record(p) for p in files],
            "terms_url": TERMS_URL,
            "note": "Bibliographic metadata only; no abstracts or full texts are stored.",
            "tool": f"longevity-lab {__version__}",
        }
        write_manifest(partial, manifest)
        partial.rename(final_dir)
    except BaseException:
        shutil.rmtree(partial, ignore_errors=True)
        raise
    return final_dir


def parse_esummary(doc: dict[str, Any]) -> list[dict[str, Any]]:
    result = doc.get("result", {})
    rows = []
    for uid in result.get("uids", []):
        rec = result.get(uid, {})
        if "error" in rec:
            rows.append({"pubmed_id": int(uid), "found": False, "error": rec["error"]})
            continue
        doi = next(
            (a.get("value") for a in rec.get("articleids", []) if a.get("idtype") == "doi"), None
        )
        sort_date = rec.get("sortpubdate") or ""
        authors = [a.get("name") for a in rec.get("authors", []) if a.get("name")]
        rows.append(
            {
                "pubmed_id": int(uid),
                "found": True,
                "error": None,
                "title": rec.get("title"),
                "journal": rec.get("fulljournalname") or rec.get("source"),
                "pub_date": rec.get("pubdate"),
                "pub_year": int(sort_date[:4]) if sort_date[:4].isdigit() else None,
                "authors": "; ".join(authors) if authors else None,
                "first_author": authors[0] if authors else None,
                "doi": doi,
            }
        )
    return rows


def load_snapshot(snapshot_dir: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for p in sorted(snapshot_dir.glob("esummary_*.json")):
        rows.extend(parse_esummary(json.loads(p.read_text(encoding="utf-8"))))
    return rows
