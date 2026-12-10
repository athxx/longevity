"""Shared fixtures.

IMPORTANT: every row built here is SYNTHETIC test data. Compound names are prefixed with
``TEST_`` and PubMed IDs are in the 90000000+ range so they can never be confused with real
DrugAge records. They exist only to exercise parsing / cleaning / validation code paths.
"""

from __future__ import annotations

import csv
import io
import json
import zipfile
from pathlib import Path

import pytest

from longevity_lab.provenance import file_record, write_manifest
from longevity_lab.sources import drugage

RELEASE_HTML = """<html><body><h1>DrugAge Build 5: Release Notes</h1>
<p>Release date: November 29, 2024</p><p>Number of entries: 3,406</p>
<p>Number of drugs: 1045</p></body></html>"""

HOMEPAGE_HTML = """<ul><li class="navigation-infobox"><a href="release.html">Build 6</a>
 (15/11/2026): 3,441 entries</li></ul>"""


def row(**kw) -> dict[str, str]:
    base = {c: "" for c in drugage.EXPECTED_COLUMNS}
    base.update(
        compound_name="TEST_Alpha", species="Caenorhabditis elegans", strain="N2",
        dosage="1 mM", avg_lifespan_change_percent="10", avg_lifespan_significance="S",
        max_lifespan_significance="NA", gender="Hermaphrodite",
        weight_change_significance="NA", ITP="No", pubmed_id="90000001",
    )
    base.update(kw)
    return base


def default_rows() -> list[dict[str, str]]:
    return [
        row(),
        row(compound_name="TEST_Alpha", species="Mus musculus", strain="UM-HET3",
            avg_lifespan_change_percent="-5.5", avg_lifespan_significance="NS",
            max_lifespan_change_percent="3", max_lifespan_significance="NS", gender="Male",
            ITP="Yes", pubmed_id="90000002"),
        row(compound_name="TEST_Beta", species="Drosophila melanogaster", strain="",
            avg_lifespan_change_percent="", avg_lifespan_significance="NA", gender="Unknown",
            pubmed_id="90000003"),
        row(compound_name="  TEST_Gamma ", avg_lifespan_change_percent="25",
            pubmed_id="90000001"),
    ]


def csv_bytes(rows: list[dict[str, str]], columns=drugage.EXPECTED_COLUMNS) -> bytes:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(columns), extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue().encode("utf-8")


def zip_bytes(members: dict[str, bytes]) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        for name, data in members.items():
            zf.writestr(name, data)
    return buf.getvalue()


def json_doc(rows: list[dict[str, str]], extra: list[dict] | None = None,
             total: int | None = None) -> dict:
    """Synthetic DrugAge JSON feed (DataTables format). ``extra``: per-row overrides of the
    JSON-only fields. Empty strings in core fields become JSON null, as in the real feed."""
    items = []
    for i, r in enumerate(rows):
        item = {("sex" if k == "gender" else k): (v if v != "" else None) for k, v in r.items()}
        item |= {"id": str(9000 + i), "pubchem_cid": None, "iupac_name": None, "synonyms": None,
                 "notes": "", "control_average": None, "pvalue": None, "significance": "Y",
                 "symbol_hugo": None, "title": "TEST title", "journal": "TEST J",
                 "author": "Test A", "year": "2020", "volume": "", "issue": "", "pages": ""}
        if extra and i < len(extra):
            item |= extra[i]
        items.append(item)
    n = len(items) if total is None else total
    return {"sEcho": 0, "iTotalRecords": n, "iTotalDisplayRecords": n, "data": items}


def make_snapshot(root: Path, rows=None, snapshot_id="20260101T000000Z",
                  site_build=6, json_rows=None, json_extra=None, site_entries=3441) -> Path:
    """Create data/raw/drugage/<id>/ exactly as `fetch` would (without network).
    ``json_rows`` (list) adds a data.json feed to the snapshot."""
    d = root / "data" / "raw" / "drugage" / snapshot_id
    d.mkdir(parents=True)
    if json_rows is not None:
        (d / drugage.JSON_NAME).write_text(json.dumps(json_doc(json_rows, json_extra)))
    csv_data = csv_bytes(default_rows() if rows is None else rows)
    (d / drugage.ZIP_NAME).write_bytes(
        zip_bytes({drugage.CSV_NAME: csv_data, drugage.RELEASE_NAME: RELEASE_HTML.encode()}))
    (d / drugage.CSV_NAME).write_bytes(csv_data)
    (d / drugage.RELEASE_NAME).write_text(RELEASE_HTML)
    write_manifest(d, {
        "source": "drugage", "snapshot_id": snapshot_id,
        "downloaded_at_utc": "2026-01-01T00:00:00+00:00",
        "homepage_url": drugage.HOMEPAGE_URL, "download_url": drugage.DATASET_URL,
        "files": [file_record(d / n) for n in
                  (drugage.ZIP_NAME, drugage.CSV_NAME, drugage.RELEASE_NAME, drugage.JSON_NAME)
                  if (d / n).is_file()],
        "bundled_release": drugage.parse_release_notes(RELEASE_HTML),
        "site_announced_release": {"build": site_build, "release_date": "2026-11-15",
                                   "entries": site_entries},
        "license": drugage.LICENSE, "license_url": drugage.LICENSE_URL,
        "terms_url": drugage.LEGAL_URL,
        "citations": {"drugage": drugage.DRUGAGE_CITATION, "hagr": drugage.HAGR_CITATION},
    })
    return d


def esummary_doc(pmids: list[int], missing: tuple[int, ...] = ()) -> dict:
    result: dict = {"uids": [str(p) for p in pmids]}
    for p in pmids:
        if p in missing:
            result[str(p)] = {"uid": str(p), "error": "cannot get document summary"}
        else:
            result[str(p)] = {
                "uid": str(p), "title": f"TEST paper {p}", "fulljournalname": "TEST Journal",
                "pubdate": "2020 Jan", "sortpubdate": "2020/01/01 00:00",
                "authors": [{"name": "Test A"}, {"name": "Test B"}],
                "articleids": [{"idtype": "doi", "value": f"10.0000/test.{p}"}],
            }
    return {"result": result}


def make_pubmed_snapshot(root: Path, pmids, missing=(), snapshot_id="20260101T000100Z") -> Path:
    d = root / "data" / "raw" / "pubmed" / snapshot_id
    d.mkdir(parents=True)
    (d / "esummary_000.json").write_text(json.dumps(esummary_doc(list(pmids), missing)))
    write_manifest(d, {"source": "pubmed", "snapshot_id": snapshot_id,
                       "files": [file_record(d / "esummary_000.json")]})
    return d


@pytest.fixture
def lab_home(tmp_path, monkeypatch) -> Path:
    """Isolated project root so tests never touch the real data/ directory."""
    monkeypatch.setenv("LONGEVITY_LAB_HOME", str(tmp_path))
    monkeypatch.delenv("LONGEVITY_LAB_DB", raising=False)
    return tmp_path


class FakeResponse:
    def __init__(self, content: bytes = b"", status: int = 200, headers=None):
        self.content = content
        self.status_code = status
        self.headers = headers or {}
        self.text = content.decode("utf-8", errors="replace")

    def raise_for_status(self):
        if self.status_code >= 400:
            import requests

            raise requests.HTTPError(f"HTTP {self.status_code}")

    def json(self):
        return json.loads(self.content)


class FakeSession:
    """Maps URL -> FakeResponse; records every request."""

    def __init__(self, routes: dict[str, FakeResponse]):
        self.routes = routes
        self.calls: list[tuple[str, str, dict | None]] = []
        self.headers: dict[str, str] = {}

    def get(self, url, timeout=None):
        self.calls.append(("GET", url, None))
        return self.routes[url]

    def post(self, url, data=None, timeout=None):
        self.calls.append(("POST", url, data))
        r = self.routes[url]
        return r(data) if callable(r) else r
