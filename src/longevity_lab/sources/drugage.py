"""DrugAge source: official URLs, licence/citation text, download and release-note parsing.

DrugAge (Human Ageing Genomic Resources, HAGR) is a manually curated database of compounds reported
to modulate lifespan in model organisms. The citation and licence strings below are copied verbatim
from https://genomics.senescence.info/legal.html (checked 2026-12-10).
"""

from __future__ import annotations

import json
import re
import shutil
import zipfile
from datetime import datetime
from pathlib import Path
from typing import Any

import pandas as pd
import requests

from longevity_lab import __version__
from longevity_lab.provenance import (
    file_record,
    snapshot_id_for,
    utc_now,
    write_manifest,
)

SOURCE = "drugage"
HOMEPAGE_URL = "https://genomics.senescence.info/drugs/"
DATASET_URL = "https://genomics.senescence.info/drugs/dataset.zip"
LEGAL_URL = "https://genomics.senescence.info/legal.html"
LICENSE = "Creative Commons Attribution 3.0 Unported (CC BY 3.0)"
LICENSE_URL = "https://creativecommons.org/licenses/by/3.0/"

DRUGAGE_CITATION = (
    "Barardo, D., Thornton, D., Thoppil, H., Walsh, M., Sharifi, S., Ferreira, S., "
    "Anzic, A., Fernandes, M., Monteiro, P., Grum, T., Cordeiro, R., De-Souza, E.A., "
    "Budovsky, A., Araujo, N., Gruber, J., Petrascheck, M., Fraifeld, V.E., Zhavoronkov, A., "
    "Moskalev, A., de Magalhaes, J.P. "
    '(2017) "The DrugAge database of ageing-related drugs." Aging Cell 16(3):594-597.'
)
HAGR_CITATION = (
    "de Magalhaes, J. P., Abidi, Z., Dos Santos, G. A., Avelar, R. A., Barardo, D., "
    "Chatsirisupachai, K., Clark, P., De-Souza, E. A., Johnson, E. J., Lopes, I., Novoa, G., "
    "Senez, L., Talay, A., Thornton, D., To, P. K. P. (2024) \"Human Ageing Genomic Resources: "
    'updates on key databases in ageing research." Nucleic Acids Research 52(D1):D900-D908.'
)

CSV_NAME = "drugage.csv"
RELEASE_NAME = "release.html"
ZIP_NAME = "dataset.zip"
ALLOWED_MEMBERS = frozenset({CSV_NAME, RELEASE_NAME})
MAX_ZIP_BYTES = 50 * 1024 * 1024
MAX_MEMBER_BYTES = 100 * 1024 * 1024

EXPECTED_COLUMNS = (
    "compound_name",
    "species",
    "strain",
    "dosage",
    "age_at_initiation",
    "treatment_duration",
    "avg_lifespan_change_percent",
    "avg_lifespan_significance",
    "max_lifespan_change_percent",
    "max_lifespan_significance",
    "gender",
    "weight_change_percent",
    "weight_change_significance",
    "ITP",
    "pubmed_id",
)

# JSON feed behind the DrugAge website's search table. NOT a documented download: it was found
# by the user (2026-12-10) because dataset.zip still ships Build 5 while the site serves Build 6.
JSON_URL = "https://genomics.senescence.info/drugs/data/data_drugage.php"
JSON_NAME = "data.json"
MAX_JSON_BYTES = 100 * 1024 * 1024
# JSON key -> raw-table column. The 15 CSV columns keep their CSV names ('sex' -> 'gender').
JSON_CORE_MAP = {c: c for c in EXPECTED_COLUMNS if c != "gender"} | {"sex": "gender"}
JSON_EXTRA_MAP = {
    "id": "drugage_id", "pubchem_cid": "pubchem_cid", "iupac_name": "iupac_name",
    "synonyms": "synonyms", "notes": "notes", "control_average": "control_average",
    "pvalue": "pvalue", "significance": "significance_summary", "symbol_hugo": "symbol_hugo",
    "title": "paper_title", "journal": "paper_journal", "author": "paper_author",
    "year": "paper_year", "volume": "paper_volume", "issue": "paper_issue",
    "pages": "paper_pages",
}
JSON_KEYS = frozenset(JSON_CORE_MAP) | frozenset(JSON_EXTRA_MAP)

USER_AGENT = f"longevity-lab/{__version__} (local research tool)"


class ArchiveError(ValueError):
    """The downloaded archive does not have the expected, safe structure."""


# --------------------------------------------------------------------------------------------
# Parsing of release notes (bundled in the zip) and the homepage announcement.
# Fields that cannot be found are returned as None; nothing is guessed.
# --------------------------------------------------------------------------------------------

_TAG_RE = re.compile(r"<[^>]+>")


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", _TAG_RE.sub(" ", html))


def _int(s: str | None) -> int | None:
    return int(s.replace(",", "")) if s else None


def parse_release_notes(html: str) -> dict[str, Any]:
    t = _text(html)
    build = re.search(r"DrugAge Build (\d+)", t)
    date = re.search(r"Release date:\s*([A-Z][a-z]+ \d{1,2}, \d{4})", t)
    entries = re.search(r"Number of entries:\s*([\d,]+)", t)
    drugs = re.search(r"Number of drugs:\s*([\d,]+)", t)
    release_date = None
    if date:
        release_date = datetime.strptime(date.group(1), "%B %d, %Y").date().isoformat()
    return {
        "build": _int(build.group(1)) if build else None,
        "release_date": release_date,
        "entries": _int(entries.group(1)) if entries else None,
        "drugs": _int(drugs.group(1)) if drugs else None,
    }


def parse_homepage_announcement(html: str) -> dict[str, Any]:
    """Parse e.g. '<a href="release.html">Build 6</a> (15/11/2026): 3,441 entries'."""
    t = _text(html)
    m = re.search(r"Build (\d+)\s*\((\d{2})/(\d{2})/(\d{4})\):\s*([\d,]+) entries", t)
    if not m:
        return {"build": None, "release_date": None, "entries": None}
    day, month, year = m.group(2), m.group(3), m.group(4)
    return {
        "build": int(m.group(1)),
        "release_date": f"{year}-{month}-{day}",
        "entries": _int(m.group(5)),
    }


# --------------------------------------------------------------------------------------------
# Archive handling
# --------------------------------------------------------------------------------------------


def safe_extract(zip_path: Path, dest: Path) -> list[Path]:
    """Extract only the known members, by exact name, refusing anything unexpected.

    We never call ``extractall`` on downloaded archives: member names are checked against an
    allow-list (which also rules out path traversal) and sizes are bounded.
    """
    out: list[Path] = []
    with zipfile.ZipFile(zip_path) as zf:
        infos = [i for i in zf.infolist() if not i.is_dir()]
        names = {i.filename for i in infos}
        unexpected = names - ALLOWED_MEMBERS
        if unexpected:
            raise ArchiveError(
                f"Unexpected archive members {sorted(unexpected)}; the DrugAge format may have "
                "changed. Review the archive manually before updating ALLOWED_MEMBERS."
            )
        if CSV_NAME not in names:
            raise ArchiveError(f"Archive does not contain {CSV_NAME}")
        for info in infos:
            if info.file_size > MAX_MEMBER_BYTES:
                raise ArchiveError(f"{info.filename} is too large ({info.file_size} bytes)")
            target = dest / info.filename
            with zf.open(info) as src, target.open("wb") as dst:
                shutil.copyfileobj(src, dst)
            out.append(target)
    return sorted(out)


# --------------------------------------------------------------------------------------------
# Fetch
# --------------------------------------------------------------------------------------------


def _session() -> requests.Session:
    s = requests.Session()
    s.headers["User-Agent"] = USER_AGENT
    return s


def fetch(dest_root: Path, session: requests.Session | None = None, timeout: int = 60) -> Path:
    """Download DrugAge into a new immutable snapshot directory and write its manifest."""
    session = session or _session()
    ts = utc_now()
    snapshot_id = snapshot_id_for(ts)
    final_dir = dest_root / snapshot_id
    if final_dir.exists():
        raise FileExistsError(final_dir)
    partial = dest_root / f".partial-{snapshot_id}"
    partial.mkdir(parents=True, exist_ok=False)
    try:
        resp = session.get(DATASET_URL, timeout=timeout)
        resp.raise_for_status()
        if len(resp.content) > MAX_ZIP_BYTES:
            raise ArchiveError(f"Archive too large: {len(resp.content)} bytes")
        zip_path = partial / ZIP_NAME
        zip_path.write_bytes(resp.content)
        extracted = safe_extract(zip_path, partial)

        release_path = partial / RELEASE_NAME
        bundled = (
            parse_release_notes(release_path.read_text(encoding="utf-8", errors="replace"))
            if release_path.is_file()
            else None
        )

        site: dict[str, Any]
        try:
            home = session.get(HOMEPAGE_URL, timeout=timeout)
            home.raise_for_status()
            site = parse_homepage_announcement(home.text)
            site["checked_at_utc"] = utc_now().isoformat()
        except requests.RequestException as e:  # best effort; recorded, not fatal
            site = {"error": f"{type(e).__name__}: {e}"}

        json_feed: dict[str, Any] = {"url": JSON_URL, "documented": False,
                                     "note": "JSON feed used by the DrugAge website search table"}
        try:
            jr = session.get(JSON_URL, timeout=timeout)
            jr.raise_for_status()
            if len(jr.content) > MAX_JSON_BYTES:
                raise ArchiveError(f"JSON feed too large: {len(jr.content)} bytes")
            doc = jr.json()  # must parse; content is stored verbatim below
            (partial / JSON_NAME).write_bytes(jr.content)
            json_feed |= {
                "status": jr.status_code, "fetched_at_utc": utc_now().isoformat(),
                "content_type": jr.headers.get("Content-Type"),
                "last_modified": jr.headers.get("Last-Modified"),
                "i_total_records": doc.get("iTotalRecords"), "n_rows": len(doc.get("data", [])),
            }
        except (requests.RequestException, ValueError) as e:  # recorded; build falls back to CSV
            json_feed["error"] = f"{type(e).__name__}: {e}"

        manifest = {
            "source": SOURCE,
            "source_name": "DrugAge (Human Ageing Genomic Resources)",
            "snapshot_id": snapshot_id,
            "homepage_url": HOMEPAGE_URL,
            "download_url": DATASET_URL,
            "downloaded_at_utc": ts.isoformat(),
            "http": {
                "status": resp.status_code,
                "last_modified": resp.headers.get("Last-Modified"),
                "etag": resp.headers.get("ETag"),
                "content_length": resp.headers.get("Content-Length"),
                "content_type": resp.headers.get("Content-Type"),
            },
            "files": [file_record(p) for p in [zip_path, *extracted, partial / JSON_NAME]
                      if p.is_file()],
            "json_feed": json_feed,
            "bundled_release": bundled,
            "site_announced_release": site,
            "license": LICENSE,
            "license_url": LICENSE_URL,
            "terms_url": LEGAL_URL,
            "citations": {"drugage": DRUGAGE_CITATION, "hagr": HAGR_CITATION},
            "tool": f"longevity-lab {__version__}",
        }
        write_manifest(partial, manifest)
        partial.rename(final_dir)
    except BaseException:
        shutil.rmtree(partial, ignore_errors=True)
        raise
    return final_dir


# --------------------------------------------------------------------------------------------
# Raw table loading (JSON feed preferred, CSV fallback)
# --------------------------------------------------------------------------------------------


def load_json_doc(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def json_to_raw(doc: dict[str, Any]) -> pd.DataFrame:
    """Tabular rendering of the JSON feed: one row per item, in feed order, every value as text
    (JSON null -> ''), the 15 CSV columns first under their CSV names, then the extra fields.
    The verbatim source remains data.json in the snapshot."""
    cmap = JSON_CORE_MAP | JSON_EXTRA_MAP
    rows = [{cmap.get(k, k): "" if v is None else str(v) for k, v in item.items()}
            for item in doc.get("data", [])]
    cols = [*EXPECTED_COLUMNS, *JSON_EXTRA_MAP.values()]
    df = pd.DataFrame(rows)
    extra = [c for c in df.columns if c not in cols]
    return df.reindex(columns=[*cols, *extra]).fillna("").astype(str)


def load_raw(snapshot_dir: Path) -> tuple[pd.DataFrame, str]:
    """Return (raw table, format). Prefers the JSON feed when the snapshot has one."""
    from longevity_lab.clean import load_raw_csv

    jp = snapshot_dir / JSON_NAME
    if jp.is_file():
        return json_to_raw(load_json_doc(jp)), "json"
    return load_raw_csv(snapshot_dir / CSV_NAME), "csv"
