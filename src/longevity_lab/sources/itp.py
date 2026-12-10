"""NIA Interventions Testing Program (ITP) individual-mouse lifespan data, via the Mouse Phenome
Database (MPD) project page ITP1.

What is downloaded (one snapshot = everything below, verbatim):
* ``project_page.html`` - https://phenome.jax.org/projects/ITP1 . It lists the supplementary files,
  the official treatment table (compound name, abbreviation used in the files, cohort, dose in
  food, age at initiation) and the numbered reference list (with PubMed IDs).
* ``ITP_C<year>_Lifespan.xlsx`` - one file per cohort; one row per mouse (site, sex, group,
  status dead/removed, age in days). Only names matching ``LIFESPAN_RE`` are downloaded
  (whitelist); files marked "Deprecated file" on the page (e.g. "... w error.xlsx") are skipped
  and listed in the manifest.

Evidence level: **measured raw data** (age at death of individual mice, as deposited by the ITP).
Survival statistics computed from it are our own analysis (see survival.py).

Licence/terms (checked 2026-12-10, https://phenome.jax.org/about/termsofuse): "MPD data
contributors waive copyright and related rights ... Scholarly citation norms must be followed".
"""

from __future__ import annotations

import html as html_lib
import re
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import pandas as pd

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter
from longevity_lab.sources.http import Client

SOURCE = "itp"
BASE_URL = "https://phenome.jax.org"
PROJECT_URL = f"{BASE_URL}/projects/ITP1"
PAGE_NAME = "project_page.html"
LIFESPAN_RE = re.compile(r"^ITP_C(\d{4})_Lifespan\.xlsx$")
EXPECTED_COLUMNS = ("population", "cohort", "site", "sex", "id", "group", "dose",
                    "age_initiation", "status", "dead", "age")
LICENSE = ("MPD terms of use: data contributors waive copyright and related rights; data may be "
           "reused for any purpose; scholarly citation norms must be followed")
LICENSE_URL = f"{BASE_URL}/about/termsofuse"
CITATIONS = {
    "itp_project": ("Miller RA, Strong R, Korstanje R, Harrison DE, Rosenthal NA. ITP: "
                    "Interventions Testing Program: Effects of various treatments on lifespan and "
                    "related phenotypes in genetically heterogeneous mice (UM-HET3) (2004-2026). "
                    "Mouse Phenome Database project ITP1 (MPD:508). "
                    "https://phenome.jax.org/projects/ITP1"),
    "mpd": ("Bogue MA, et al. Mouse Phenome Database: towards a more FAIR-compliant and "
            "TRUST-worthy data repository and tool suite for phenotypes and genotypes. "
            "Nucleic Acids Res. 2023;51(D1):D1067-D1074. PMID 36330959. RRID:SCR_003212"),
}

_LINK_RE = re.compile(
    r'<a href="(?P<href>/getcurationfile\?id=(?P<fid>\d+)&(?:amp;)?mode=download)">\s*'
    r"(?:&bull;|•)?\s*Download ITP1 supplementary file,\s*(?P<name>[^<]+?)\s*</a>"
    r'(?:\s|&nbsp;)*(?:<span class="gray7">(?P<note>[^<]*)</span>)?', re.S)
_TAG_RE = re.compile(r"</?[A-Za-z!][^>]*>")  # a bare "<" (as in "p < 0.0001") is text
_WS_RE = re.compile(r"\s+")


class FetchError(RuntimeError):
    pass


def _text(fragment: str) -> str:
    return _WS_RE.sub(" ", html_lib.unescape(_TAG_RE.sub(" ", fragment))).strip()


def parse_file_links(page: str) -> list[dict]:
    """Every supplementary-file link on the project page, with the gray note next to it."""
    return [{"name": html_lib.unescape(m["name"]).strip(), "mpd_file_id": int(m["fid"]),
             "url": BASE_URL + html_lib.unescape(m["href"]),
             "page_note": (m["note"] or "").strip() or None}
            for m in _LINK_RE.finditer(page)]


def select_lifespan_files(links: list[dict]) -> tuple[list[dict], list[dict]]:
    """(selected, skipped). Whitelist: exact ``ITP_C<year>_Lifespan.xlsx`` and not deprecated."""
    selected, skipped = [], []
    for link in links:
        if not LIFESPAN_RE.match(link["name"]):
            if "lifespan" in link["name"].lower():
                note = f"; page note: {link['page_note']}" if link["page_note"] else ""
                skipped.append({**link, "reason": f"name not in whitelist{note}"})
            continue
        if link["page_note"] and "deprecated" in link["page_note"].lower():
            skipped.append({**link, "reason": f"marked on page: {link['page_note']}"})
            continue
        selected.append(link)
    names = [s["name"] for s in selected]
    if len(names) != len(set(names)):
        raise FetchError(f"duplicate lifespan file names on project page: {names}")
    return selected, skipped


def _treatment_table(page: str) -> str | None:
    for m in re.finditer(r"(?s)<table.*?</table>", page):
        if "survival?cohort=" in m.group(0) or "Age at initiation" in m.group(0):
            return m.group(0)
    return None


TREATMENT_COLUMNS = ["row_in_table", "compound_name", "group_code", "cohort", "dose_text",
                     "age_at_initiation_text", "mpd_lifespan_note", "ref_numbers"]


def parse_treatments(page: str) -> pd.DataFrame:
    """The official treatment table: one row per (compound, cohort) as printed on the page.

    ``group_code`` is the abbreviation used in the lifespan files' ``group`` column (taken from
    the survival-analysis link, else from the parentheses after the name). Texts are kept as
    printed (no unit parsing). ``mpd_lifespan_note`` is MPD's own short summary (e.g.
    "males p = 0.0004") and is stored, not used.
    """
    table = _treatment_table(page)
    rows = []
    if table:
        for i, tr in enumerate(re.findall(r"(?s)<tr[^>]*>(.*?)</tr>", table)):
            cells = re.findall(r"(?s)<td[^>]*>(.*?)</td>", tr)
            if len(cells) < 4 or not re.fullmatch(r"C\d{4}", _text(cells[1])):
                continue  # header / non-data row
            label = _text(cells[0])
            m = re.match(r"^(?P<name>.*?)\s*\((?P<code>[^()]*)\)\s*$", label)
            name, code = (m["name"], m["code"]) if m else (label, None)
            link = re.search(r'survival\?([^"]+)"', tr)
            if link:
                q = parse_qs(urlparse("?" + html_lib.unescape(link.group(1))).query)
                code = q.get("compound", [code])[0]
            note = _text(cells[4]).replace("View survival analysis", "").strip() \
                if len(cells) > 4 else ""
            refs = re.findall(r"\[(\d+)\]", _text(cells[-1]))
            rows.append({"row_in_table": i, "compound_name": name, "group_code": code,
                         "cohort": _text(cells[1]), "dose_text": _text(cells[2]) or None,
                         "age_at_initiation_text": _text(cells[3]) or None,
                         "mpd_lifespan_note": note or None,
                         "ref_numbers": ",".join(refs) or None})
    return pd.DataFrame(rows, columns=TREATMENT_COLUMNS)


REFERENCE_COLUMNS = ["ref_number", "citation", "pubmed_id"]


def parse_references(page: str) -> pd.DataFrame:
    """Numbered reference list at the bottom of the page (number -> citation text, PubMed ID)."""
    rows = []
    for m in re.finditer(r'(?s)<span class="text13">(\d+)\.</span>(.*?)</p>', page):
        body = m.group(2)
        pm = re.search(r"PubMed (\d+)", _text(body))
        cit = re.sub(r"\s*PubMed \d+.*$", "", _text(body)).strip()
        rows.append({"ref_number": int(m.group(1)), "citation": cit,
                     "pubmed_id": int(pm.group(1)) if pm else None})
    return pd.DataFrame(rows, columns=REFERENCE_COLUMNS).astype({"pubmed_id": "Int64"})


def fetch(dest_root: Path, client: Client | None = None) -> Path:
    client = client or Client(delay=1.0)
    with SnapshotWriter(dest_root) as snap:
        r = client.request("GET", PROJECT_URL)
        if r["status"] != 200 or not r["body"]:
            raise FetchError(f"Could not fetch {PROJECT_URL}: {r['status']} {r['error']}")
        page = r["body"]
        (snap.dir / PAGE_NAME).write_text(page, encoding="utf-8")
        selected, skipped = select_lifespan_files(parse_file_links(page))
        if not selected:
            raise FetchError("No lifespan files found on the project page (page layout changed?)")
        downloads = []
        for f in selected:
            d = client.request("GET", f["url"], binary=True)
            if d["status"] != 200 or not d["body"]:
                raise FetchError(f"Could not download {f['name']}: {d['status']} {d['error']}")
            if not d["body"].startswith(b"PK"):
                raise FetchError(f"{f['name']} is not an xlsx (zip) file")
            (snap.dir / f["name"]).write_bytes(d["body"])
            downloads.append({**f, "http": {"status": d["status"], **d["headers"]},
                              "fetched_at_utc": d["fetched_at_utc"]})
        return snap.finish({
            "source": SOURCE,
            "source_name": "NIA Interventions Testing Program via Mouse Phenome Database (ITP1)",
            "homepage_url": PROJECT_URL,
            "page": {"name": PAGE_NAME, "http": {"status": r["status"], **r["headers"]},
                     "fetched_at_utc": r["fetched_at_utc"]},
            "lifespan_files": downloads,
            "skipped_files": skipped,
            "license": LICENSE, "license_url": LICENSE_URL, "citations": CITATIONS,
            "tool": f"longevity-lab {__version__}",
        })


# Header variants seen in the files (C2018-C2020 put the unit in the header). Exact names only.
COLUMN_ALIASES = {"Rx(ppm)": "dose", "age_initiation(mo)": "age_initiation", "age(days)": "age"}
PROVENANCE_COLUMNS = ["source_file", "source_sheet", "source_row"]
RAW_COLUMNS = [*PROVENANCE_COLUMNS, *EXPECTED_COLUMNS, "file_note"]


def read_lifespan_file(path: Path) -> tuple[pd.DataFrame, list[dict]]:
    """All sheets' rows as text. ``source_row`` is the spreadsheet row number (header = row 1),
    so every value can be checked in Excel. Columns outside EXPECTED_COLUMNS (after the exact
    aliases above) are kept verbatim, joined into ``file_note`` (e.g. "corrected (was 1644)").
    Returns (rows, per-sheet info with the original headers)."""
    sheets = pd.read_excel(path, sheet_name=None, dtype=str, engine="openpyxl")
    frames, info = [], []
    for sheet, df in sheets.items():
        original = [str(c).strip() for c in df.columns]
        df.columns = [COLUMN_ALIASES.get(c, c) for c in original]
        extra = [c for c in df.columns if c not in EXPECTED_COLUMNS]
        note = df[extra].apply(lambda r: "; ".join(v for v in r.dropna().astype(str)) or None,
                               axis=1) if extra else pd.Series(None, index=df.index, dtype=object)
        df = df.drop(columns=extra).assign(file_note=note)
        df.insert(0, "source_row", range(2, len(df) + 2))
        df.insert(0, "source_sheet", sheet)
        df.insert(0, "source_file", path.name)
        frames.append(df.reindex(columns=RAW_COLUMNS))
        info.append({"source_file": path.name, "sheet": sheet, "n_rows": len(df),
                     "original_columns": original, "extra_columns": extra,
                     "missing_columns": [c for c in EXPECTED_COLUMNS if c not in df.columns]})
    return pd.concat(frames, ignore_index=True), info


def load_raw(snapshot_dir: Path, manifest: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Every lifespan file of the snapshot concatenated (text values, verbatim) and a per-sheet
    info table (original headers, extra/missing columns)."""
    frames, info = [], []
    for f in manifest.get("lifespan_files", []):
        df, sheet_info = read_lifespan_file(snapshot_dir / f["name"])
        frames.append(df)
        info += sheet_info
    raw = (pd.concat(frames, ignore_index=True) if frames
           else pd.DataFrame(columns=RAW_COLUMNS, dtype="string"))
    info_df = pd.DataFrame(info, columns=["source_file", "sheet", "n_rows", "original_columns",
                                          "extra_columns", "missing_columns"])
    for c in ("original_columns", "extra_columns", "missing_columns"):
        info_df[c] = info_df[c].map(lambda v: ", ".join(v))
    return raw, info_df


MICE_COLUMNS = [*PROVENANCE_COLUMNS, "population", "cohort", "site", "sex", "mouse_id",
                "group_code", "dose_raw", "dose_value", "age_initiation_raw",
                "age_initiation_months", "status", "dead", "age_days", "event", "file_note",
                "snapshot_id"]


def clean_mice(raw: pd.DataFrame, snapshot_id: str) -> pd.DataFrame:
    """Typed copy (no rows dropped, nothing inferred): numbers parsed where they are numbers,
    raw text kept next to them. ``event`` = 1 for status 'dead', 0 otherwise; a 'removed' mouse
    is censored at that age (as in the ITP papers' log-rank tests)."""
    out = raw.copy()
    for c in EXPECTED_COLUMNS:
        out[c] = out[c].astype("string").str.strip()
    out["source_row"] = out["source_row"].astype("int64")
    out = out.rename(columns={"id": "mouse_id", "group": "group_code", "dose": "dose_raw",
                              "age_initiation": "age_initiation_raw", "age": "age_days"})
    out["dose_value"] = pd.to_numeric(out["dose_raw"], errors="coerce")
    out["age_initiation_months"] = pd.to_numeric(out["age_initiation_raw"], errors="coerce")
    for c in ("age_days", "dead"):
        out[c] = pd.to_numeric(out[c], errors="coerce").astype("Int64")
    out["event"] = (out["status"].str.lower() == "dead").astype("int64")
    out["snapshot_id"] = snapshot_id
    return out[MICE_COLUMNS]
