"""Full text of open-access articles from PubMed Central, for verifying review quotes.

API: NCBI E-utilities ``efetch.fcgi?db=pmc&id=<numeric PMC id>&retmode=xml`` returns the JATS
XML of the article (https://www.ncbi.nlm.nih.gov/books/NBK25499/). The PMC *web pages* answer
automated clients with a browser check, so they are not used.

The XML is stored verbatim, one file per article (``PMC<id>.xml``); each article's own licence
statement (``<license>`` in the XML) is recorded in the manifest. The text is used locally only:
to check that every quote in ``curation/`` appears verbatim in the cited article. ``data/`` is
not committed, so article texts are never redistributed.
"""

from __future__ import annotations

import html as html_lib
import re
import unicodedata
import xml.etree.ElementTree as ET
from collections.abc import Iterable
from pathlib import Path

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter
from longevity_lab.sources.http import Client

SOURCE = "pmc"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CITATION = ("PubMed Central (PMC), National Library of Medicine; full texts retrieved with "
            "NCBI E-utilities efetch (db=pmc). Each article's own licence is recorded per file.")


class FetchError(RuntimeError):
    pass


def pmc_number(pmcid: str) -> str:
    m = re.fullmatch(r"(?:PMC)?(\d+)", str(pmcid).strip())
    if not m:
        raise ValueError(f"not a PMC id: {pmcid!r}")
    return m.group(1)


def article_meta(xml_text: str) -> dict:
    """PMC id, PMID, title and licence (type, URL, text) from a JATS document."""
    root = ET.fromstring(xml_text)
    art = root if root.tag == "article" else root.find(".//article")
    if art is None:
        return {}
    ids = {e.get("pub-id-type"): (e.text or "").strip()
           for e in art.findall("./front/article-meta/article-id")}
    title = art.find("./front/article-meta/title-group/article-title")
    lic = art.find(".//permissions/license")
    href = None
    if lic is not None:
        href = next((v for k, v in lic.attrib.items() if k.endswith("href")), None)
    return {
        "pmcid": ids.get("pmc") or ids.get("pmcid"),
        "pmid": ids.get("pmid"),
        "title": normalize_text("".join(title.itertext())) if title is not None else None,
        "license_type": lic.get("license-type") if lic is not None else None,
        "license_url": href,
        "license_text": normalize_text("".join(lic.itertext()))[:500] if lic is not None
        else None,
        "has_body": art.find("./body") is not None,
    }


_QUOTES = str.maketrans({"‘": "'", "’": "'", "“": '"', "”": '"',
                         "‐": "-", "‑": "-", "‒": "-", "–": "-",
                         "—": "-", "−": "-", " ": " ", " ": " ",
                         " ": " ", "µ": "μ"})


def normalize_text(text: str) -> str:
    """NFKC, unify quotes / dashes / spaces / micro sign, collapse whitespace."""
    t = unicodedata.normalize("NFKC", html_lib.unescape(text)).translate(_QUOTES)
    return re.sub(r"\s+", " ", t).strip()


def article_text(xml_text: str) -> str:
    """All text of the article (title, abstract, body, tables, figure captions), normalised.
    Elements are separated by spaces so words from adjacent cells do not merge."""
    root = ET.fromstring(xml_text)
    art = root if root.tag == "article" else root.find(".//article")
    if art is None:
        return ""
    parts = []
    for sel in ("./front/article-meta/title-group", "./front/article-meta/abstract",
                "./body", "./floats-group", "./back/app-group"):
        for el in art.findall(sel):
            parts.append(" ".join(t for t in el.itertext()))
    return normalize_text(" ".join(parts))


def contains_quote(text: str, quote: str) -> bool:
    return normalize_text(quote).casefold() in text.casefold()


def abstract_text(xml_text: str) -> str:
    """Title + abstract of a PubMed record (efetch db=pubmed XML), normalised."""
    root = ET.fromstring(xml_text)
    parts = [" ".join(e.itertext()) for sel in (".//ArticleTitle", ".//Abstract")
             for e in root.findall(sel)]
    return normalize_text(" ".join(parts))


def fetch(pmcids: Iterable[str], dest_root: Path, client: Client | None = None,
          abstract_pmids: Iterable[int] = ()) -> Path:
    """Full texts for ``pmcids``; PubMed title + abstract for ``abstract_pmids`` (used when the
    publisher does not allow full-text download)."""
    client = client or Client(delay=0.4)
    nums = sorted({pmc_number(p) for p in pmcids}, key=int)
    with SnapshotWriter(dest_root) as snap:
        abstracts = []
        for pmid in sorted({int(p) for p in abstract_pmids}):
            r = client.request("GET", EFETCH, params={"db": "pubmed", "id": str(pmid),
                                                      "retmode": "xml"})
            if r["status"] != 200 or not r["body"] or "<Abstract" not in r["body"]:
                raise FetchError(f"PMID {pmid}: no abstract ({r['status']} {r['error']})")
            (snap.dir / f"PMID{pmid}.xml").write_text(r["body"], encoding="utf-8")
            abstracts.append({"pmid": pmid, "fetched_at_utc": r["fetched_at_utc"],
                              "request": r["request"]})
        articles, unavailable = [], []
        for n in nums:
            r = client.request("GET", EFETCH, params={"db": "pmc", "id": n, "retmode": "xml"})
            if r["status"] != 200 or not r["body"]:
                raise FetchError(f"PMC{n}: {r['status']} {r['error']}")
            meta = article_meta(r["body"])
            if not meta.get("has_body"):
                # e.g. publisher does not allow full-text download via the API
                unavailable.append({"pmcid": f"PMC{n}", "reason": "no <body> in efetch XML",
                                    "fetched_at_utc": r["fetched_at_utc"]})
                continue
            (snap.dir / f"PMC{n}.xml").write_text(r["body"], encoding="utf-8")
            # our normalised id wins over the XML's (which may or may not carry "PMC")
            articles.append({**meta, "pmcid": f"PMC{n}", "fetched_at_utc": r["fetched_at_utc"],
                             "request": r["request"]})
        return snap.finish({
            "source": SOURCE, "source_name": "PubMed Central full text (E-utilities efetch)",
            "download_url": EFETCH, "articles": articles, "unavailable": unavailable,
            "abstracts": abstracts,
            "citation": CITATION,
            "license": "per article (see articles[].license_*)",
            "tool": f"longevity-lab {__version__}",
        })


def load_texts(snapshot_dir: Path) -> dict[str, str]:
    """'PMC<id>' -> normalised full text and 'PMID<id>' -> title + abstract."""
    out = {p.stem: article_text(p.read_text(encoding="utf-8"))
           for p in sorted(snapshot_dir.glob("PMC*.xml"))}
    out.update({p.stem: abstract_text(p.read_text(encoding="utf-8"))
                for p in sorted(snapshot_dir.glob("PMID*.xml"))})
    return out
