"""HAGR ageing-gene and species databases: GenAge (human + model organisms), CellAge, AnAge.

Official downloads listed on https://genomics.senescence.info/download.html (checked
2026-12-10). Each zip holds one data file plus ``release.html`` (build number, date, counts):

| database            | URL                     | member (whitelist)    | citation (legal.html)  |
|---------------------|-------------------------|-----------------------|------------------------|
| GenAge human        | /genes/human_genes.zip  | genage_human.csv      | HAGR 2024              |
| GenAge model orgs.  | /genes/models_genes.zip | genage_models.csv     | HAGR 2024              |
| AnAge               | /species/dataset.zip    | anage_data.txt (TSV)  | HAGR 2024              |
| CellAge             | /cells/cellAge.zip      | cellage<N>.tsv        | Avelar et al. 2020     |

Licence (https://genomics.senescence.info/legal.html): "This work is licensed under a Creative
Commons Attribution 3.0 Unported License". Citations verified on PubMed: HAGR 2024 = PMID
37933854; CellAge = PMID 32264951.

The download page asks users to contact HAGR rather than "trying to use automated methods to
retrieve data from our website". This module only fetches the four official dataset files, on
explicit request (``longevity-lab fetch-hagr``), one request each with a 2 s delay; it never
crawls pages. Zips are saved verbatim; only whitelisted members are extracted (no extractall).
"""

from __future__ import annotations

import html as html_lib
import io
import re
import zipfile
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter
from longevity_lab.sources import drugage
from longevity_lab.sources.http import Client

SOURCE = "hagr"
BASE = "https://genomics.senescence.info"
DOWNLOAD_PAGE = f"{BASE}/download.html"
LEGAL_URL = drugage.LEGAL_URL
LICENSE, LICENSE_URL = drugage.LICENSE, drugage.LICENSE_URL
HAGR_CITATION = drugage.HAGR_CITATION + " PMID 37933854"
CELLAGE_CITATION = (
    "Avelar, R. A., Ortega, J. G., Tacutu, R., Tyler, E. J., Bennett, D., Binetti, P., "
    "Budovsky, A., Chatsirisupachai, K., Johnson, E., Murray, A., Shields, S., "
    "Tejada-Martinez, D., Thornton, D., Fraifeld, V. E., Bishop, C. L., & de Magalhaes, J. P. "
    '(2020) "A multidimensional systems biology analysis of cellular senescence in aging and '
    'disease." Genome Biology 21(1):91. PMID 32264951')

DATASETS: dict[str, dict[str, Any]] = {
    "genage_human": {"url": f"{BASE}/genes/human_genes.zip", "member": r"genage_human\.csv",
                     "sep": ",", "citation": HAGR_CITATION},
    "genage_models": {"url": f"{BASE}/genes/models_genes.zip",
                      "member": r"genage_models\.csv", "sep": ",", "citation": HAGR_CITATION},
    "anage": {"url": f"{BASE}/species/dataset.zip", "member": r"anage_data\.txt", "sep": "\t",
              "citation": HAGR_CITATION},
    "cellage": {"url": f"{BASE}/cells/cellAge.zip", "member": r"cellage\d*\.tsv", "sep": "\t",
                "citation": CELLAGE_CITATION},
}
RELEASE_MEMBER = "release.html"

# expected columns (verbatim headers of the 2023 builds); checked by validation
COLUMNS = {
    "genage_human": ["GenAge ID", "symbol", "name", "entrez gene id", "uniprot", "why"],
    "genage_models": ["GenAge ID", "symbol", "name", "organism", "entrez gene id",
                      "avg lifespan change (max obsv)", "lifespan effect",
                      "longevity influence"],
    "anage": ["HAGRID", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species",
              "Common name", "Female maturity (days)", "Male maturity (days)",
              "Gestation/Incubation (days)", "Weaning (days)", "Litter/Clutch size",
              "Litters/Clutches per year", "Inter-litter/Interbirth interval",
              "Birth weight (g)", "Weaning weight (g)", "Adult weight (g)",
              "Growth rate (1/days)", "Maximum longevity (yrs)", "Source", "Specimen origin",
              "Sample size", "Data quality", "IMR (per yr)", "MRDT (yrs)", "Metabolic rate (W)",
              "Body mass (g)", "Temperature (K)", "References"],
    "cellage": ["Entrez ID", "Gene symbol", "Gene name", "Cancer Cell", "Type of senescence",
                "Senescence Effect", "Reference"],
}


class FetchError(RuntimeError):
    pass


def _text(fragment: str) -> str:
    return re.sub(r"\s+", " ", html_lib.unescape(re.sub(r"<[^>]+>", " ", fragment))).strip()


def parse_release(release_html: str) -> dict[str, Any]:
    """'GenAge Build 21: Release Notes ... Release date: August 28, 2023 ...'."""
    t = _text(release_html)
    m = re.search(r"(\w+) Build (\d+): Release Notes", t)
    d = re.search(r"Release date: ([A-Z][a-z]+ \d{1,2}, \d{4})", t)
    counts = {k.strip(): int(v.replace(",", "")) for k, v in
              re.findall(r"Number of ([a-z ]+?): ([\d,]+)", t)}
    return {"database": m.group(1) if m else None, "build": int(m.group(2)) if m else None,
            "release_date": d.group(1) if d else None, "counts": counts}


def extract(zip_bytes: bytes, member_re: str) -> dict[str, bytes]:
    """Whitelisted members only: the data file matching ``member_re`` and release.html."""
    out = {}
    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
        names = zf.namelist()
        data = [n for n in names if re.fullmatch(member_re, n)]
        if len(data) != 1:
            raise FetchError(f"expected one member matching {member_re!r}, got {data} "
                             f"(members: {names})")
        out[data[0]] = zf.read(data[0])
        if RELEASE_MEMBER in names:
            out[RELEASE_MEMBER] = zf.read(RELEASE_MEMBER)
    return out


def fetch(dest_root: Path, client: Client | None = None) -> Path:
    client = client or Client(delay=2.0)
    with SnapshotWriter(dest_root) as snap:
        datasets = {}
        for key, spec in DATASETS.items():
            r = client.request("GET", spec["url"], binary=True)
            if r["status"] != 200 or not r["body"]:
                raise FetchError(f"{spec['url']}: {r['status']} {r['error']}")
            zip_name = f"{key}.zip"
            (snap.dir / zip_name).write_bytes(r["body"])
            members = extract(r["body"], spec["member"])
            files = {}
            for name, data in members.items():
                local = f"{key}_{name}"
                (snap.dir / local).write_bytes(data)
                files["data" if name != RELEASE_MEMBER else "release"] = local
            release = (parse_release(members[RELEASE_MEMBER].decode("utf-8", "replace"))
                       if RELEASE_MEMBER in members else {})
            datasets[key] = {"url": spec["url"], "zip": zip_name, "member":
                             next(n for n in members if n != RELEASE_MEMBER),
                             "files": files, "release": release,
                             "http": {"status": r["status"], **r["headers"]},
                             "fetched_at_utc": r["fetched_at_utc"],
                             "citation": spec["citation"]}
        return snap.finish({
            "source": SOURCE, "source_name": "Human Ageing Genomic Resources (HAGR): GenAge, "
                                             "CellAge, AnAge",
            "download_url": DOWNLOAD_PAGE, "terms_url": LEGAL_URL,
            "datasets": datasets, "license": LICENSE, "license_url": LICENSE_URL,
            "citations": {"hagr": HAGR_CITATION, "cellage": CELLAGE_CITATION},
            "access_note": "HAGR asks users not to retrieve data from the website with "
                           "automated methods; only the four official dataset files were "
                           "downloaded, once, on request",
            "tool": f"longevity-lab {__version__}",
        })


def read_table(snapshot_dir: Path, manifest: dict, key: str) -> pd.DataFrame:
    """The data file as verbatim text columns (UTF-8, CRLF handled), plus ``source_row``
    (1-based line number in the file, header = line 1)."""
    info = manifest["datasets"][key]
    raw = (snapshot_dir / info["files"]["data"]).read_bytes().decode("utf-8")
    df = pd.read_csv(io.StringIO(raw), sep=DATASETS[key]["sep"], dtype=str,
                     keep_default_na=False)
    df.insert(0, "source_row", range(2, len(df) + 2))
    return df
