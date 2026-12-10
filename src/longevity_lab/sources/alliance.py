"""Alliance of Genome Resources: combined orthology file (human, rat, mouse, zebrafish, frogs,
fly, worm, budding yeast), used to map human ChEMBL target genes to model-organism genes.

* File: https://fms.alliancegenome.org/download/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz (listed on
  https://www.alliancegenome.org/downloads). Saved verbatim (gzip); the header comment block
  (database version, generation date, orthology filter) is parsed into the manifest.
* Licence (https://www.alliancegenome.org/privacy-warranty-licensing, checked 2026-12-10):
  "All annotations and data produced by Alliance members that are accessible from
  alliancegenome.org are distributed under a CC BY 4.0 license."
* Citation verified on PubMed: Alliance of Genome Resources Consortium (2024) Genetics 227(1):
  iyae049, PMID 38552170.

Evidence level: orthology calls are **computational predictions** (each row lists which
algorithms agree; this file uses the Alliance "Stringent" filter). They are not experimental
evidence that two genes have the same function.
"""

from __future__ import annotations

import gzip
import io
import re
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter
from longevity_lab.sources.http import Client

SOURCE = "alliance"
URL = "https://fms.alliancegenome.org/download/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz"
DOWNLOADS_PAGE = "https://www.alliancegenome.org/downloads"
LICENSE = "CC BY 4.0"
LICENSE_URL = "https://creativecommons.org/licenses/by/4.0/"
TERMS_URL = "https://www.alliancegenome.org/privacy-warranty-licensing"
CITATION = ("Alliance of Genome Resources Consortium (2024) \"Updates to the Alliance of Genome "
            "Resources central infrastructure.\" Genetics 227(1):iyae049. "
            "doi:10.1093/genetics/iyae049. PMID 38552170")
FILE_NAME = "ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz"
COLUMNS = ["Gene1ID", "Gene1Symbol", "Gene1SpeciesTaxonID", "Gene1SpeciesName", "Gene2ID",
           "Gene2Symbol", "Gene2SpeciesTaxonID", "Gene2SpeciesName", "Algorithms",
           "AlgorithmsMatch", "OutOfAlgorithms", "IsBestScore", "IsBestRevScore"]
HUMAN = "Homo sapiens"


class FetchError(RuntimeError):
    pass


def parse_header(text_head: str) -> dict[str, Any]:
    """'# Alliance Database Version: 9.0.0' ... -> {'Alliance Database Version': '9.0.0'}."""
    out = {}
    for line in text_head.splitlines():
        if not line.startswith("#"):
            break
        m = re.match(r"#\s*([^:#]+?):\s*(.*\S)\s*$", line)
        if m:
            out[m.group(1)] = m.group(2)
    return out


def fetch(dest_root: Path, client: Client | None = None) -> Path:
    client = client or Client(delay=1.0)
    with SnapshotWriter(dest_root) as snap:
        r = client.request("GET", URL, binary=True)
        if r["status"] != 200 or not r["body"]:
            raise FetchError(f"{URL}: {r['status']} {r['error']}")
        (snap.dir / FILE_NAME).write_bytes(r["body"])
        with gzip.open(io.BytesIO(r["body"]), "rt", encoding="utf-8") as fh:
            head = "".join(line for _, line in zip(range(40), fh, strict=False))
        return snap.finish({
            "source": SOURCE, "source_name": "Alliance of Genome Resources - orthology",
            "download_url": URL, "downloads_page": DOWNLOADS_PAGE, "terms_url": TERMS_URL,
            "file": FILE_NAME, "file_header": parse_header(head),
            "http": {"status": r["status"], **r["headers"]},
            "fetched_at_utc": r["fetched_at_utc"],
            "license": LICENSE, "license_url": LICENSE_URL, "citation": CITATION,
            "evidence_level": "computational prediction (orthology algorithms)",
            "tool": f"longevity-lab {__version__}",
        })


def read_human_pairs(snapshot_dir: Path, species: set[str] | None = None) -> pd.DataFrame:
    """Rows whose Gene1 is human (the file lists every pair in both directions; the human-first
    rows are kept verbatim, nothing is swapped). ``source_row`` = 1-based line number in the
    decompressed file (comment lines included)."""
    path = snapshot_dir / FILE_NAME
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        n_comment = 0
        for line in fh:
            if not line.startswith("#"):
                break
            n_comment += 1
    df = pd.read_csv(path, sep="\t", skiprows=n_comment, dtype=str, keep_default_na=False)
    if list(df.columns) != COLUMNS:
        raise FetchError(f"unexpected columns {list(df.columns)}")
    df.insert(0, "source_row", range(n_comment + 2, n_comment + 2 + len(df)))
    out = df[(df["Gene1SpeciesName"] == HUMAN) & (df["Gene2SpeciesName"] != HUMAN)]
    if species is not None:
        out = out[out["Gene2SpeciesName"].isin(species)]
    out = out.rename(columns={
        "Gene1ID": "human_gene_id", "Gene1Symbol": "human_symbol", "Gene2ID": "ortholog_gene_id",
        "Gene2Symbol": "ortholog_symbol", "Gene2SpeciesName": "ortholog_species",
        "Algorithms": "algorithms", "AlgorithmsMatch": "algorithms_match",
        "OutOfAlgorithms": "out_of_algorithms", "IsBestScore": "is_best_score",
        "IsBestRevScore": "is_best_rev_score"})
    for c in ("algorithms_match", "out_of_algorithms"):
        out[c] = pd.to_numeric(out[c], errors="coerce").astype("Int64")
    # IsBestScore / IsBestRevScore kept as text: besides Yes / No the file has "Yes_Adjusted",
    # whose meaning is not documented in the file - stored, not interpreted
    return out[["source_row", "human_gene_id", "human_symbol", "ortholog_species",
                "ortholog_gene_id", "ortholog_symbol", "algorithms", "algorithms_match",
                "out_of_algorithms", "is_best_score", "is_best_rev_score"]
               ].reset_index(drop=True)
