"""Reactome: curated human pathways for target proteins (UniProt accessions).

* Per accession: ContentService ``/data/mapping/UniProt/{acc}/pathways?species=9606`` returns the
  lowest-level pathways the protein participates in (404 = none, recorded as such).
* The official flat files ReactomePathways.txt / ReactomePathwaysRelation.txt are stored too, so
  every pathway can be placed under its top-level category (e.g. "Signal Transduction").

Evidence level: manually curated pathway membership (human). Membership of a pathway does not
mean a drug acting on that protein changes the whole pathway.
Licence (data): CC0 - https://reactome.org/license (checked 2026-12-10).
"""

from __future__ import annotations

import json
from collections.abc import Iterable
from pathlib import Path

import pandas as pd

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter, read_jsonl, write_jsonl
from longevity_lab.sources.http import Client

SOURCE = "reactome"
CONTENT = "https://reactome.org/ContentService"
DOWNLOAD = "https://reactome.org/download/current"
FLAT_FILES = ("ReactomePathways.txt", "ReactomePathwaysRelation.txt")
SPECIES_TAXON = "9606"
SPECIES_NAME = "Homo sapiens"
LICENSE = "Creative Commons Public Domain Dedication (CC0) for Reactome data"
LICENSE_URL = "https://reactome.org/license"
CITATION = ("Milacic M, et al. The Reactome Pathway Knowledgebase 2024. Nucleic Acids Res. "
            "2024;52(D1):D672-D678. PMID 37941124")


class FetchError(RuntimeError):
    pass


def fetch(accessions: Iterable[str], dest_root: Path, derived_from: dict[str, str],
          client: Client | None = None) -> Path:
    client = client or Client(delay=0.2)
    accs = sorted({a for a in accessions if a})
    with SnapshotWriter(dest_root) as snap:
        v = client.request("GET", f"{CONTENT}/data/database/version")
        for name in FLAT_FILES:
            r = client.request("GET", f"{DOWNLOAD}/{name}")
            if r["status"] != 200:
                raise FetchError(f"Could not download {name}: {r['status']} {r['error']}")
            (snap.dir / name).write_text(r["body"], encoding="utf-8")
        recs = []
        for acc in accs:
            r = client.request("GET", f"{CONTENT}/data/mapping/UniProt/{acc}/pathways",
                               params={"species": SPECIES_TAXON})
            recs.append({"accession": acc, **r})
        write_jsonl(snap.dir / "uniprot_pathways.jsonl", recs)
        return snap.finish({
            "source": SOURCE, "source_name": "Reactome ContentService",
            "download_url": CONTENT, "flat_files_url": DOWNLOAD,
            "database_version": v["body"].strip() if v["status"] == 200 else None,
            "species": SPECIES_NAME, "derived_from": derived_from,
            "license": LICENSE, "license_url": LICENSE_URL, "citation": CITATION,
            "n_accessions": len(accs),
            "n_failed_requests": sum(r["error"] is not None or r["status"] not in (200, 404)
                                     for r in recs),
            "tool": f"longevity-lab {__version__}",
        })


def _top_levels(relations: pd.DataFrame, names: dict[str, str]) -> dict[str, list[str]]:
    parents: dict[str, set[str]] = {}
    for p, c in relations.itertuples(index=False):
        parents.setdefault(c, set()).add(p)
    memo: dict[str, frozenset[str]] = {}

    def roots(node: str, seen: frozenset[str] = frozenset()) -> frozenset[str]:
        if node in memo:
            return memo[node]
        ps = parents.get(node, set()) - seen
        out = frozenset({node}) if not ps else frozenset().union(
            *(roots(p, seen | {node}) for p in ps))
        memo[node] = out
        return out

    return {n: sorted(names.get(r, r) for r in roots(n)) for n in names}


def parse(snapshot_dir: Path) -> pd.DataFrame:
    names_df = pd.read_csv(snapshot_dir / FLAT_FILES[0], sep="\t", header=None,
                           names=["stId", "name", "species"], dtype=str)
    human = names_df[names_df["species"] == SPECIES_NAME]
    rel = pd.read_csv(snapshot_dir / FLAT_FILES[1], sep="\t", header=None,
                      names=["parent", "child"], dtype=str)
    rel = rel[rel["child"].isin(human["stId"])]
    top = _top_levels(rel, dict(zip(human["stId"], human["name"], strict=True)))

    rows = []
    for rec in read_jsonl(snapshot_dir / "uniprot_pathways.jsonl"):
        if rec.get("status") != 200:
            continue
        for p in json.loads(rec["body"]):
            rows.append({"accession": rec["accession"], "reactome_id": p["stId"],
                         "pathway_name": p["displayName"],
                         "top_level_pathways": "; ".join(top.get(p["stId"], [])) or None,
                         "reactome_url": f"https://reactome.org/content/detail/{p['stId']}"})
    cols = ["accession", "reactome_id", "pathway_name", "top_level_pathways", "reactome_url"]
    return pd.DataFrame(rows, columns=cols).drop_duplicates(["accession", "reactome_id"])


def accession_status(snapshot_dir: Path) -> pd.DataFrame:
    """Per accession: whether Reactome had human pathways (found / none / error)."""
    out = []
    for rec in read_jsonl(snapshot_dir / "uniprot_pathways.jsonl"):
        st = {200: "found", 404: "none"}.get(rec.get("status"), "error")
        out.append({"accession": rec["accession"], "reactome_status": st})
    return pd.DataFrame(out, columns=["accession", "reactome_status"])
