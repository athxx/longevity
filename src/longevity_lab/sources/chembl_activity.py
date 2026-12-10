"""ChEMBL bioactivity measurements (phase 6) for the analysis structures.

Chain: analysis structure (``compound_structures``, i.e. after the structure reviews) -> exact
ChEMBL standard InChIKey -> parent molecule -> every activity of that parent (all salt forms)
that has a **pChEMBL value** -> assay (confidence score) and target (components, gene symbols).

Why only pChEMBL activities: ChEMBL assigns ``pchembl_value`` (= -log10 of a molar IC50 / EC50 /
Ki / Kd / potency ...) only to dose-response results with relation '=' in standard units, so the
values are comparable across papers. Inactive / qualitative / '>' results are not imported, so
"no activity on target X" here means "no comparable potency measurement", never "inactive".

Evidence level: each row is a **measurement reported in a paper or deposited dataset** and
extracted by ChEMBL (fact about that assay). It is *not* a mechanism: one in-vitro potency on an
isolated protein says nothing about what happens in an animal, and nothing about lifespan.

Requests use ChEMBL's documented ``only=`` parameter to fetch the listed fields; the raw
responses are saved verbatim (JSON lines) like every other source.
"""

from __future__ import annotations

import time
from collections.abc import Iterable
from functools import partial
from pathlib import Path
from typing import Any

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter, read_jsonl, write_jsonl
from longevity_lab.sources import chembl
from longevity_lab.sources.http import Client

SOURCE = "chembl_activity"
ACTIVITY_FIELDS = (
    "activity_id,record_id,molecule_chembl_id,parent_molecule_chembl_id,assay_chembl_id,"
    "assay_type,assay_description,bao_label,target_chembl_id,target_pref_name,"
    "target_organism,target_tax_id,standard_type,standard_relation,standard_value,"
    "standard_units,pchembl_value,data_validity_comment,potential_duplicate,activity_comment,"
    "document_chembl_id,document_year,document_journal,src_id")
ASSAY_FIELDS = ("assay_chembl_id,confidence_score,confidence_description,relationship_type,"
                "assay_organism")
MOLECULE_FIELDS = "molecule_chembl_id,pref_name,max_phase,molecule_structures,molecule_hierarchy"
DOCUMENT_FIELDS = "document_chembl_id,pubmed_id,doi,year,journal,title,src_id"
PARENT_BATCH = 10  # activity queries per parent batch are slow server-side; keep them small
ASSAY_BATCH = 100
FILES = ("molecules.jsonl", "activities.jsonl", "assays.jsonl", "targets.jsonl",
         "documents.jsonl")
KEYS = ("molecules", "activities", "assays", "targets", "documents")
SUPERSEDED_FILE = "superseded_attempts.jsonl"
# The 2026-12-10 run got HTTP 500 for whole batches during two 5-15 min server-side windows,
# longer than the client's per-request retries; the same batches succeeded later.
RETRY_WAIT_S = 300


def _ok(recs: list[dict]) -> bool:
    return all(r["status"] == 200 for r in recs)


def _fetch_batches(client: Client, resource: str, field: str, ids: list[str], batch: int,
             extra: dict[str, Any], superseded: list[dict],
             retry_wait: float = RETRY_WAIT_S) -> list[dict]:
    """Fetch ``ids`` in batches (following pagination).

    A batch with any failed page is split in halves down to single IDs; single IDs that still
    fail get one last try after ``retry_wait`` seconds. Every response of a failed attempt
    (including its successful pages) goes to ``superseded``, so the returned list holds exactly
    one final attempt per ID: no duplicate rows, and a remaining failure stays visible."""
    recs: list[dict] = []
    pending: list[list[str]] = []

    def get(chunk: list[str]) -> list[dict]:
        return chembl._get_all(client, resource, {f"{field}__in": ",".join(chunk), **extra})

    def run(chunk: list[str]) -> None:
        got = get(chunk)
        if _ok(got):
            recs.extend(got)
            return
        superseded.extend(got)
        if len(chunk) == 1:
            pending.append(chunk)
            return
        mid = len(chunk) // 2
        run(chunk[:mid])
        run(chunk[mid:])

    for i in range(0, len(ids), batch):
        run(ids[i:i + batch])
    if pending:
        time.sleep(retry_wait)
        for chunk in pending:
            recs.extend(get(chunk))  # final attempt: kept (and counted) even if it fails
    return recs


def fetch(inchikeys: Iterable[str], extra_parents: Iterable[str], dest_root: Path,
          derived_from: dict[str, str], client: Client | None = None,
          retry_wait: float = RETRY_WAIT_S) -> Path:
    """``inchikeys``: analysis-structure InChIKeys; ``extra_parents``: ChEMBL parent IDs that a
    structure review accepted as the same compound in another representation."""
    client = client or Client(delay=0.2, timeout=180)
    keys = sorted(set(inchikeys))
    superseded: list[dict] = []
    batched = partial(_fetch_batches, superseded=superseded, retry_wait=retry_wait)
    with SnapshotWriter(dest_root) as snap:
        version = chembl.chembl_version(client)
        mol_recs = batched(client, "molecule", "molecule_structures__standard_inchi_key", keys,
                           chembl.BATCH, {"only": MOLECULE_FIELDS})
        mols = chembl._items(mol_recs, "molecules")
        parents = sorted({(m.get("molecule_hierarchy") or {}).get("parent_chembl_id")
                          or m["molecule_chembl_id"] for m in mols} | set(extra_parents))
        act_recs = batched(client, "activity", "parent_molecule_chembl_id", parents,
                           PARENT_BATCH, {"pchembl_value__isnull": "false",
                                          "only": ACTIVITY_FIELDS})
        acts = chembl._items(act_recs, "activities")
        assays = sorted({a["assay_chembl_id"] for a in acts if a.get("assay_chembl_id")})
        targets = sorted({a["target_chembl_id"] for a in acts if a.get("target_chembl_id")})
        assay_recs = batched(client, "assay", "assay_chembl_id", assays, ASSAY_BATCH,
                             {"only": ASSAY_FIELDS})
        tgt_recs = batched(client, "target", "target_chembl_id", targets, chembl.BATCH, {})
        docs = sorted({a["document_chembl_id"] for a in acts if a.get("document_chembl_id")})
        doc_recs = batched(client, "document", "document_chembl_id", docs, ASSAY_BATCH,
                           {"only": DOCUMENT_FIELDS})
        groups = (mol_recs, act_recs, assay_recs, tgt_recs, doc_recs)
        for name, recs in zip(FILES, groups, strict=True):
            write_jsonl(snap.dir / name, recs)
        write_jsonl(snap.dir / SUPERSEDED_FILE, superseded)
        all_recs = [r for g in groups for r in g]
        return snap.finish({
            "source": SOURCE, "source_name": "ChEMBL web services (bioactivity)",
            "download_url": chembl.BASE, "docs_url": chembl.DOCS_URL, "release": version,
            "derived_from": derived_from, "license": chembl.LICENSE,
            "license_url": chembl.LICENSE_URL, "citation": chembl.CITATION,
            "method": "molecule by exact standard InChIKey of the analysis structure (+ parents "
                      "accepted by structure review) -> activity by parent_molecule_chembl_id "
                      "with pchembl_value__isnull=false -> assay -> target",
            "fields": {"activity": ACTIVITY_FIELDS, "assay": ASSAY_FIELDS,
                       "molecule": MOLECULE_FIELDS, "document": DOCUMENT_FIELDS},
            "queried_parents": parents,
            "counts": {"inchikeys": len(keys), "molecules": len(mols), "parents": len(parents),
                       "activities": len(acts), "assays": len(assays), "targets": len(targets),
                       "documents": len(docs)},
            "n_failed_requests": sum(r["error"] is not None or r["status"] != 200
                                     for r in all_recs),
            "superseded_attempts": {
                "file": SUPERSEDED_FILE, "n_responses": len(superseded),
                "rule": "a batch with a failed page was re-fetched in halves down to single "
                        f"IDs, then once more after {retry_wait:g} s; responses of the failed "
                        "attempts are kept here and not used by build"},
            "tool": f"longevity-lab {__version__}",
        })


def read(snapshot_dir: Path) -> dict[str, list[dict[str, Any]]]:
    """Items of every saved response, plus the 1-based line of the response that held each
    activity (``_line``) so a row can be traced to the raw file."""
    out: dict[str, list[dict[str, Any]]] = {}
    for name, key in zip(FILES, KEYS, strict=True):
        items = []
        path = snapshot_dir / name
        for line, r in enumerate(read_jsonl(path) if path.is_file() else [], 1):
            for it in chembl._items([r], key):
                items.append({**it, "_line": line})
        out[key] = items
    return out
