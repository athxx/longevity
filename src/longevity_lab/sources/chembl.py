"""ChEMBL: curated mechanisms of action and their protein targets.

Chain:  InChIKey (from PubChem; fallback: exact ChEMBL synonym match on the DrugAge name, used
when PubChem's record has a different structure representation, e.g. acarbose CID 9811704 vs
ChEMBL's CID-41774 structure) -> ChEMBL molecule -> parent molecule (salts resolve to the
active parent, e.g. metformin hydrochloride -> metformin) -> mechanism(s) -> target -> UniProt
accession(s) of the target's protein components.

Evidence level: ChEMBL *mechanism* records are manually curated from drug labels, papers and
other references (each carries ``mechanism_refs``). We deliberately do NOT import bioactivity
assay data (IC50 etc.) at this stage: it is far larger and noisier, and a single binding assay
is not evidence of a mechanism.

Absence of a mechanism means "not curated in ChEMBL", not "has no target". Mechanisms are curated
mainly for approved and clinical-stage drugs.
"""

from __future__ import annotations

import json
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter, read_jsonl, write_jsonl
from longevity_lab.sources.http import Client

SOURCE = "chembl"
HOST = "https://www.ebi.ac.uk"
BASE = f"{HOST}/chembl/api/data"
DOCS_URL = "https://chembl.gitbook.io/chembl-interface-documentation/web-services"
LICENSE = "Creative Commons Attribution-ShareAlike 3.0 Unported (CC BY-SA 3.0)"
LICENSE_URL = "https://creativecommons.org/licenses/by-sa/3.0/"
CITATION = ("Zdrazil B, et al. The ChEMBL Database in 2023: a drug discovery platform spanning "
            "multiple bioactivity data types and time periods. Nucleic Acids Res. "
            "2024;52(D1):D1180-D1192. PMID 37933841")
BATCH = 50
PAGE = 1000


def _get_all(client: Client, resource: str, params: dict[str, Any]) -> list[dict[str, Any]]:
    """GET a list resource and follow ``page_meta.next``; returns every raw response record."""
    recs = [client.request("GET", f"{BASE}/{resource}.json", params={**params, "limit": PAGE})]
    while recs[-1]["status"] == 200:
        nxt = json.loads(recs[-1]["body"])["page_meta"].get("next")
        if not nxt:
            break
        recs.append(client.request("GET", HOST + nxt))
    return recs


def _items(recs: list[dict[str, Any]], key: str) -> list[dict[str, Any]]:
    out = []
    for r in recs:
        if r.get("status") == 200:
            out.extend(json.loads(r["body"])[key])
    return out


def _batched(ids: list[str], client: Client, resource: str, field: str) -> list[dict]:
    recs = []
    for i in range(0, len(ids), BATCH):
        recs += _get_all(client, resource, {f"{field}__in": ",".join(ids[i : i + BATCH])})
    return recs


def chembl_version(client: Client) -> dict[str, Any] | None:
    r = client.request("GET", f"{BASE}/status.json")
    if r["status"] != 200:
        return None
    s = json.loads(r["body"])
    return {"chembl_db_version": s.get("chembl_db_version"),
            "chembl_release_date": s.get("chembl_release_date")}


def fetch(compounds: Iterable[tuple[str, str, str | None]], dest_root: Path,
          derived_from: dict[str, str], client: Client | None = None) -> Path:
    """``compounds`` = (compound_key, name, inchikey-or-None) triples.

    1. Look up molecules by standard InChIKey (batched).
    2. Fallback for compounds whose InChIKey is missing or not in ChEMBL: exact,
       case-insensitive ChEMBL synonym match on the DrugAge name (one request per name).
    3. Mechanisms for every matched molecule and its parent; then their targets.
    """
    client = client or Client(delay=0.2)
    comps = sorted({c[0]: c for c in compounds}.values())
    keys = sorted({c[2] for c in comps if c[2]})
    with SnapshotWriter(dest_root) as snap:
        version = chembl_version(client)
        mol_recs = _batched(keys, client, "molecule", "molecule_structures__standard_inchi_key")
        found_keys = {(m.get("molecule_structures") or {}).get("standard_inchi_key")
                      for m in _items(mol_recs, "molecules")}
        syn_recs = []
        for ckey, name, ikey in comps:
            if ikey in found_keys:
                continue
            recs = _get_all(client, "molecule",
                            {"molecule_synonyms__molecule_synonym__iexact": name})
            syn_recs += [{"compound_key": ckey, "query": name, **r} for r in recs]
        mols = _items(mol_recs, "molecules") + _items(syn_recs, "molecules")
        mol_ids = {m["molecule_chembl_id"] for m in mols}
        parent_ids = {(m.get("molecule_hierarchy") or {}).get("parent_chembl_id") for m in mols}
        # parents of salts are needed for their name / max_phase
        parent_recs = _batched(sorted(parent_ids - mol_ids - {None}), client, "molecule",
                               "molecule_chembl_id")
        mol_ids |= {m["molecule_chembl_id"] for m in _items(parent_recs, "molecules")}
        mol_recs += parent_recs
        query_ids = sorted((mol_ids | parent_ids) - {None})
        mech_recs = _batched(query_ids, client, "mechanism", "molecule_chembl_id")
        mechs = _items(mech_recs, "mechanisms")
        target_ids = sorted({m["target_chembl_id"] for m in mechs if m.get("target_chembl_id")})
        tgt_recs = _batched(target_ids, client, "target", "target_chembl_id")

        write_jsonl(snap.dir / "molecules.jsonl", mol_recs)
        write_jsonl(snap.dir / "synonym_lookup.jsonl", syn_recs)
        write_jsonl(snap.dir / "mechanisms.jsonl", mech_recs)
        write_jsonl(snap.dir / "targets.jsonl", tgt_recs)
        all_recs = mol_recs + syn_recs + mech_recs + tgt_recs
        return snap.finish({
            "source": SOURCE, "source_name": "ChEMBL web services",
            "download_url": BASE, "docs_url": DOCS_URL,
            "release": version, "derived_from": derived_from,
            "license": LICENSE, "license_url": LICENSE_URL, "citation": CITATION,
            "method": "molecule by standard InChIKey; fallback exact synonym match "
                      "(molecule_synonyms__molecule_synonym__iexact) on DrugAge name -> "
                      "mechanism by molecule/parent ChEMBL ID -> target by target ChEMBL ID",
            "counts": {"compounds": len(comps), "inchikeys": len(keys),
                       "synonym_lookups": len({r["compound_key"] for r in syn_recs}),
                       "molecules": len(mol_ids), "mechanisms": len(mechs),
                       "targets": len(target_ids)},
            "n_failed_requests": sum(r["error"] is not None or r["status"] != 200
                                     for r in all_recs),
            "tool": f"longevity-lab {__version__}",
        })


def _mol_row(m: dict[str, Any]) -> dict[str, Any]:
    return {
        "inchikey": (m.get("molecule_structures") or {}).get("standard_inchi_key"),
        "molecule_chembl_id": m["molecule_chembl_id"],
        "parent_chembl_id": (m.get("molecule_hierarchy") or {}).get("parent_chembl_id")
        or m["molecule_chembl_id"],
        "chembl_pref_name": m.get("pref_name"),
        "max_phase": float(m["max_phase"]) if m.get("max_phase") is not None else None,
        "molecule_type": m.get("molecule_type"),
    }


def synonym_matches(snapshot_dir: Path) -> pd.DataFrame:
    """Per compound looked up by synonym: unique (exactly one parent molecule) / ambiguous /
    none / error. Only 'unique' matches are used downstream."""
    path = snapshot_dir / "synonym_lookup.jsonl"
    by_key: dict[str, dict[str, Any]] = {}
    for r in read_jsonl(path) if path.is_file() else []:
        e = by_key.setdefault(r["compound_key"], {"query": r["query"], "mols": [],
                                                  "error": False})
        if r.get("status") == 200:
            e["mols"] += json.loads(r["body"])["molecules"]
        else:
            e["error"] = True
    rows = []
    for k, e in sorted(by_key.items()):
        parents = sorted({_mol_row(m)["parent_chembl_id"] for m in e["mols"]})
        status = ("error" if e["error"] else "none" if not parents
                  else "unique" if len(parents) == 1 else "ambiguous")
        rows.append({"compound_key": k, "query_name": e["query"], "synonym_status": status,
                     "parent_chembl_id": parents[0] if status == "unique" else None,
                     "candidate_parents": json.dumps(parents)})
    return pd.DataFrame(rows, columns=["compound_key", "query_name", "synonym_status",
                                       "parent_chembl_id", "candidate_parents"])


def parse(snapshot_dir: Path) -> dict[str, pd.DataFrame]:
    syn_path = snapshot_dir / "synonym_lookup.jsonl"
    mols = _items(read_jsonl(snapshot_dir / "molecules.jsonl"), "molecules")
    if syn_path.is_file():
        mols += _items(read_jsonl(syn_path), "molecules")
    mechs = _items(read_jsonl(snapshot_dir / "mechanisms.jsonl"), "mechanisms")
    tgts = _items(read_jsonl(snapshot_dir / "targets.jsonl"), "targets")

    molecules = pd.DataFrame([_mol_row(m) for m in mols],
                             columns=["inchikey", "molecule_chembl_id", "parent_chembl_id",
                                      "chembl_pref_name", "max_phase", "molecule_type"])
    molecules = molecules.drop_duplicates("molecule_chembl_id")

    mechanisms = pd.DataFrame([{
        "mec_id": m.get("mec_id"),
        "molecule_chembl_id": m.get("molecule_chembl_id"),
        "parent_chembl_id": m.get("parent_molecule_chembl_id") or m.get("molecule_chembl_id"),
        "mechanism_of_action": m.get("mechanism_of_action"),
        "action_type": m.get("action_type"),
        "target_chembl_id": m.get("target_chembl_id"),
        "direct_interaction": bool(m["direct_interaction"])
        if m.get("direct_interaction") is not None else None,
        "mechanism_comment": m.get("mechanism_comment"),
        "mechanism_refs": json.dumps([{"type": r.get("ref_type"), "id": r.get("ref_id"),
                                       "url": r.get("ref_url")}
                                      for r in m.get("mechanism_refs") or []]),
    } for m in mechs], columns=["mec_id", "molecule_chembl_id", "parent_chembl_id",
                                "mechanism_of_action", "action_type", "target_chembl_id",
                                "direct_interaction", "mechanism_comment", "mechanism_refs"])
    mechanisms = mechanisms.drop_duplicates("mec_id")

    targets = pd.DataFrame([{
        "target_chembl_id": t["target_chembl_id"], "target_name": t.get("pref_name"),
        "target_type": t.get("target_type"), "target_organism": t.get("organism"),
    } for t in tgts], columns=["target_chembl_id", "target_name", "target_type",
                               "target_organism"]).drop_duplicates("target_chembl_id")
    components = pd.DataFrame([{
        "target_chembl_id": t["target_chembl_id"], "accession": c.get("accession"),
        "component_type": c.get("component_type"),
        "component_description": c.get("component_description"),
    } for t in tgts for c in t.get("target_components") or []],
        columns=["target_chembl_id", "accession", "component_type", "component_description"])
    components = components.drop_duplicates(["target_chembl_id", "accession"])
    return {"chembl_molecules": molecules, "chembl_mechanisms": mechanisms,
            "chembl_targets": targets, "target_components": components,
            "chembl_synonym_matches": synonym_matches(snapshot_dir)}
