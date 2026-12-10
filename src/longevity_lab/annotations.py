"""Phase 2: compound -> structure -> mechanism/target -> pathway annotations.

Snapshot selection follows the provenance chain: for each source we use the latest snapshot whose
``derived_from`` points at the upstream snapshot actually used (DrugAge -> PubChem -> ChEMBL ->
Reactome). If none matches, the latest snapshot is used and a warning is recorded.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab import config
from longevity_lab.provenance import list_snapshots, read_manifest, verify_checksums
from longevity_lab.sources import chembl, pubchem, reactome
from longevity_lab.validate import CheckResult

SCHEMAS: dict[str, dict[str, str]] = {
    "compound_identifiers": {
        "compound_key": "string", "query_name": "string", "id_source": "string",
        "match_status": "string",
        "n_cids": "Int64", "all_cids": "string", "pubchem_cid": "Int64",
        "pubchem_title": "string", "inchikey": "string", "molecular_formula": "string",
        "molecular_weight": "Float64", "smiles": "string", "covalent_unit_count": "Int64",
        "title_matches": "boolean", "multi_component": "boolean", "pubchem_url": "string"},
    "chembl_molecules": {
        "inchikey": "string", "molecule_chembl_id": "string", "parent_chembl_id": "string",
        "chembl_pref_name": "string", "max_phase": "Float64", "molecule_type": "string"},
    "chembl_mechanisms": {
        "mec_id": "Int64", "molecule_chembl_id": "string", "parent_chembl_id": "string",
        "mechanism_of_action": "string", "action_type": "string",
        "target_chembl_id": "string", "direct_interaction": "boolean",
        "mechanism_comment": "string", "mechanism_refs": "string"},
    "chembl_synonym_matches": {
        "compound_key": "string", "query_name": "string", "synonym_status": "string",
        "parent_chembl_id": "string", "candidate_parents": "string"},
    # resolved DrugAge compound -> ChEMBL molecule (exact InChIKey, else unique synonym match)
    "compound_chembl": {
        "compound_key": "string", "molecule_chembl_id": "string", "parent_chembl_id": "string",
        "match_method": "string", "pubchem_structure_mismatch": "boolean"},
    "chembl_targets": {
        "target_chembl_id": "string", "target_name": "string", "target_type": "string",
        "target_organism": "string"},
    "target_components": {
        "target_chembl_id": "string", "accession": "string", "component_type": "string",
        "component_description": "string"},
    "protein_pathways": {
        "accession": "string", "reactome_id": "string", "pathway_name": "string",
        "top_level_pathways": "string", "reactome_url": "string"},
    "reactome_accession_status": {"accession": "string", "reactome_status": "string"},
}

VIEWS = {
    # one row per (compound, curated mechanism)
    "compound_mechanisms": """
        SELECT cc.compound_key, cc.match_method, cc.pubchem_structure_mismatch,
               ci.pubchem_cid, ci.pubchem_title, ci.inchikey, ci.match_status,
               ci.title_matches, ci.multi_component,
               cc.molecule_chembl_id, cc.parent_chembl_id, cm.chembl_pref_name, cm.max_phase,
               me.mec_id, me.mechanism_of_action, me.action_type, me.direct_interaction,
               me.mechanism_refs, me.target_chembl_id, t.target_name, t.target_type,
               t.target_organism, cs.structure_status AS analysis_structure_status
        FROM compound_chembl cc
        LEFT JOIN compound_identifiers ci USING (compound_key)
        LEFT JOIN (SELECT * FROM chembl_molecules
                   QUALIFY row_number() OVER (PARTITION BY molecule_chembl_id) = 1) cm
               USING (molecule_chembl_id)
        JOIN chembl_mechanisms me ON me.parent_chembl_id = cc.parent_chembl_id
        LEFT JOIN chembl_targets t ON t.target_chembl_id = me.target_chembl_id
        LEFT JOIN compound_structures cs ON cs.compound_key = cc.compound_key""",
    # one row per (compound, mechanism, target protein component)
    "compound_target_proteins": """
        SELECT m.*, tc.accession, tc.component_description
        FROM compound_mechanisms m JOIN target_components tc USING (target_chembl_id)""",
    # one row per (compound, mechanism, protein, human Reactome pathway)
    "compound_pathways": """
        SELECT p.*, pw.reactome_id, pw.pathway_name, pw.top_level_pathways, pw.reactome_url
        FROM compound_target_proteins p JOIN protein_pathways pw USING (accession)""",
}


def empty(table: str) -> pd.DataFrame:
    return pd.DataFrame({c: pd.Series(dtype=t) for c, t in SCHEMAS[table].items()})


def conform(table: str, df: pd.DataFrame) -> pd.DataFrame:
    out = empty(table) if df is None or df.empty else df.copy()
    for c, t in SCHEMAS[table].items():
        if c not in out:
            out[c] = pd.Series(dtype=t)
        out[c] = out[c].astype(t)
    return out[list(SCHEMAS[table])]


@dataclass
class Annotations:
    tables: dict[str, pd.DataFrame]
    snapshots: list[dict[str, Any]] = field(default_factory=list)
    results: list[CheckResult] = field(default_factory=list)


def _pick(source: str, upstream_key: str | None, upstream_id: str | None,
          results: list[CheckResult]) -> Path | None:
    snaps = list_snapshots(config.raw_dir(source))
    if not snaps:
        return None
    if upstream_key is None:
        return snaps[-1]
    matching = [s for s in snaps
                if read_manifest(s).get("derived_from", {}).get(upstream_key) == upstream_id]
    if matching:
        results.append(CheckResult(f"{source}.provenance_chain", "info", True,
                                   f"{source} snapshot {matching[-1].name} derived from "
                                   f"{upstream_key} snapshot {upstream_id}"))
        return matching[-1]
    got = read_manifest(snaps[-1]).get("derived_from", {}).get(upstream_key)
    results.append(CheckResult(
        f"{source}.provenance_chain", "warning", False,
        f"No {source} snapshot derived from {upstream_key} {upstream_id}; using "
        f"{snaps[-1].name} (derived from {got}). Re-run fetch-{source} to align."))
    return snaps[-1]


def _examples(clean: pd.DataFrame, keys) -> list[int]:
    first = clean.groupby("compound_key")["record_id"].min()
    return [int(first[k]) for k in sorted(keys, key=lambda k: first.get(k, 0)) if k in first][:20]


def resolve_compound_chembl(ci: pd.DataFrame, molecules: pd.DataFrame,
                            synonyms: pd.DataFrame) -> pd.DataFrame:
    """Exact InChIKey match first; unique ChEMBL synonym match only for the rest."""
    by_key = (ci[["compound_key", "inchikey"]].dropna()
              .merge(molecules[["inchikey", "molecule_chembl_id", "parent_chembl_id"]],
                     on="inchikey")
              .drop(columns="inchikey").drop_duplicates()
              .assign(match_method="inchikey", pubchem_structure_mismatch=False))
    syn = synonyms[(synonyms["synonym_status"] == "unique")
                   & ~synonyms["compound_key"].isin(by_key["compound_key"])]
    pc_unique = set(ci.loc[ci["match_status"] == "unique", "compound_key"])
    syn = pd.DataFrame({
        "compound_key": syn["compound_key"], "molecule_chembl_id": syn["parent_chembl_id"],
        "parent_chembl_id": syn["parent_chembl_id"], "match_method": "chembl_synonym",
        "pubchem_structure_mismatch": syn["compound_key"].isin(pc_unique)})
    return pd.concat([by_key, syn], ignore_index=True)


def load(drugage_snapshot_id: str, clean: pd.DataFrame) -> Annotations:
    res: list[CheckResult] = []
    tables = {t: empty(t) for t in SCHEMAS}
    snaps: list[dict[str, Any]] = []

    def register(source: str, d: Path) -> None:
        m = read_manifest(d)
        problems = verify_checksums(d, m)
        res.append(CheckResult(f"{source}.checksums", "error", not problems,
                               f"{source} raw files match SHA-256" if not problems
                               else "; ".join(problems)))
        snaps.append({"source": source, "snapshot_id": d.name,
                      "manifest_json": json.dumps(m, ensure_ascii=False)})
        if m.get("n_failed_requests"):
            res.append(CheckResult(f"{source}.failed_requests", "warning", False,
                                   f"{m['n_failed_requests']} {source} requests failed after "
                                   "retries; affected items are treated as missing"))

    pc_dir = _pick(pubchem.SOURCE, "drugage", drugage_snapshot_id, res)
    if pc_dir is None:
        res.append(CheckResult("annotations.available", "info", True,
                               "No PubChem snapshot: mechanism/target/pathway annotations "
                               "skipped (run fetch-pubchem, fetch-chembl, fetch-reactome)"))
        return Annotations(tables, snaps, res)
    register(pubchem.SOURCE, pc_dir)
    ci = pubchem.parse(pc_dir)
    ci = ci[ci["compound_key"].isin(clean["compound_key"])]
    tables["compound_identifiers"] = conform("compound_identifiers", ci)
    n = clean["compound_key"].nunique()
    counts = ci["match_status"].value_counts().to_dict()
    src = ci["id_source"].value_counts().to_dict()
    res.append(CheckResult(
        "pubchem.coverage", "info", True,
        f"PubChem IDs for {n} compounds: {src.get('drugage', 0)} supplied by DrugAge, "
        f"{src.get('name_lookup', 0)} by name lookup; unique={counts.get('unique', 0)}, "
        f"multiple={counts.get('multiple', 0)}, not_found={counts.get('not_found', 0)}, "
        f"error={counts.get('error', 0)}"))
    missing = set(clean["compound_key"]) - set(ci["compound_key"])
    res.append(CheckResult("pubchem.all_compounds_queried", "warning", not missing,
                           "Every DrugAge compound was queried" if not missing else
                           f"{len(missing)} compounds missing from PubChem snapshot",
                           len(missing), _examples(clean, missing)))
    multi = set(ci.loc[ci["multi_component"].fillna(False), "compound_key"])
    res.append(CheckResult(
        "pubchem.multi_component", "warning", not multi,
        f"{len(multi)} PubChem records are salts/mixtures (CovalentUnitCount > 1; "
        f"{len(multi & set(ci.loc[ci['id_source'] == 'name_lookup', 'compound_key']))} of them "
        "from name lookup) - check the record is the intended substance",
        len(multi), _examples(clean, multi)))
    syn = set(ci.loc[(ci["match_status"] == "unique") & ~ci["title_matches"].fillna(True),
                     "compound_key"])
    res.append(CheckResult(
        "pubchem.synonym_only", "info", not syn,
        f"{len(syn)} unique matches via a synonym (PubChem title differs from DrugAge name)",
        len(syn), _examples(clean, syn)))
    amb = set(ci.loc[ci["match_status"] == "multiple", "compound_key"])
    res.append(CheckResult(
        "pubchem.ambiguous", "info", not amb,
        f"{len(amb)} names match several PubChem CIDs - left unresolved (no automatic choice)",
        len(amb), _examples(clean, amb)))

    ch_dir = _pick(chembl.SOURCE, "pubchem", pc_dir.name, res)
    if ch_dir is not None:
        register(chembl.SOURCE, ch_dir)
        for name, df in chembl.parse(ch_dir).items():
            tables[name] = conform(name, df)
        cc = resolve_compound_chembl(ci, tables["chembl_molecules"],
                                     tables["chembl_synonym_matches"])
        cc = tables["compound_chembl"] = conform("compound_chembl", cc)
        with_mol = set(cc["compound_key"])
        mech_parents = set(tables["chembl_mechanisms"]["parent_chembl_id"].dropna())
        with_mech = set(cc.loc[cc["parent_chembl_id"].isin(mech_parents), "compound_key"])
        by_method = cc.drop_duplicates("compound_key")["match_method"].value_counts().to_dict()
        res.append(CheckResult(
            "chembl.coverage", "info", True,
            f"{len(with_mol)}/{n} compounds found in ChEMBL (InChIKey: "
            f"{by_method.get('inchikey', 0)}, exact synonym fallback: "
            f"{by_method.get('chembl_synonym', 0)}); {len(with_mech)} have >= 1 curated "
            "mechanism of action (absence = not curated, not 'no target')"))
        mism = set(cc.loc[cc["pubchem_structure_mismatch"].fillna(False), "compound_key"])
        res.append(CheckResult(
            "chembl.pubchem_structure_mismatch", "warning", not mism,
            f"{len(mism)} compounds: the PubChem record (DrugAge CID or name match) has an "
            "InChIKey unknown to ChEMBL, but ChEMBL has a molecule with exactly this name - the "
            "two databases represent the substance differently (often salt vs parent); ChEMBL's "
            "molecule is used", len(mism), _examples(clean, mism)))
        sm = tables["chembl_synonym_matches"]
        amb = set(sm.loc[sm["synonym_status"] == "ambiguous", "compound_key"])
        res.append(CheckResult(
            "chembl.synonym_ambiguous", "info", not amb,
            f"{len(amb)} names match several ChEMBL parent molecules - left unresolved",
            len(amb), _examples(clean, amb)))

    rx_dir = _pick(reactome.SOURCE, "chembl", ch_dir.name, res) if ch_dir else None
    if rx_dir is not None:
        register(reactome.SOURCE, rx_dir)
        tables["protein_pathways"] = conform("protein_pathways", reactome.parse(rx_dir))
        st = reactome.accession_status(rx_dir)
        tables["reactome_accession_status"] = conform("reactome_accession_status", st)
        c = st["reactome_status"].value_counts().to_dict()
        res.append(CheckResult(
            "reactome.coverage", "info", True,
            f"{len(st)} target proteins: {c.get('found', 0)} in human Reactome pathways, "
            f"{c.get('none', 0)} without (e.g. non-human or uncurated), "
            f"{c.get('error', 0)} errors"))
    return Annotations(tables, snaps, res)
