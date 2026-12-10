"""Phase 6: ChEMBL bioactivity (pChEMBL potency measurements) for the analysis structures.

Compound -> ChEMBL parent (``compound_activity_molecules``), by the *reviewed* analysis
structure, never by the DrugAge-supplied CID:

* ``analysis_inchikey``  - the analysis structure's InChIKey equals exactly one ChEMBL parent's
  standard InChIKey;
* ``review_same_compound`` - a structure review concluded that ChEMBL holds the same compound
  in another representation (e.g. a tetracycline tautomer) -> that ChEMBL parent;
* not used: ``ambiguous`` (one InChIKey, several parents), ``stereo_differs`` (ChEMBL only has
  another stereoisomer - stereoisomers can differ in potency), ``not_in_chembl``.

Tables: ``compound_activity_molecules``, ``chembl_activities`` (one row per ChEMBL activity, with
assay confidence and document PubMed ID), ``activity_target_genes``.
Views: ``compound_target_activity`` (per compound x target: median pChEMBL, number of assays /
documents ...), ``compound_activity_ageing_genes`` (human single-protein targets measured with
assay confidence 9 whose gene symbol is in GenAge human / CellAge).

Evidence level: a pChEMBL value is a **measured** in-vitro potency reported in one paper (fact
about that assay). The overlap of measured targets with ageing genes is a **statistical
association**; potency on a protein is not a mechanism and says nothing about lifespan.
pChEMBL = -log10(molar concentration): 6 = 1 uM, 9 = 1 nM.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from longevity_lab.provenance import read_manifest, verify_checksums
from longevity_lab.sources import chembl_activity
from longevity_lab.structures import USABLE
from longevity_lab.validate import CheckResult

USED = ("analysis_inchikey", "review_same_compound")
SCHEMAS: dict[str, dict[str, str]] = {
    "compound_activity_molecules": {
        "compound_key": "string", "compound_name": "string", "structure_status": "string",
        "analysis_inchikey": "string", "match_method": "string", "parent_chembl_id": "string",
        "chembl_pref_name": "string", "max_phase": "Float64", "candidates": "string"},
    "chembl_activities": {
        "activity_id": "Int64", "parent_chembl_id": "string", "molecule_chembl_id": "string",
        "assay_chembl_id": "string", "assay_type": "string", "assay_description": "string",
        "bao_label": "string", "confidence_score": "Int64", "relationship_type": "string",
        "target_chembl_id": "string", "target_name": "string", "target_organism": "string",
        "target_type": "string", "standard_type": "string", "standard_relation": "string",
        "standard_value": "Float64", "standard_units": "string", "pchembl_value": "Float64",
        "data_validity_comment": "string", "potential_duplicate": "boolean",
        "activity_comment": "string", "document_chembl_id": "string", "document_year": "Int64",
        "document_journal": "string", "pubmed_id": "Int64", "src_id": "Int64",
        "raw_line": "Int64", "usable": "boolean"},
    "activity_target_genes": {
        "target_chembl_id": "string", "accession": "string", "gene_symbol": "string",
        "target_organism": "string"},
}

VIEWS = {
    # one row per (compound, target); only activities without a ChEMBL validity flag and not
    # marked as potential duplicates
    "compound_target_activity": """
        SELECT m.compound_key, any_value(m.compound_name) AS compound_name,
               m.parent_chembl_id, a.target_chembl_id, any_value(a.target_name) AS target_name,
               any_value(a.target_organism) AS target_organism,
               any_value(a.target_type) AS target_type,
               count(*) AS n_activities, count(DISTINCT a.assay_chembl_id) AS n_assays,
               count(DISTINCT a.document_chembl_id) AS n_documents,
               round(median(a.pchembl_value), 2) AS median_pchembl,
               min(a.pchembl_value) AS min_pchembl, max(a.pchembl_value) AS max_pchembl,
               string_agg(DISTINCT a.standard_type, ', ') AS standard_types,
               string_agg(DISTINCT a.assay_type, '') AS assay_types,
               max(a.confidence_score) AS max_confidence,
               EXISTS (SELECT 1 FROM chembl_mechanisms me
                       WHERE me.parent_chembl_id = m.parent_chembl_id
                         AND me.target_chembl_id = a.target_chembl_id) AS is_mechanism_target
        FROM compound_activity_molecules m
        JOIN chembl_activities a USING (parent_chembl_id)
        WHERE a.usable
        GROUP BY m.compound_key, m.parent_chembl_id, a.target_chembl_id""",
    # human single-protein targets, direct assay assignment (confidence 9), gene in GenAge/CellAge
    "compound_activity_ageing_genes": """
        WITH a AS (
            SELECT m.compound_key, m.compound_name, m.parent_chembl_id, a.*
            FROM compound_activity_molecules m
            JOIN chembl_activities a USING (parent_chembl_id)
            WHERE a.usable AND a.confidence_score = 9 AND a.target_type = 'SINGLE PROTEIN'),
        g AS (
            SELECT a.compound_key, any_value(a.compound_name) AS compound_name,
                   a.parent_chembl_id, a.target_chembl_id, any_value(a.target_name) AS target_name,
                   tg.gene_symbol, count(*) AS n_activities,
                   count(DISTINCT a.document_chembl_id) AS n_documents,
                   round(median(a.pchembl_value), 2) AS median_pchembl,
                   max(a.pchembl_value) AS max_pchembl
            FROM a JOIN activity_target_genes tg ON tg.target_chembl_id = a.target_chembl_id
            WHERE tg.target_organism = 'Homo sapiens'
            GROUP BY a.compound_key, a.parent_chembl_id, a.target_chembl_id, tg.gene_symbol)
        SELECT g.*, h.genage_id, h.why AS genage_why,
               c.senescence_effects AS cellage_senescence_effects,
               h.genage_id IS NOT NULL AS in_genage_human, c.gene_symbol IS NOT NULL AS in_cellage,
               EXISTS (SELECT 1 FROM chembl_mechanisms me
                       WHERE me.parent_chembl_id = g.parent_chembl_id
                         AND me.target_chembl_id = g.target_chembl_id) AS is_mechanism_target
        FROM g
        LEFT JOIN genage_human h ON h.symbol = g.gene_symbol
        LEFT JOIN (SELECT gene_symbol,
                          string_agg(DISTINCT senescence_effect, '; ') AS senescence_effects
                   FROM cellage GROUP BY gene_symbol) c ON c.gene_symbol = g.gene_symbol
        WHERE h.genage_id IS NOT NULL OR c.gene_symbol IS NOT NULL""",
}


def conform(table: str, df: pd.DataFrame | None) -> pd.DataFrame:
    schema = SCHEMAS[table]
    out = (pd.DataFrame({c: pd.Series(dtype=t) for c, t in schema.items()})
           if df is None or df.empty else df.copy())
    for c, t in schema.items():
        if c not in out:
            out[c] = pd.Series(pd.NA, index=out.index, dtype=t)
        if t in ("Int64", "Float64"):
            out[c] = pd.to_numeric(out[c], errors="coerce")
        out[c] = out[c].astype(t)
    return out[list(schema)]


def resolve(cs: pd.DataFrame, reviews: pd.DataFrame,
            molecules: list[dict[str, Any]]) -> pd.DataFrame:
    """Compound -> ChEMBL parent (see module docstring). ``molecules`` = ChEMBL molecule records
    looked up by the analysis InChIKeys."""
    by_key: dict[str, set[str]] = {}
    info: dict[str, dict] = {}
    for m in molecules:
        k = (m.get("molecule_structures") or {}).get("standard_inchi_key")
        parent = (m.get("molecule_hierarchy") or {}).get("parent_chembl_id") \
            or m["molecule_chembl_id"]
        if k:
            by_key.setdefault(k, set()).add(parent)
        if m["molecule_chembl_id"] == parent:
            info[parent] = {"chembl_pref_name": m.get("pref_name"),
                            "max_phase": m.get("max_phase")}
    same = set(reviews.loc[reviews["conclusion"] == "same_compound_other_representation",
                           "review_id"]) if not reviews.empty else set()
    rows = []
    for r in cs[cs["structure_status"].isin(USABLE)].itertuples():
        ik = r.analysis_inchikey if isinstance(r.analysis_inchikey, str) else None
        parents = sorted(by_key.get(ik, set())) if ik else []
        row = {"compound_key": r.compound_key, "compound_name": r.compound_name,
               "structure_status": r.structure_status, "analysis_inchikey": ik,
               "candidates": json.dumps(parents) if parents else None}
        if len(parents) == 1:
            row |= {"match_method": "analysis_inchikey", "parent_chembl_id": parents[0]}
        elif parents:
            row["match_method"] = "ambiguous"
        elif r.review_id in same and isinstance(r.molecule_chembl_id, str):
            row |= {"match_method": "review_same_compound",
                    "parent_chembl_id": r.molecule_chembl_id}
        elif r.chembl_check == "same_connectivity":
            row |= {"match_method": "stereo_differs",
                    "candidates": json.dumps([r.molecule_chembl_id])}
        else:
            row["match_method"] = "not_in_chembl"
        row |= info.get(row.get("parent_chembl_id"), {})
        rows.append(row)
    return conform("compound_activity_molecules", pd.DataFrame(rows))


def activities(raw: dict[str, list[dict]]) -> pd.DataFrame:
    assays = {a["assay_chembl_id"]: a for a in raw["assays"]}
    ttype = {t["target_chembl_id"]: t.get("target_type") for t in raw["targets"]}
    pmid = {d["document_chembl_id"]: d.get("pubmed_id") for d in raw["documents"]}
    rows = []
    for a in raw["activities"]:
        asy = assays.get(a.get("assay_chembl_id"), {})
        rows.append({
            "activity_id": a["activity_id"], "parent_chembl_id": a.get("parent_molecule_chembl_id"),
            "molecule_chembl_id": a.get("molecule_chembl_id"),
            "assay_chembl_id": a.get("assay_chembl_id"), "assay_type": a.get("assay_type"),
            "assay_description": a.get("assay_description"), "bao_label": a.get("bao_label"),
            "confidence_score": asy.get("confidence_score"),
            "relationship_type": asy.get("relationship_type"),
            "target_chembl_id": a.get("target_chembl_id"),
            "target_name": a.get("target_pref_name"), "target_organism": a.get("target_organism"),
            "target_type": ttype.get(a.get("target_chembl_id")),
            "standard_type": a.get("standard_type"),
            "standard_relation": a.get("standard_relation"),
            "standard_value": a.get("standard_value"), "standard_units": a.get("standard_units"),
            "pchembl_value": a.get("pchembl_value"),
            "data_validity_comment": a.get("data_validity_comment"),
            "potential_duplicate": bool(a["potential_duplicate"])
            if a.get("potential_duplicate") is not None else None,
            "activity_comment": a.get("activity_comment"),
            "document_chembl_id": a.get("document_chembl_id"),
            "document_year": a.get("document_year"),
            "document_journal": a.get("document_journal"),
            "pubmed_id": pmid.get(a.get("document_chembl_id")), "src_id": a.get("src_id"),
            "raw_line": a["_line"]})
    df = conform("chembl_activities", pd.DataFrame(rows))
    if not df.empty:
        df = df.drop_duplicates("activity_id").reset_index(drop=True)
        df["usable"] = (df["pchembl_value"].notna() & df["data_validity_comment"].isna()
                        & ~df["potential_duplicate"].fillna(False).astype(bool))
    return df


def target_genes(raw: dict[str, list[dict]]) -> pd.DataFrame:
    rows = [{"target_chembl_id": t["target_chembl_id"], "accession": c.get("accession"),
             "gene_symbol": s, "target_organism": t.get("organism")}
            for t in raw["targets"] for c in t.get("target_components") or []
            for s in sorted({x["component_synonym"] for x in
                             c.get("target_component_synonyms") or []
                             if x.get("syn_type") == "GENE_SYMBOL"})]
    return conform("activity_target_genes", pd.DataFrame(rows).drop_duplicates()
                   if rows else None)


def _pchembl_from_value(value: float, units: str) -> float | None:
    if units != "nM" or not value or value <= 0:
        return None
    return -math.log10(value * 1e-9)


@dataclass
class Bioactivity:
    tables: dict[str, pd.DataFrame]
    results: list[CheckResult] = field(default_factory=list)
    snapshots: list[dict[str, Any]] = field(default_factory=list)


def checks(mols: pd.DataFrame, acts: pd.DataFrame, manifest: dict,
           mechanisms: pd.DataFrame | None) -> list[CheckResult]:
    res = []
    nf = manifest.get("n_failed_requests", 0)
    res.append(CheckResult("bioactivity.requests", "warning", nf == 0,
                           "every ChEMBL request succeeded" if nf == 0 else
                           f"{nf} ChEMBL request(s) failed - re-run fetch-bioactivity", nf))
    used = mols[mols["match_method"].isin(USED)]
    queried = set(manifest.get("queried_parents", []))
    missing = sorted(set(used["parent_chembl_id"]) - queried) if queried else []
    res.append(CheckResult(
        "bioactivity.queried", "warning", not missing,
        "activities were fetched for every resolved ChEMBL parent" if not missing else
        f"{len(missing)} resolved parents were not queried (structure reviews changed after "
        f"the fetch; re-run fetch-bioactivity): {', '.join(missing[:10])}", len(missing)))
    mm = mols["match_method"].value_counts().to_dict()
    with_act = acts.loc[acts["usable"].fillna(False).astype(bool), "parent_chembl_id"]
    n_comp = int(used["parent_chembl_id"].isin(set(with_act)).sum())
    res.append(CheckResult(
        "bioactivity.coverage", "info", True,
        f"{len(mols)} usable analysis structures: " + ", ".join(f"{k} {v}" for k, v in
                                                              sorted(mm.items()))
        + f"; {n_comp} compounds have >= 1 pChEMBL activity; {len(acts)} activities "
        f"({int(acts['usable'].sum()) if len(acts) else 0} without validity flag / duplicate "
        f"mark) on {acts['target_chembl_id'].nunique()} targets from "
        f"{acts['document_chembl_id'].nunique()} documents"))
    # ChEMBL's pchembl_value must equal -log10(molar) of the standard value (parsing check)
    t = acts[(acts["standard_units"] == "nM") & (acts["standard_relation"] == "=")
             & acts["standard_value"].notna() & acts["pchembl_value"].notna()]
    if len(t):
        calc = np.array([_pchembl_from_value(float(v), "nM") or np.nan
                         for v in t["standard_value"]])
        bad = t[np.abs(calc - t["pchembl_value"].astype(float).to_numpy()) > 0.011]
        res.append(CheckResult(
            "bioactivity.pchembl", "warning", bad.empty,
            f"pChEMBL = -log10(standard value in M) for all {len(t)} '=' nM activities"
            if bad.empty else f"{len(bad)}/{len(t)} activities whose pChEMBL does not match "
            "-log10 of the standard value: activity_id "
            + ", ".join(map(str, bad["activity_id"].head(10))), len(bad)))
    if mechanisms is not None and not mechanisms.empty and len(acts):
        pairs = (used[["compound_key", "parent_chembl_id"]]
                 .merge(mechanisms[["parent_chembl_id", "target_chembl_id"]].dropna())
                 .drop_duplicates())
        ua = acts[acts["usable"]].groupby(["parent_chembl_id", "target_chembl_id"])[
            "pchembl_value"].median().rename("median").reset_index()
        hit = pairs.merge(ua, how="left")
        n_hit = int(hit["median"].notna().sum())
        res.append(CheckResult(
            "bioactivity.mechanism_targets", "info", True,
            f"{n_hit}/{len(hit)} curated (compound, mechanism target) pairs also have a pChEMBL "
            "measurement on that target"
            + (f" (median pChEMBL {hit['median'].median():.1f})" if n_hit else "")
            + "; the rest are curated from labels / reviews without a deposited potency"))
    return res


def mechanism_identity_check(cs: pd.DataFrame, ann_tables: dict) -> CheckResult:
    """Curated mechanisms are linked through DrugAge's PubChem record (phase 2). Flag compounds
    whose structure review excluded that structure: the mechanism belongs to a molecule whose
    identity with the tested substance is uncertain."""
    cc, me = ann_tables.get("compound_chembl"), ann_tables.get("chembl_mechanisms")
    if cc is None or me is None or cc.empty or me.empty or cs.empty:
        return CheckResult("annotations.mechanism_structure", "info", True,
                           "no curated mechanisms to compare with structure reviews")
    with_mech = set(cc.merge(me[["parent_chembl_id"]].drop_duplicates())["compound_key"])
    bad = cs[cs["compound_key"].isin(with_mech)
             & (cs["structure_status"] == "excluded_by_review")]
    return CheckResult(
        "annotations.mechanism_structure", "info", True,
        f"{len(with_mech)} compounds have curated mechanisms; "
        + (f"{len(bad)} of them have a structure excluded by review (identity uncertain, see "
           "column analysis_structure_status): " + ", ".join(sorted(bad["compound_name"]))
           if len(bad) else "none has a structure excluded by review"), len(bad))


def load(struct_tables: dict[str, pd.DataFrame], struct_snapshots: list[dict],
         ann_tables: dict[str, pd.DataFrame] | None = None) -> Bioactivity:
    from longevity_lab.annotations import _pick
    from longevity_lab.sources import pubchem_structure

    empty = Bioactivity({t: conform(t, None) for t in SCHEMAS})
    cs = struct_tables.get("compound_structures")
    if cs is None or cs.empty:
        return empty
    res: list[CheckResult] = []
    ps_id = next((s["snapshot_id"] for s in struct_snapshots
                  if s["source"] == pubchem_structure.SOURCE), None)
    d = _pick(chembl_activity.SOURCE, pubchem_structure.SOURCE, ps_id, res) if ps_id else None
    if d is None:
        empty.results = [CheckResult("bioactivity.snapshot", "info", True,
                                     "ChEMBL bioactivity not fetched "
                                     "(run `longevity-lab fetch-bioactivity`)")]
        return empty
    m = read_manifest(d)
    problems = verify_checksums(d, m)
    res.append(CheckResult("chembl_activity.checksums", "error", not problems,
                           "chembl_activity raw files match SHA-256" if not problems
                           else "; ".join(problems)))
    raw = chembl_activity.read(d)
    mols = resolve(cs, struct_tables.get("structure_reviews", pd.DataFrame()), raw["molecules"])
    cm = (ann_tables or {}).get("chembl_molecules")
    if cm is not None and not cm.empty:  # names of review-accepted parents (phase-2 records)
        ref = cm.drop_duplicates("molecule_chembl_id").set_index("molecule_chembl_id")
        miss = mols["chembl_pref_name"].isna() & mols["parent_chembl_id"].isin(ref.index)
        ids = mols.loc[miss, "parent_chembl_id"]
        mols.loc[miss, "chembl_pref_name"] = ref.loc[ids, "chembl_pref_name"].to_numpy()
        mols.loc[miss, "max_phase"] = ref.loc[ids, "max_phase"].to_numpy()
    acts = activities(raw)
    tables = {"compound_activity_molecules": mols, "chembl_activities": acts,
              "activity_target_genes": target_genes(raw)}
    mech = (ann_tables or {}).get("chembl_mechanisms")
    res += checks(mols, acts, m, mech)
    res.append(mechanism_identity_check(cs, ann_tables or {}))
    snap = {"source": chembl_activity.SOURCE, "snapshot_id": d.name,
            "manifest_json": json.dumps(m, ensure_ascii=False)}
    return Bioactivity(tables, res, [snap])


def fetch_inputs(struct_tables: dict[str, pd.DataFrame]) -> tuple[list[str], list[str]]:
    """InChIKeys of usable analysis structures + ChEMBL parents accepted by review."""
    cs = struct_tables["compound_structures"]
    use = cs[cs["structure_status"].isin(USABLE)]
    rv = struct_tables.get("structure_reviews", pd.DataFrame())
    same = set(rv.loc[rv["conclusion"] == "same_compound_other_representation", "review_id"]) \
        if not rv.empty else set()
    extra = use.loc[use["review_id"].isin(same), "molecule_chembl_id"].dropna()
    return sorted(use["analysis_inchikey"].dropna().unique()), sorted(set(extra))

