"""Read-only queries used by the workbench and notebooks. All user input is parameterised."""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import duckdb
import pandas as pd

from longevity_lab import config
from longevity_lab.clean import normalize_name


def connect(db_path: Path | None = None) -> duckdb.DuckDBPyConnection:
    path = db_path or config.db_path()
    if not path.is_file():
        raise FileNotFoundError(f"Database not found at {path}. Run `longevity-lab build` first.")
    return duckdb.connect(str(path), read_only=True)


def species_counts(con) -> pd.DataFrame:
    return con.execute("""
        SELECT species, count(*) AS n_records, count(DISTINCT compound_key) AS n_compounds,
               count(DISTINCT pubmed_id) AS n_publications
        FROM drugage GROUP BY species ORDER BY n_records DESC, species
    """).df()


def _filters(
    text: str | None, species: Sequence[str] | None, significance: Sequence[str] | None,
    itp_only: bool,
) -> tuple[str, list[Any]]:
    where, params = ["TRUE"], []
    if text and text.strip():
        where.append("contains(d.compound_key, ?)")
        params.append(normalize_name(text))
    if species:
        where.append(f"d.species IN ({','.join('?' * len(species))})")
        params.extend(species)
    if significance:
        where.append(f"d.avg_lifespan_significance IN ({','.join('?' * len(significance))})")
        params.extend(significance)
    if itp_only:
        where.append("d.is_itp")
    return " AND ".join(where), params


def search_records(
    con, text: str | None = None, species: Sequence[str] | None = None,
    significance: Sequence[str] | None = None, itp_only: bool = False, limit: int = 5000,
) -> pd.DataFrame:
    where, params = _filters(text, species, significance, itp_only)
    return con.execute(f"""
        SELECT d.record_id, d.drugage_id, d.compound_name, d.species, d.strain, d.gender,
               d.dosage,
               d.age_at_initiation, d.treatment_duration,
               d.avg_lifespan_change_pct, d.avg_lifespan_significance,
               d.max_lifespan_change_pct, d.max_lifespan_significance,
               d.weight_change_pct, d.weight_change_significance, d.is_itp,
               d.control_average, d.pvalue, d.notes,
               d.pubmed_id, d.pubmed_url, p.title AS paper_title, p.pub_year, p.journal
        FROM drugage d LEFT JOIN pubmed_articles p USING (pubmed_id)
        WHERE {where}
        ORDER BY d.compound_key, d.species, d.record_id
        LIMIT {int(limit)}
    """, params).df()


def compound_summary(
    con, text: str | None = None, species: Sequence[str] | None = None,
    significance: Sequence[str] | None = None, itp_only: bool = False,
) -> pd.DataFrame:
    """Descriptive per-(compound, species) summary. Not a meta-analysis: entries differ in dose,
    strain, sex and protocol and are not independent."""
    where, params = _filters(text, species, significance, itp_only)
    return con.execute(f"""
        SELECT any_value(d.compound_name) AS compound_name, d.species,
               count(*) AS n_records,
               count(DISTINCT d.pubmed_id) AS n_publications,
               count(d.avg_lifespan_change_pct) AS n_with_avg_value,
               median(d.avg_lifespan_change_pct) AS median_avg_change_pct,
               min(d.avg_lifespan_change_pct) AS min_avg_change_pct,
               max(d.avg_lifespan_change_pct) AS max_avg_change_pct,
               count(*) FILTER (WHERE d.avg_lifespan_significance = 'significant'
                                AND d.avg_lifespan_change_pct > 0) AS n_sig_increase,
               count(*) FILTER (WHERE d.avg_lifespan_significance = 'significant'
                                AND d.avg_lifespan_change_pct < 0) AS n_sig_decrease,
               bool_or(d.is_itp) AS any_itp
        FROM drugage d WHERE {where}
        GROUP BY d.compound_key, d.species
        ORDER BY n_records DESC, compound_name, d.species
    """, params).df()


def top_compounds(con, species: Sequence[str] | None = None, n: int = 20) -> pd.DataFrame:
    where, params = _filters(None, species, None, False)
    return con.execute(f"""
        SELECT any_value(compound_name) AS compound_name, count(*) AS n_records,
               count(DISTINCT pubmed_id) AS n_publications,
               count(DISTINCT species) AS n_species
        FROM drugage d WHERE {where}
        GROUP BY compound_key ORDER BY n_publications DESC, n_records DESC, compound_name
        LIMIT {int(n)}
    """, params).df()


def publications(
    con, text: str | None = None, species: Sequence[str] | None = None,
    significance: Sequence[str] | None = None, itp_only: bool = False,
) -> pd.DataFrame:
    where, params = _filters(text, species, significance, itp_only)
    return con.execute(f"""
        SELECT d.pubmed_id, any_value(d.pubmed_url) AS pubmed_url,
               any_value(p.title) AS title, any_value(p.first_author) AS first_author,
               any_value(p.journal) AS journal, any_value(p.pub_year) AS pub_year,
               any_value(p.doi) AS doi,
               count(*) AS n_records,
               string_agg(DISTINCT d.compound_name, '; ' ORDER BY d.compound_name) AS compounds,
               string_agg(DISTINCT d.species, '; ' ORDER BY d.species) AS species
        FROM drugage d LEFT JOIN pubmed_articles p USING (pubmed_id)
        WHERE {where}
        GROUP BY d.pubmed_id ORDER BY pub_year DESC NULLS LAST, d.pubmed_id
    """, params).df()


def validation_results(con) -> pd.DataFrame:
    df = con.execute("SELECT * FROM validation_results").df()
    df["example_record_ids"] = df["example_record_ids"].map(json.loads)
    return df


def snapshots(con) -> list[dict[str, Any]]:
    sql = "SELECT source, snapshot_id, manifest_json FROM dataset_snapshots ORDER BY source"
    rows = con.execute(sql).fetchall()
    return [{"source": s, "snapshot_id": i, "manifest": json.loads(m)} for s, i, m in rows]


def build_info(con) -> dict[str, Any]:
    df = con.execute("SELECT * FROM build_info").df()
    return df.iloc[0].to_dict()


# ------------------------------------------------------------------ phase 2: mechanisms ------
def annotation_coverage(con) -> dict[str, int]:
    row = con.execute("""
        SELECT (SELECT count(DISTINCT compound_key) FROM drugage),
               (SELECT count(*) FROM compound_identifiers),
               (SELECT count(*) FROM compound_identifiers WHERE match_status = 'unique'),
               (SELECT count(DISTINCT compound_key) FROM compound_chembl),
               (SELECT count(DISTINCT compound_key) FROM compound_mechanisms),
               (SELECT count(DISTINCT target_chembl_id) FROM compound_mechanisms),
               (SELECT count(DISTINCT compound_key) FROM compound_pathways),
               (SELECT count(DISTINCT reactome_id) FROM compound_pathways)
    """).fetchone()
    keys = ["compounds", "queried", "pubchem_unique", "in_chembl", "with_mechanism",
            "targets", "with_pathway", "pathways"]
    return dict(zip(keys, row, strict=True))


def compound_identity(con, compound_name: str) -> dict | None:
    df = con.execute("""
        SELECT ci.*, cc.molecule_chembl_id, cc.parent_chembl_id, cc.match_method,
               cc.pubchem_structure_mismatch, cm.chembl_pref_name, cm.max_phase
        FROM compound_identifiers ci
        LEFT JOIN compound_chembl cc USING (compound_key)
        LEFT JOIN (SELECT * FROM chembl_molecules
                   QUALIFY row_number() OVER (PARTITION BY molecule_chembl_id) = 1) cm
               ON cm.molecule_chembl_id = cc.parent_chembl_id
        WHERE ci.compound_key = ?
        LIMIT 1""", [normalize_name(compound_name)]).df()
    return None if df.empty else df.iloc[0].to_dict()


def compound_mechanisms(con, compound_name: str) -> pd.DataFrame:
    df = con.execute("""
        SELECT m.mechanism_of_action, m.action_type, m.target_name, m.target_type,
               m.target_organism, m.direct_interaction, m.target_chembl_id,
               string_agg(DISTINCT tc.accession, ', ' ORDER BY tc.accession) AS uniprot,
               any_value(m.mechanism_refs) AS mechanism_refs
        FROM compound_mechanisms m
        LEFT JOIN target_components tc USING (target_chembl_id)
        WHERE m.compound_key = ?
        GROUP BY ALL ORDER BY m.target_name""", [normalize_name(compound_name)]).df()
    df["target_name"] = df["target_name"].fillna("（无特定靶点）")
    df["references"] = df["mechanism_refs"].map(
        lambda s: "; ".join(f"{r['type']}: {r['id']}" for r in json.loads(s)) if s else None)
    df["chembl_target_url"] = ("https://www.ebi.ac.uk/chembl/explore/target/"
                               + df["target_chembl_id"])  # NULL when there is no target
    return df.drop(columns="mechanism_refs")


def compound_pathways(con, compound_name: str) -> pd.DataFrame:
    return con.execute("""
        SELECT pathway_name, top_level_pathways, reactome_id, reactome_url,
               string_agg(DISTINCT accession, ', ' ORDER BY accession) AS via_proteins,
               string_agg(DISTINCT target_name, '; ' ORDER BY target_name) AS via_targets
        FROM compound_pathways WHERE compound_key = ?
        GROUP BY ALL ORDER BY top_level_pathways, pathway_name""",
                       [normalize_name(compound_name)]).df()


def _outcome_cte(species: Sequence[str] | None) -> tuple[str, list[Any]]:
    """Per compound: DrugAge outcome counts (optionally restricted to species)."""
    where, params = _filters(None, species, None, False)
    return f"""outcome AS (
        SELECT d.compound_key,
               count(*) AS n_records,
               bool_or(d.avg_lifespan_significance = 'significant'
                       AND d.avg_lifespan_change_pct > 0) AS any_sig_increase,
               bool_or(d.avg_lifespan_significance = 'significant'
                       AND d.avg_lifespan_change_pct < 0) AS any_sig_decrease
        FROM drugage d WHERE {where} GROUP BY d.compound_key)""", params


def target_overview(con, species: Sequence[str] | None = None) -> pd.DataFrame:
    """Statistical association, not causation: targets of DrugAge compounds (curated ChEMBL
    mechanisms), with how many of those compounds have >= 1 significant lifespan change."""
    cte, params = _outcome_cte(species)
    return con.execute(f"""
        WITH {cte}, ct AS (SELECT DISTINCT compound_key, target_chembl_id, target_name,
                                    target_type, target_organism FROM compound_mechanisms
                           WHERE target_chembl_id IS NOT NULL)
        SELECT ct.target_name, ct.target_type, ct.target_organism, ct.target_chembl_id,
               count(*) AS n_compounds,
               count(*) FILTER (WHERE o.any_sig_increase) AS n_compounds_sig_increase,
               count(*) FILTER (WHERE o.any_sig_decrease) AS n_compounds_sig_decrease,
               sum(o.n_records) AS n_records,
               string_agg(any_value_name, '; ' ORDER BY any_value_name) AS compounds
        FROM ct JOIN outcome o USING (compound_key)
        JOIN (SELECT compound_key, any_value(compound_name) AS any_value_name FROM drugage
              GROUP BY compound_key) n USING (compound_key)
        GROUP BY ALL ORDER BY n_compounds DESC, n_compounds_sig_increase DESC, target_name
    """, params).df()


def pathway_overview(con, species: Sequence[str] | None = None) -> pd.DataFrame:
    cte, params = _outcome_cte(species)
    return con.execute(f"""
        WITH {cte}, cp AS (SELECT DISTINCT compound_key, reactome_id, pathway_name,
                                    top_level_pathways FROM compound_pathways)
        SELECT cp.pathway_name, cp.top_level_pathways, cp.reactome_id,
               count(*) AS n_compounds,
               count(*) FILTER (WHERE o.any_sig_increase) AS n_compounds_sig_increase,
               count(*) FILTER (WHERE o.any_sig_decrease) AS n_compounds_sig_decrease
        FROM cp JOIN outcome o USING (compound_key)
        GROUP BY ALL ORDER BY n_compounds DESC, n_compounds_sig_increase DESC, pathway_name
    """, params).df()


def targetless_mechanisms(con) -> pd.DataFrame:
    """Curated mechanisms without a molecular target (e.g. 'Supplement', 'Unknown')."""
    return con.execute("""
        SELECT mechanism_of_action, count(DISTINCT compound_key) AS n_compounds,
               string_agg(DISTINCT n.compound_name, '; ' ORDER BY n.compound_name) AS compounds
        FROM compound_mechanisms m
        JOIN (SELECT compound_key, any_value(compound_name) AS compound_name FROM drugage
              GROUP BY compound_key) n USING (compound_key)
        WHERE target_chembl_id IS NULL
        GROUP BY mechanism_of_action ORDER BY n_compounds DESC, mechanism_of_action""").df()


def release_diff(con) -> pd.DataFrame:
    df = con.execute("""
        SELECT change_type, side, record_id, drugage_id, compound_name, species, pubmed_id,
               strain, dosage, gender, avg_lifespan_change_percent, avg_lifespan_significance,
               max_lifespan_change_percent, ITP
        FROM drugage_release_diff
        ORDER BY compound_name, species, pubmed_id, side, record_id""").df()
    df["group_key"] = df["compound_name"] + "|" + df["species"] + "|" + df["pubmed_id"]
    return df


# ---------------------------------------------------------------- ITP (phase 3) -------------
def itp_available(con) -> bool:
    return con.execute("SELECT count(*) FROM itp_mice").fetchone()[0] > 0


def itp_cohorts(con) -> pd.DataFrame:
    return con.execute("""
        SELECT cohort, count(*) AS n_mice, count(DISTINCT group_code) AS n_groups,
               sum(event) AS n_died, count(*) - sum(event) AS n_removed
        FROM itp_mice GROUP BY cohort ORDER BY cohort""").df()


def itp_groups(con, cohort: str) -> pd.DataFrame:
    """Groups of one cohort with the matching rows of the MPD treatment table (exact code,
    code + dose suffix such as Res_hi -> Res, see validate.match_treatment; or a reviewed alias
    from ``curation_aliases``, e.g. C2014 TM -> TM5441)."""
    return con.execute("""
        WITH g AS (
            SELECT group_code, any_value(treatment_match) AS treatment_match,
                   count(*) AS n_mice, string_agg(DISTINCT dose_raw, ' | ') AS dose_in_file,
                   string_agg(DISTINCT age_initiation_raw, ' | ') AS age_initiation_in_file
            FROM itp_mice WHERE cohort = ? GROUP BY group_code)
        SELECT g.*, coalesce(t.compound_name, a.compound_name) AS compound_name,
               t.dose_text, t.age_at_initiation_text, t.ref_numbers,
               a.alias_id, a.mpd_group_code AS alias_mpd_group_code, a.reviewer AS alias_reviewer,
               a.note AS alias_note
        FROM g
        LEFT JOIN curation_aliases a
          ON g.treatment_match = 'alias' AND a.cohort = ? AND a.file_group_code = g.group_code
        LEFT JOIN itp_treatments t
          ON t.cohort = ? AND (t.group_code = g.group_code
              OR (g.treatment_match = 'dose_suffix'
                  AND starts_with(g.group_code, t.group_code || '_'))
              OR (g.treatment_match = 'alias' AND t.group_code = a.mpd_group_code))
        ORDER BY g.group_code <> 'Control', g.group_code""", [cohort, cohort, cohort]).df()


def itp_mice(con, cohort: str, groups: Sequence[str], sex: str | None = None,
             site: str | None = None) -> pd.DataFrame:
    sql = """SELECT record_id, source_file, source_row, cohort, site, sex, mouse_id, group_code,
                    dose_raw, age_initiation_raw, status, age_days, event, file_note
             FROM itp_mice WHERE cohort = ? AND list_contains(?, group_code)"""
    params: list[Any] = [cohort, list(groups)]
    if sex:
        sql += " AND sex = ?"
        params.append(sex)
    if site:
        sql += " AND site = ?"
        params.append(site)
    return con.execute(sql + " ORDER BY record_id", params).df()


def itp_references(con, ref_numbers: Sequence[int]) -> pd.DataFrame:
    return con.execute("""SELECT ref_number, citation, pubmed_id FROM itp_references
                          WHERE list_contains(?, ref_number) ORDER BY ref_number""",
                       [list(ref_numbers)]).df()


def itp_reproduction(con, reference: str) -> pd.DataFrame:
    return con.execute("SELECT * FROM itp_reproduction WHERE reference = ? ORDER BY sex DESC",
                       [reference]).df()


def itp_files(con) -> pd.DataFrame:
    return con.execute("SELECT * FROM itp_files ORDER BY source_file").df()


def drugage_itp_crosscheck(con, checks: Sequence[str] | None = None) -> pd.DataFrame:
    sql = "SELECT * FROM drugage_itp_crosscheck"
    params: list[Any] = []
    if checks:
        sql += " WHERE list_contains(?, avg_check) OR list_contains(?, match_status)"
        params += [list(checks), list(checks)]
    return con.execute(sql + " ORDER BY record_id", params).df()


def curation_reviews(con) -> pd.DataFrame:
    return con.execute("SELECT * FROM curation_reviews ORDER BY review_id").df()


def curation_evidence(con, item_id: str | None = None) -> pd.DataFrame:
    sql, params = "SELECT * FROM curation_evidence", []
    if item_id:
        sql += " WHERE item_id = ?"
        params.append(item_id)
    return con.execute(sql + " ORDER BY item_id, evidence_no", params).df()


def curation_aliases(con) -> pd.DataFrame:
    return con.execute("SELECT * FROM curation_aliases ORDER BY alias_id, file_group_code").df()


def compound_structures(con) -> pd.DataFrame:
    return con.execute("SELECT * FROM compound_structures ORDER BY compound_name").df()


def structure_reviews(con) -> pd.DataFrame:
    return con.execute("SELECT * FROM structure_reviews ORDER BY review_id").df()


def structure_review_evidence(con, review_id: str | None = None) -> pd.DataFrame:
    sql, params = "SELECT * FROM structure_review_evidence", []
    if review_id:
        sql += " WHERE review_id = ?"
        params.append(review_id)
    return con.execute(sql + " ORDER BY review_id, evidence_no", params).df()


def hagr_available(con) -> bool:
    return con.execute("SELECT count(*) FROM genage_human").fetchone()[0] > 0


def compound_ageing_genes(con, only_listed: bool = True) -> pd.DataFrame:
    """Compound -> curated human target gene, with GenAge human / CellAge annotations."""
    sql = "SELECT * FROM compound_ageing_genes"
    if only_listed:
        sql += " WHERE in_genage_human OR in_cellage"
    return con.execute(sql + " ORDER BY gene_symbol, pubchem_title").df()


def ageing_gene_summary(con) -> pd.DataFrame:
    """One row per human target gene listed in GenAge human or CellAge."""
    return con.execute("""
        SELECT gene_symbol, any_value(genage_why) AS genage_why,
               any_value(cellage_senescence_effects) AS cellage_senescence_effects,
               count(DISTINCT compound_key) AS n_compounds,
               string_agg(DISTINCT pubchem_title, '; ' ORDER BY pubchem_title) AS compounds,
               string_agg(DISTINCT action_type, '; ' ORDER BY action_type) AS action_types
        FROM compound_ageing_genes WHERE in_genage_human OR in_cellage
        GROUP BY gene_symbol ORDER BY n_compounds DESC, gene_symbol""").df()


def genage_human(con, symbol: str | None = None) -> pd.DataFrame:
    sql, params = "SELECT * FROM genage_human", []
    if symbol:
        sql += " WHERE symbol = ?"
        params.append(symbol)
    return con.execute(sql + " ORDER BY symbol", params).df()


def cellage(con, symbol: str | None = None) -> pd.DataFrame:
    sql, params = "SELECT * FROM cellage", []
    if symbol:
        sql += " WHERE gene_symbol = ?"
        params.append(symbol)
    return con.execute(sql + " ORDER BY gene_symbol, source_row", params).df()


def drugage_species_longevity(con) -> pd.DataFrame:
    return con.execute("SELECT * FROM drugage_species_longevity ORDER BY n_records DESC").df()


def compound_model_ageing_genes(con, tested_only: bool = False) -> pd.DataFrame:
    """Compound -> human target -> predicted ortholog -> GenAge model-organism gene."""
    sql = "SELECT * FROM compound_model_ageing_genes"
    if tested_only:
        sql += " WHERE n_drugage_records_in_species > 0"
    return con.execute(sql + " ORDER BY pubchem_title, human_gene, ortholog_species").df()


def compound_descriptors(con) -> pd.DataFrame:
    return con.execute("SELECT * FROM compound_descriptors ORDER BY compound_name").df()


def similar_compounds(con, compound_name: str) -> pd.DataFrame:
    """Nearest structural neighbours, with each neighbour's DrugAge record count."""
    return con.execute("""
        SELECT s.rank, s.neighbour_name, round(s.tanimoto, 3) AS tanimoto, s.same_scaffold,
               (SELECT count(*) FROM drugage d WHERE d.compound_key = s.neighbour_key)
                   AS n_drugage_records
        FROM compound_similarity s WHERE s.compound_name = ? ORDER BY s.rank""",
                       [compound_name]).df()


def chemical_space(con) -> pd.DataFrame:
    return con.execute("""SELECT c.*, d.mol_wt, d.clogp, d.tpsa, d.murcko_scaffold
                          FROM chemical_space c JOIN compound_descriptors d USING (compound_key)
                          ORDER BY compound_name""").df()


# ---------------------------------------------------------------- phase 6

def compound_activity(con, compound_name: str, min_pchembl: float = 0.0) -> pd.DataFrame:
    """Measured potency per target for one compound (ChEMBL pChEMBL; 6 = 1 uM, 9 = 1 nM)."""
    return con.execute("""
        SELECT target_name, target_organism, target_type, median_pchembl, min_pchembl,
               max_pchembl, n_activities, n_assays, n_documents, standard_types, assay_types,
               max_confidence, is_mechanism_target, target_chembl_id, parent_chembl_id
        FROM compound_target_activity
        WHERE compound_name = ? AND median_pchembl >= ?
        ORDER BY median_pchembl DESC, n_documents DESC""", [compound_name, min_pchembl]).df()


def activity_records(con, compound_name: str, target_chembl_id: str) -> pd.DataFrame:
    """The individual ChEMBL activities behind one (compound, target) summary."""
    return con.execute("""
        SELECT a.activity_id, a.standard_type, a.standard_relation, a.standard_value,
               a.standard_units, a.pchembl_value, a.assay_type, a.confidence_score,
               a.assay_description, a.document_chembl_id, a.pubmed_id, a.document_year,
               a.data_validity_comment, a.usable, a.raw_line
        FROM chembl_activities a
        JOIN compound_activity_molecules m USING (parent_chembl_id)
        WHERE m.compound_name = ? AND a.target_chembl_id = ?
        ORDER BY a.pchembl_value DESC""", [compound_name, target_chembl_id]).df()


def activity_ageing_genes(con, min_pchembl: float = 6.0) -> pd.DataFrame:
    return con.execute("""
        SELECT compound_name, gene_symbol, target_name, median_pchembl, n_activities,
               n_documents, in_genage_human, genage_why, in_cellage, cellage_senescence_effects,
               is_mechanism_target
        FROM compound_activity_ageing_genes WHERE median_pchembl >= ?
        ORDER BY gene_symbol, median_pchembl DESC""", [min_pchembl]).df()


def activity_coverage(con) -> pd.DataFrame:
    return con.execute("""SELECT match_method, count(*) AS n_compounds
                          FROM compound_activity_molecules GROUP BY 1 ORDER BY 2 DESC""").df()


def analogue_queries(con) -> pd.DataFrame:
    return con.execute("""SELECT compound_name, n_papers_increase, n_papers_decrease,
                                 n_papers_total, species, n_hits, found_itself,
                                 search_smiles_source
                          FROM analogue_queries ORDER BY n_papers_increase DESC,
                                 compound_name""").df()


def compound_analogues(con, compound_name: str, min_tanimoto: float = 0.7,
                       status: str | None = "not_in_drugage") -> pd.DataFrame:
    return con.execute("""
        SELECT rank, chembl_id, chembl_pref_name, max_phase, round(tanimoto, 3) AS tanimoto,
               drugage_status, drugage_match, canonical_smiles
        FROM compound_analogues
        WHERE query_name = ? AND tanimoto >= ? AND (? IS NULL OR drugage_status = ?)
        ORDER BY tanimoto DESC, rank""", [compound_name, min_tanimoto, status, status]).df()


def analogue_candidates(con, min_tanimoto: float = 0.7) -> pd.DataFrame:
    return con.execute("""
        SELECT chembl_id, chembl_pref_name, max_phase, round(best_tanimoto, 3) AS best_tanimoto,
               most_similar_to, n_query_compounds, similar_to, canonical_smiles
        FROM analogue_candidates WHERE best_tanimoto >= ?
        ORDER BY n_query_compounds DESC, best_tanimoto DESC""", [min_tanimoto]).df()
