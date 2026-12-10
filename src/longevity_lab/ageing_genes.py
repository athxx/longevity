"""Build-time loading of HAGR GenAge / CellAge / AnAge and their links to DrugAge (phase 4d).

Tables (always created; empty when ``fetch-hagr`` has not been run):
* ``genage_human``   - candidate human ageing-related genes (GenAge human dataset)
* ``genage_models``  - genes whose manipulation changes lifespan in model organisms
* ``cellage``        - human genes whose manipulation induces / inhibits cellular senescence
* ``anage``          - animal longevity and life-history records
* ``target_component_genes`` - ChEMBL target component -> HGNC gene symbol (ChEMBL's
                       ``GENE_SYMBOL`` synonym), from the saved ChEMBL target responses
Views:
* ``compound_ageing_genes`` - DrugAge compound -> curated ChEMBL mechanism -> **human** target
  gene -> GenAge human / CellAge annotation (exact HGNC symbol match only)
* ``compound_model_ageing_genes`` - DrugAge compound -> human target gene -> Alliance-predicted
  ortholog -> GenAge model-organism gene (with whether the compound was tested in that species)
* ``drugage_species_longevity`` - DrugAge species -> AnAge maximum longevity (exact
  "Genus species" match, case-insensitive)

Evidence level: GenAge / CellAge / AnAge entries are **curated** (HAGR). A compound whose
curated target is a GenAge / CellAge gene is a **statistical association layer at best**: it
says the target is listed as ageing- or senescence-related, not that the compound changes
ageing through it, nor in which direction. GenAge model-organism genes are not linked to
compound targets directly; the link goes through Alliance orthology (``human_orthologs``, a
**computational prediction**) - so ``compound_model_ageing_genes`` is an association built on a
prediction, two steps away from evidence that the compound acts through that gene.

GenAge "why" codes (verbatim from https://genomics.senescence.info/help.html, 2026-12-10) are
in ``WHY_CODES``.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab import config
from longevity_lab.provenance import list_snapshots, read_jsonl, read_manifest, verify_checksums
from longevity_lab.sources import alliance, chembl, hagr
from longevity_lab.validate import CheckResult

HELP_URL = "https://genomics.senescence.info/help.html"
WHY_CODES = {  # GenAge human: "main reason for inclusion in the database" (help.html)
    "human": "Evidence directly linking the gene product to ageing in humans",
    "mammal": "Evidence directly linking the gene product to ageing in a mammalian model "
              "organism",
    "model": "Evidence directly linking the gene product to ageing in a non-mammalian model "
             "organism",
    "cell": "Evidence directly linking the gene product to ageing in a cellular model system",
    "human_link": "Evidence linking the gene or its product to human longevity and/or "
                  "multiple age-related phenotypes",
    "upstream": "Evidence directly linking the gene product to the regulation or control of "
                "genes previously linked to ageing",
    "functional": "Evidence linking the gene product to a pathway or mechanism linked to "
                  "ageing",
    "downstream": "Evidence showing the gene product to act downstream of a pathway, "
                  "mechanism, or other gene product linked to ageing",
    "putative": "Indirect or inconclusive evidence linking the gene product to ageing",
}

LONGEVITY_INFLUENCE = {  # GenAge model organisms, verbatim from help.html (2026-12-10)
    "Pro-Longevity": "genes whose decreased expression (due to knockout, mutations or RNA "
                     "interference) reduces lifespan and/or whose overexpression extends lifespan",
    "Anti-Longevity": "those whose decreased expression extends lifespan and/or whose "
                      "overexpression decreases it",
}

SCHEMAS: dict[str, dict[str, str]] = {
    "genage_human": {
        "source_row": "int64", "genage_id": "Int64", "symbol": "string", "name": "string",
        "entrez_gene_id": "Int64", "uniprot_entry_name": "string", "why": "string",
        "snapshot_id": "string"},
    "genage_models": {
        "source_row": "int64", "genage_id": "Int64", "symbol": "string", "name": "string",
        "organism": "string", "entrez_gene_id": "Int64",
        "avg_lifespan_change_max_obsv_raw": "string", "lifespan_effect": "string",
        "longevity_influence": "string", "snapshot_id": "string"},
    "cellage": {
        "source_row": "int64", "entrez_id": "Int64", "gene_symbol": "string",
        "gene_name": "string", "cancer_cell": "string", "senescence_type": "string",
        "senescence_effect": "string", "reference_pmids": "string", "snapshot_id": "string"},
    "anage": {
        "source_row": "int64", "hagrid": "string", "kingdom": "string", "phylum": "string",
        "class": "string", "order": "string", "family": "string", "genus": "string",
        "species": "string", "species_name": "string", "common_name": "string",
        "female_maturity_days": "Float64", "male_maturity_days": "Float64",
        "adult_weight_g": "Float64", "max_longevity_yrs": "Float64", "source": "string",
        "specimen_origin": "string", "sample_size": "string", "data_quality": "string",
        "imr_per_yr": "Float64", "mrdt_yrs": "Float64", "references": "string",
        "snapshot_id": "string"},
    "target_component_genes": {
        "target_chembl_id": "string", "accession": "string", "gene_symbol": "string",
        "target_organism": "string"},
    "human_orthologs": {
        "source_row": "int64", "human_gene_id": "string", "human_symbol": "string",
        "ortholog_species": "string", "ortholog_gene_id": "string", "ortholog_symbol": "string",
        "algorithms": "string", "algorithms_match": "Int64", "out_of_algorithms": "Int64",
        "is_best_score": "string", "is_best_rev_score": "string", "snapshot_id": "string"},
}

VIEWS = {
    "compound_ageing_genes": """
        WITH t AS (
            SELECT DISTINCT p.compound_key, p.pubchem_title, p.mechanism_of_action,
                   p.action_type, p.target_chembl_id, p.target_name, p.accession,
                   g.gene_symbol
            FROM compound_target_proteins p
            JOIN target_component_genes g
              ON g.target_chembl_id = p.target_chembl_id AND g.accession = p.accession
            WHERE g.target_organism = 'Homo sapiens')
        SELECT t.*, h.genage_id, h.why AS genage_why,
               c.senescence_effects AS cellage_senescence_effects,
               c.senescence_types AS cellage_senescence_types,
               h.genage_id IS NOT NULL AS in_genage_human, c.gene_symbol IS NOT NULL AS in_cellage
        FROM t
        LEFT JOIN genage_human h ON h.symbol = t.gene_symbol
        LEFT JOIN (SELECT gene_symbol,
                          string_agg(DISTINCT senescence_effect, '; ') AS senescence_effects,
                          string_agg(DISTINCT senescence_type, '; ') AS senescence_types
                   FROM cellage GROUP BY gene_symbol) c ON c.gene_symbol = t.gene_symbol""",
    # compound -> human target gene -> predicted ortholog -> GenAge model-organism gene
    "compound_model_ageing_genes": """
        WITH t AS (
            SELECT DISTINCT p.compound_key, p.pubchem_title, p.action_type, g.gene_symbol
            FROM compound_target_proteins p
            JOIN target_component_genes g
              ON g.target_chembl_id = p.target_chembl_id AND g.accession = p.accession
            WHERE g.target_organism = 'Homo sapiens'),
        tested AS (
            SELECT compound_key, lower(trim(species)) AS species_key, count(*) AS n_records
            FROM drugage GROUP BY ALL)
        SELECT t.compound_key, t.pubchem_title, t.action_type, t.gene_symbol AS human_gene,
               o.ortholog_species, o.ortholog_symbol, o.ortholog_gene_id, o.algorithms_match,
               o.out_of_algorithms, o.is_best_score, o.is_best_rev_score,
               m.genage_id, m.longevity_influence, m.lifespan_effect,
               m.avg_lifespan_change_max_obsv_raw,
               coalesce(x.n_records, 0) AS n_drugage_records_in_species
        FROM t
        JOIN human_orthologs o ON o.human_symbol = t.gene_symbol
        JOIN genage_models m ON m.organism = o.ortholog_species AND m.symbol = o.ortholog_symbol
        LEFT JOIN tested x ON x.compound_key = t.compound_key
                          AND x.species_key = lower(o.ortholog_species)""",
    "drugage_species_longevity": """
        SELECT d.species_spellings, d.n_records, d.n_compounds, a.species_name AS anage_species,
               a.hagrid, a.common_name, a.class, a.max_longevity_yrs, a.data_quality,
               a.sample_size, a.specimen_origin
        FROM (SELECT lower(trim(species)) AS species_key,
                     string_agg(DISTINCT species, ' | ' ORDER BY species) AS species_spellings,
                     count(*) AS n_records, count(DISTINCT compound_name) AS n_compounds
              FROM drugage WHERE species IS NOT NULL GROUP BY 1) d
        LEFT JOIN anage a ON lower(a.species_name) = d.species_key""",
}

RENAME = {
    "genage_human": {"GenAge ID": "genage_id", "symbol": "symbol", "name": "name",
                     "entrez gene id": "entrez_gene_id", "uniprot": "uniprot_entry_name",
                     "why": "why"},
    "genage_models": {"GenAge ID": "genage_id", "symbol": "symbol", "name": "name",
                      "organism": "organism", "entrez gene id": "entrez_gene_id",
                      "avg lifespan change (max obsv)": "avg_lifespan_change_max_obsv_raw",
                      "lifespan effect": "lifespan_effect",
                      "longevity influence": "longevity_influence"},
    "cellage": {"Entrez ID": "entrez_id", "Gene symbol": "gene_symbol",
                "Gene name": "gene_name", "Cancer Cell": "cancer_cell",
                "Type of senescence": "senescence_type",
                "Senescence Effect": "senescence_effect", "Reference": "reference_pmids"},
    "anage": {"HAGRID": "hagrid", "Kingdom": "kingdom", "Phylum": "phylum", "Class": "class",
              "Order": "order", "Family": "family", "Genus": "genus", "Species": "species",
              "Common name": "common_name", "Female maturity (days)": "female_maturity_days",
              "Male maturity (days)": "male_maturity_days", "Adult weight (g)": "adult_weight_g",
              "Maximum longevity (yrs)": "max_longevity_yrs", "Source": "source",
              "Specimen origin": "specimen_origin", "Sample size": "sample_size",
              "Data quality": "data_quality", "IMR (per yr)": "imr_per_yr",
              "MRDT (yrs)": "mrdt_yrs", "References": "references"},
}
NUMERIC = {"genage_id", "entrez_gene_id", "entrez_id", "female_maturity_days",
           "male_maturity_days", "adult_weight_g", "max_longevity_yrs", "imr_per_yr",
           "mrdt_yrs"}


def conform(table: str, df: pd.DataFrame | None) -> pd.DataFrame:
    schema = SCHEMAS[table]
    out = (pd.DataFrame({c: pd.Series(dtype=t) for c, t in schema.items()})
           if df is None or df.empty else df.copy())
    for c, t in schema.items():
        if c not in out:
            out[c] = pd.Series(pd.NA, index=out.index, dtype=t)
        out[c] = out[c].astype(t)
    return out[list(schema)]


def clean(key: str, raw: pd.DataFrame, snapshot_id: str) -> tuple[pd.DataFrame, int]:
    """Rename + type. Text is kept verbatim (empty string -> NULL); numbers are parsed only
    when the whole cell is a number. Returns (table, number of non-numeric cells in numeric
    columns - those become NULL and are reported)."""
    df = raw.rename(columns=RENAME[key])[["source_row", *RENAME[key].values()]].copy()
    bad = 0
    for c in df.columns:
        if c == "source_row":
            continue
        df[c] = df[c].replace("", pd.NA)
        if c in NUMERIC:
            num = pd.to_numeric(df[c], errors="coerce")
            bad += int((df[c].notna() & num.isna()).sum())
            df[c] = num
    if key == "anage":
        df["species_name"] = (df["genus"].fillna("") + " " + df["species"].fillna("")).str.strip()
    df["snapshot_id"] = snapshot_id
    return df, bad


def target_genes(chembl_snapshot: Path | None) -> pd.DataFrame:
    """ChEMBL target component -> gene symbol (syn_type GENE_SYMBOL), from targets.jsonl."""
    p = chembl_snapshot / "targets.jsonl" if chembl_snapshot else None
    rows = [{"target_chembl_id": t["target_chembl_id"], "accession": comp.get("accession"),
             "gene_symbol": s, "target_organism": t.get("organism")}
            for t in (chembl._items(read_jsonl(p), "targets") if p and p.is_file() else [])
            for comp in t.get("target_components") or []
            for s in sorted({x["component_synonym"] for x in
                             comp.get("target_component_synonyms") or []
                             if x.get("syn_type") == "GENE_SYMBOL"})]
    return pd.DataFrame(rows).drop_duplicates() if rows else pd.DataFrame()


@dataclass
class AgeingGenes:
    tables: dict[str, pd.DataFrame]
    snapshots: list[dict[str, Any]] = field(default_factory=list)
    results: list[CheckResult] = field(default_factory=list)


def load(ann_snapshots: list[dict], drugage_species: pd.Series | None = None) -> AgeingGenes:
    res: list[CheckResult] = []
    ch_id = next((s["snapshot_id"] for s in ann_snapshots if s["source"] == "chembl"), None)
    tg = target_genes(config.raw_dir("chembl") / ch_id if ch_id else None)
    tables = {t: conform(t, None) for t in SCHEMAS}
    tables["target_component_genes"] = conform("target_component_genes", tg)
    used: list[dict[str, Any]] = []
    al = list_snapshots(config.raw_dir(alliance.SOURCE))
    if al:
        am = read_manifest(al[-1])
        bad = verify_checksums(al[-1], am)
        res.append(CheckResult("alliance.checksums", "error", not bad,
                               "Alliance orthology file matches its recorded SHA-256" if not bad
                               else "; ".join(bad)))
        try:
            orth = alliance.read_human_pairs(al[-1]).assign(snapshot_id=al[-1].name)
            tables["human_orthologs"] = conform("human_orthologs", orth)
            h = am.get("file_header", {})
            res.append(CheckResult(
                "alliance.orthologs", "info", True,
                f"{len(orth)} human -> model-organism ortholog pairs (Alliance "
                f"{h.get('Alliance Database Version')}, filter {h.get('Orthology Filter')}; "
                "computational predictions)"))
        except alliance.FetchError as e:
            res.append(CheckResult("alliance.columns", "error", False, str(e)))
        used.append({"source": alliance.SOURCE, "snapshot_id": al[-1].name,
                     "manifest_json": json.dumps(am, ensure_ascii=False)})
    snaps = list_snapshots(config.raw_dir(hagr.SOURCE))
    if not snaps:
        res.append(CheckResult("hagr.data", "info", True,
                               "GenAge / CellAge / AnAge not fetched (run `longevity-lab "
                               "fetch-hagr`)"))
        return AgeingGenes(tables, used, res)
    snap = snaps[-1]
    m = read_manifest(snap)
    problems = verify_checksums(snap, m)
    res.append(CheckResult("hagr.checksums", "error", not problems,
                           "HAGR files match their recorded SHA-256" if not problems
                           else "; ".join(problems)))
    counts = []
    for key in hagr.DATASETS:
        raw = hagr.read_table(snap, m, key)
        cols = [c for c in raw.columns if c != "source_row"]
        ok = cols == hagr.COLUMNS[key]
        res.append(CheckResult(
            f"hagr.{key}.columns", "error", ok,
            f"{key}: {len(cols)} expected columns" if ok else
            f"{key}: columns differ from the expected header: got {cols}"))
        if not ok:
            continue
        df, bad = clean(key, raw, snap.name)
        if bad:
            res.append(CheckResult(f"hagr.{key}.numeric", "warning", False,
                                   f"{key}: {bad} non-numeric values in numeric columns "
                                   "(stored as NULL)", bad))
        tables[key] = conform(key, df)
        rel = m["datasets"][key].get("release", {})
        counts.append(f"{key} {len(df)} rows ({rel.get('database')} Build {rel.get('build')}, "
                      f"{rel.get('release_date')}; release notes: "
                      + ", ".join(f"{k} {v}" for k, v in rel.get("counts", {}).items()) + ")")
    res.append(CheckResult("hagr.rows", "info", True, "; ".join(counts)))
    for key, col in (("genage_human", "genage_id"), ("genage_models", "genage_id"),
                     ("anage", "hagrid")):
        d = tables[key][col].dropna()
        res.append(CheckResult(f"hagr.{key}.ids_unique", "warning", not d.duplicated().any(),
                               f"{key}: {col} unique" if not d.duplicated().any() else
                               f"{key}: {int(d.duplicated().sum())} duplicated {col}"))
    human = tables["target_component_genes"]
    human = human[human["target_organism"] == "Homo sapiens"]
    syms = set(human["gene_symbol"])
    in_g = syms & set(tables["genage_human"]["symbol"].dropna())
    in_c = syms & set(tables["cellage"]["gene_symbol"].dropna())
    res.append(CheckResult(
        "hagr.target_genes", "info", True,
        f"{len(syms)} human ChEMBL target genes (curated mechanisms): {len(in_g)} in GenAge "
        f"human, {len(in_c)} in CellAge (exact HGNC symbol match; no alias or fuzzy matching)"))
    codes = {c.strip() for w in tables["genage_human"]["why"].dropna() for c in w.split(",")}
    unknown = sorted(codes - set(WHY_CODES))
    res.append(CheckResult("hagr.genage_why", "warning", not unknown,
                           f"GenAge human 'why' codes: {', '.join(sorted(codes))} (several per "
                           "gene are comma-separated; definitions from " + HELP_URL + ")"
                           if not unknown else f"undocumented 'why' codes: {unknown}",
                           len(unknown)))
    orth = tables["human_orthologs"]
    if not orth.empty:
        gm = tables["genage_models"]
        key = orth["ortholog_species"] + "\t" + orth["ortholog_symbol"]
        has = gm[(gm["organism"] + "\t" + gm["symbol"]).isin(set(key))]
        per = ", ".join(f"{o} {int((has['organism'] == o).sum())}/{int(n)}"
                        for o, n in gm["organism"].value_counts().items())
        res.append(CheckResult(
            "alliance.genage_models", "info", True,
            f"{len(has)}/{len(gm)} GenAge model-organism genes have a predicted human ortholog "
            f"(exact symbol within species): {per}. Species not in Alliance have none."))
    if drugage_species is not None and not tables["anage"].empty:
        names = set(tables["anage"]["species_name"].str.casefold())
        spell = drugage_species.dropna().str.strip()
        sp = sorted(set(spell.str.casefold()))
        missing = [s for s in sp if s not in names]
        variants = sorted(s for s, g in spell.groupby(spell.str.casefold()) if g.nunique() > 1)
        res.append(CheckResult(
            "hagr.anage_species", "info", not missing,
            f"{len(sp) - len(missing)}/{len(sp)} DrugAge species found in AnAge (exact "
            "'Genus species', case-insensitive; no synonym matching)"
            + (f"; not found: {', '.join(missing)}" if missing else "")
            + (f"; DrugAge spells {len(variants)} species with different capitalisation: "
               + ", ".join(variants) if variants else ""), len(missing)))
    return AgeingGenes(tables, used + [{"source": hagr.SOURCE, "snapshot_id": snap.name,
                                        "manifest_json": json.dumps(m, ensure_ascii=False)}],
                       res)
