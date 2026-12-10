"""Build the local DuckDB database from immutable raw snapshots.

Tables:
* ``drugage_raw``        - the source rows as text + record_id (JSON feed preferred; see
                           sources/drugage.py), ``drugage_release_diff`` - CSV bundle vs JSON
* ``drugage``            - cleaned, typed records (see clean.py)
* ``pubmed_articles``    - bibliographic metadata for cited PubMed IDs (if fetched)
* ``dataset_snapshots``  - one row per source snapshot used, with its full manifest JSON
* ``validation_results`` - every check from validate.py
* ``build_info``         - when/how this database was built
* phase 2 (see annotations.py): ``compound_identifiers``, ``chembl_*``, ``target_components``,
  ``protein_pathways`` + views ``compound_mechanisms`` / ``compound_target_proteins`` /
  ``compound_pathways``. Tables always exist (empty when the sources were not fetched).
* phase 3 (see lifespan.py): ``itp_mice``, ``itp_files``, ``itp_treatments``,
  ``itp_references``, ``itp_reproduction`` (ITP individual-mouse lifespans; always exist),
  ``drugage_itp_crosscheck`` (DrugAge ITP records recomputed from the raw data).
* phase 4c (see structures.py): ``compound_structures`` (the structure analyses should use per
  compound), ``structure_reviews``, ``structure_review_evidence`` (always exist).
* phase 5 (see chemistry.py): ``compound_descriptors``, ``compound_similarity``,
  ``chemical_space`` (RDKit, only on usable analysis structures; always exist).
* phase 6 (see bioactivity.py, analogues.py): ``compound_activity_molecules``,
  ``chembl_activities``, ``activity_target_genes`` + views ``compound_target_activity`` /
  ``compound_activity_ageing_genes``; ``analogue_queries``, ``compound_analogues`` + view
  ``analogue_candidates`` (always exist, empty when not fetched / not run).
* phase 4d (see ageing_genes.py): ``genage_human``, ``genage_models``, ``cellage``, ``anage``,
  ``target_component_genes`` + views ``compound_ageing_genes`` / ``drugage_species_longevity``
  (HAGR; tables always exist, empty when not fetched).
* phase 4b (see curation.py): ``curation_reviews``, ``curation_review_records``,
  ``curation_evidence``, ``curation_aliases`` - the manual review layer from ``curation/``,
  with every quote checked against the PMC / PubMed / MPD texts (always exist).

The database is written to a temp file and atomically moved into place.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path

import duckdb
import pandas as pd

from longevity_lab import (
    __version__,
    ageing_genes,
    analogues,
    annotations,
    bioactivity,
    chemistry,
    config,
    curation,
    lifespan,
    release_diff,
    structures,
)
from longevity_lab.clean import clean_drugage, load_raw_csv
from longevity_lab.provenance import list_snapshots, read_manifest, resolve_snapshot, utc_now
from longevity_lab.sources import drugage, pubmed
from longevity_lab.validate import CheckResult, has_errors, validate_clean, validate_raw


class ValidationFailed(RuntimeError):
    def __init__(self, results: list[CheckResult]):
        self.results = results
        super().__init__("Validation errors found; database not built (use --force to override)")


@dataclass
class BuildResult:
    db_path: Path
    drugage_snapshot: str
    pubmed_snapshot: str | None
    n_records: int
    results: list[CheckResult]


def _pubmed_checks(clean: pd.DataFrame, articles: pd.DataFrame | None) -> list[CheckResult]:
    cited = set(clean["pubmed_id"].dropna().astype(int))
    if articles is None:
        return [CheckResult("pubmed.metadata", "info", True,
                            f"{len(cited)} cited PubMed IDs; metadata not fetched "
                            "(run `longevity-lab fetch-pubmed`)")]
    found = set(articles.loc[articles["found"], "pubmed_id"].astype(int))
    missing = cited - found
    mask = clean["pubmed_id"].isin(list(missing))
    return [CheckResult(
        "pubmed.metadata", "warning", not missing,
        f"Metadata available for {len(cited) - len(missing)}/{len(cited)} cited PubMed IDs"
        + (f"; {len(missing)} IDs not found in PubMed snapshot" if missing else ""),
        int(mask.sum()), [int(i) for i in clean.loc[mask, "record_id"].head(20)])]


def build(
    drugage_snapshot: str | None = None,
    db_path: Path | None = None,
    force: bool = False,
) -> BuildResult:
    db_path = db_path or config.db_path()
    snap_dir = resolve_snapshot(config.raw_dir(drugage.SOURCE), drugage_snapshot)
    manifest = read_manifest(snap_dir)

    raw, fmt = drugage.load_raw(snap_dir)
    json_doc = drugage.load_json_doc(snap_dir / drugage.JSON_NAME) if fmt == "json" else None
    results = validate_raw(raw, manifest, snap_dir, fmt=fmt, json_doc=json_doc)
    if fmt == "csv" and (manifest.get("json_feed") or {}).get("error"):
        results.append(CheckResult("source.json_feed", "warning", False,
                                   f"JSON feed unavailable ({manifest['json_feed']['error']}); "
                                   "fell back to the official CSV bundle"))
    diff_df = None
    if fmt == "json" and (snap_dir / drugage.CSV_NAME).is_file():
        diff_df, ds = release_diff.diff(load_raw_csv(snap_dir / drugage.CSV_NAME), raw)
        results.append(CheckResult(
            "release.csv_vs_json", "info", True,
            f"vs official CSV bundle: {ds['unchanged']} identical rows; {ds['revised_groups']} "
            f"(compound, species, paper) groups revised ({ds['revised_csv_rows']} -> "
            f"{ds['revised_json_rows']} rows); {ds['added_rows']} rows in {ds['added_groups']} "
            f"new groups; {ds['removed_rows']} rows removed", ds["json_rows"] - ds["unchanged"]))
    if has_errors(results) and not force:
        raise ValidationFailed(results)

    clean = clean_drugage(raw, snap_dir.name)
    results += validate_clean(raw, clean)

    pm_snaps = list_snapshots(config.raw_dir(pubmed.SOURCE))
    pm_dir = pm_snaps[-1] if pm_snaps else None
    articles = pd.DataFrame(pubmed.load_snapshot(pm_dir)) if pm_dir else None
    if articles is not None and not articles.empty:
        articles = articles.drop_duplicates("pubmed_id")
    results += _pubmed_checks(clean, articles)

    ann = annotations.load(snap_dir.name, clean)
    results += ann.results
    struct = structures.load(ann.tables, ann.snapshots)
    results += struct.results
    chem = chemistry.load(struct.tables, struct.snapshots)
    results += chem.results
    bio = bioactivity.load(struct.tables, struct.snapshots, ann.tables)
    results += bio.results
    ana = analogues.load(clean, struct.tables, ann.tables)
    results += ana.results
    genes = ageing_genes.load(ann.snapshots, clean["species"])
    results += genes.results
    life = lifespan.load()
    results += life.results
    cur = curation.load(clean, life.tables["itp_mice"], life.page_html)
    results += cur.results
    life.tables["itp_mice"] = curation.apply_aliases(life.tables["itp_mice"], cur.aliases)
    life.tables[lifespan.CROSSCHECK], cc_results = lifespan.crosscheck_table(clean, life, cur)
    results += cc_results

    if has_errors(results) and not force:
        raise ValidationFailed(results)

    raw_out = raw.copy()
    raw_out.insert(0, "record_id", range(1, len(raw) + 1))
    snapshots = [{"source": drugage.SOURCE, "snapshot_id": snap_dir.name,
                  "manifest_json": json.dumps(manifest, ensure_ascii=False)}]
    if pm_dir:
        snapshots.append({"source": pubmed.SOURCE, "snapshot_id": pm_dir.name,
                          "manifest_json": json.dumps(read_manifest(pm_dir), ensure_ascii=False)})
    snapshots += (ann.snapshots + struct.snapshots + chem.snapshots + bio.snapshots
                  + ana.snapshots + genes.snapshots + life.snapshots + cur.snapshots)
    vres = pd.DataFrame([{**r.to_dict(), "example_record_ids": json.dumps(r.example_record_ids)}
                         for r in results])
    info = pd.DataFrame([{"built_at_utc": utc_now().isoformat(),
                          "tool_version": __version__, "duckdb_version": duckdb.__version__,
                          "forced": force, "drugage_format": fmt}])

    db_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = db_path.with_suffix(".tmp.duckdb")
    tmp.unlink(missing_ok=True)
    con = duckdb.connect(str(tmp))
    try:
        for name, df in [("drugage_raw", raw_out), ("drugage", clean),
                         ("dataset_snapshots", pd.DataFrame(snapshots)),
                         ("validation_results", vres), ("build_info", info)]:
            con.register("_df", df)
            con.execute(f"CREATE TABLE {name} AS SELECT * FROM _df")
            con.unregister("_df")
        con.register("_df", diff_df if diff_df is not None
                     else pd.DataFrame(columns=release_diff.COLUMNS, dtype="string"))
        con.execute("CREATE TABLE drugage_release_diff AS SELECT * FROM _df")
        con.unregister("_df")
        layers = [ann.tables, struct.tables, chem.tables, bio.tables, ana.tables, genes.tables,
                  life.tables, cur.tables]
        for name, df in {k: v for t in layers for k, v in t.items()}.items():
            con.register("_df", df)
            con.execute(f"CREATE TABLE {name} AS SELECT * FROM _df")
            con.unregister("_df")
        for name, sql in {**annotations.VIEWS, **ageing_genes.VIEWS, **bioactivity.VIEWS,
                          **analogues.VIEWS}.items():
            con.execute(f"CREATE VIEW {name} AS {sql}")
        if articles is not None and not articles.empty:
            con.register("_df", articles)
            con.execute("CREATE TABLE pubmed_articles AS SELECT * FROM _df")
        else:
            con.execute("""CREATE TABLE pubmed_articles (pubmed_id BIGINT, found BOOLEAN,
                error VARCHAR, title VARCHAR, journal VARCHAR, pub_date VARCHAR,
                pub_year BIGINT, authors VARCHAR, first_author VARCHAR, doi VARCHAR)""")
    finally:
        con.close()
    os.replace(tmp, db_path)
    return BuildResult(db_path, snap_dir.name, pm_dir.name if pm_dir else None, len(clean),
                       results)
