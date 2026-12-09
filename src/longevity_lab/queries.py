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
        SELECT d.record_id, d.compound_name, d.species, d.strain, d.gender, d.dosage,
               d.age_at_initiation, d.treatment_duration,
               d.avg_lifespan_change_pct, d.avg_lifespan_significance,
               d.max_lifespan_change_pct, d.max_lifespan_significance,
               d.weight_change_pct, d.weight_change_significance, d.is_itp,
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
