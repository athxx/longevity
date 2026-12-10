from pathlib import Path

import duckdb
import pytest
from conftest import make_pubmed_snapshot, make_snapshot, row

from longevity_lab import charts, cli, config, queries
from longevity_lab.build import ValidationFailed, build

APP = str(Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py")


@pytest.fixture
def built(lab_home):
    make_snapshot(lab_home)
    make_pubmed_snapshot(lab_home, [90000001, 90000002], missing=(90000002,))
    res = build()
    return res


def test_build_tables_and_provenance(built):
    assert built.db_path == config.db_path() and built.db_path.is_file()
    assert built.n_records == 4 and built.pubmed_snapshot == "20260101T000100Z"
    con = duckdb.connect(str(built.db_path), read_only=True)
    tables = {r[0] for r in con.execute("SHOW TABLES").fetchall()}
    from longevity_lab.ageing_genes import SCHEMAS as GENE_SCHEMAS
    from longevity_lab.ageing_genes import VIEWS as GENE_VIEWS
    from longevity_lab.analogues import SCHEMAS as ANA_SCHEMAS
    from longevity_lab.analogues import VIEWS as ANA_VIEWS
    from longevity_lab.annotations import SCHEMAS, VIEWS
    from longevity_lab.bioactivity import SCHEMAS as BIO_SCHEMAS
    from longevity_lab.bioactivity import VIEWS as BIO_VIEWS
    from longevity_lab.chemistry import SCHEMAS as CHEM_SCHEMAS
    from longevity_lab.curation import SCHEMAS as CURATION_SCHEMAS
    from longevity_lab.lifespan import SCHEMAS as ITP_SCHEMAS
    from longevity_lab.structures import SCHEMAS as STRUCTURE_SCHEMAS

    assert tables == {"drugage", "drugage_raw", "pubmed_articles", "dataset_snapshots",
                      "validation_results", "build_info", "drugage_release_diff", *SCHEMAS,
                      *VIEWS, *ITP_SCHEMAS, *CURATION_SCHEMAS, *STRUCTURE_SCHEMAS,
                      *GENE_SCHEMAS, *GENE_VIEWS, *CHEM_SCHEMAS, *BIO_SCHEMAS, *BIO_VIEWS,
                      *ANA_SCHEMAS, *ANA_VIEWS}
    # the manual review tables exist but are empty without a curation/ file
    assert con.execute("SELECT count(*) FROM curation_reviews").fetchone()[0] == 0
    # ITP tables exist but are empty when fetch-itp was not run
    assert con.execute("SELECT count(*) FROM itp_mice").fetchone()[0] == 0
    # phase-2 tables exist but are empty when PubChem/ChEMBL/Reactome were not fetched
    assert con.execute("SELECT count(*) FROM compound_pathways").fetchone()[0] == 0
    # raw table is verbatim (whitespace kept), clean table stripped, joined by record_id
    raw_name, clean_name = con.execute("""SELECT r.compound_name, d.compound_name
        FROM drugage_raw r JOIN drugage d USING (record_id) WHERE record_id = 4""").fetchone()
    assert raw_name == "  TEST_Gamma " and clean_name == "TEST_Gamma"
    assert con.execute("SELECT count(*) FROM dataset_snapshots").fetchone()[0] == 2


def test_pubmed_coverage_warning(built):
    r = {x.check_id: x for x in built.results}["pubmed.metadata"]
    assert not r.passed and r.severity == "warning"
    assert "2/3" not in r.message and "1/3" in r.message  # 3 cited IDs, 1 found


def test_build_refuses_invalid_data(lab_home):
    make_snapshot(lab_home, rows=[row(avg_lifespan_change_percent="-150")])
    with pytest.raises(ValidationFailed):
        build()
    assert not config.db_path().exists()
    assert build(force=True).n_records == 1


def test_build_without_pubmed(lab_home):
    make_snapshot(lab_home)
    res = build()
    con = queries.connect()
    assert res.pubmed_snapshot is None
    assert con.execute("SELECT count(*) FROM pubmed_articles").fetchone()[0] == 0
    assert queries.search_records(con)["paper_title"].isna().all()


def test_queries(built):
    con = queries.connect()
    assert set(queries.species_counts(con)["species"]) == {
        "Caenorhabditis elegans", "Mus musculus", "Drosophila melanogaster"}
    r = queries.search_records(con, text=" test_alp ")
    assert set(r["compound_name"]) == {"TEST_Alpha"} and len(r) == 2
    assert len(queries.search_records(con, species=["Mus musculus"])) == 1
    assert queries.search_records(con, itp_only=True)["record_id"].tolist() == [2]
    assert len(queries.search_records(con, significance=["not_reported"])) == 1
    # injection-looking input is treated as plain text
    assert queries.search_records(con, text="'; DROP TABLE drugage; --").empty
    s = queries.compound_summary(con, text="TEST_Alpha")
    assert set(zip(s.species, s.n_records, strict=True)) == {
        ("Caenorhabditis elegans", 1), ("Mus musculus", 1)}
    pubs = queries.publications(con)
    assert pubs.loc[pubs.pubmed_id == 90000001, "title"].item() == "TEST paper 90000001"
    assert pubs.loc[pubs.pubmed_id == 90000001, "n_records"].item() == 2
    assert queries.top_compounds(con).iloc[0]["compound_name"] == "TEST_Alpha"
    assert {s["source"] for s in queries.snapshots(con)} == {"drugage", "pubmed"}


def test_connect_missing_db(lab_home):
    with pytest.raises(FileNotFoundError, match="longevity-lab build"):
        queries.connect()


def test_histogram_table_counts_match_records(built):
    rec = queries.search_records(queries.connect())
    h = charts.histogram_table(rec)
    assert h["n"].sum() == rec["avg_lifespan_change_pct"].notna().sum()
    assert (h["y1"] - h["y0"] == h["n"]).all()
    for f in (charts.effect_histogram, charts.compound_dotplot):
        f(rec, "dark").to_dict()  # renders to a valid Vega-Lite spec


def test_cli_status_and_validate(built, capsys):
    assert cli.main(["status"]) == 0
    assert "database:" in capsys.readouterr().out
    assert cli.main(["validate"]) == 0


def test_app_smoke(built):
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(APP, default_timeout=60).run()
    assert not at.exception
    assert any("Build 6" in w.value for w in at.warning)  # build mismatch surfaced
    at.text_input[0].input("TEST_Alpha").run()
    assert not at.exception
    assert any("2 条记录" in m.value for m in at.markdown)


def test_app_without_db(lab_home):
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(APP, default_timeout=60).run()
    assert not at.exception and at.error
