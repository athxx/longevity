import pandas as pd
import pytest
from conftest import csv_bytes, default_rows, make_snapshot, row

from longevity_lab.clean import clean_drugage, load_raw_csv
from longevity_lab.provenance import read_manifest
from longevity_lab.validate import has_errors, validate_clean, validate_raw


def raw_df(tmp_path, rows=None, columns=None):
    p = tmp_path / "d.csv"
    p.write_bytes(csv_bytes(default_rows() if rows is None else rows,
                            **({"columns": columns} if columns else {})))
    return load_raw_csv(p)


def by_id(results):
    return {r.check_id: r for r in results}


def test_load_raw_keeps_na_as_text(tmp_path):
    raw = raw_df(tmp_path)
    assert raw.loc[2, "avg_lifespan_significance"] == "NA"
    assert raw.loc[2, "avg_lifespan_change_percent"] == ""


def test_clean_types_and_mappings(tmp_path):
    raw = raw_df(tmp_path)
    c = clean_drugage(raw, "snap")
    assert c["record_id"].tolist() == [1, 2, 3, 4]
    assert c["avg_lifespan_change_pct"].tolist()[:2] == [10.0, -5.5]
    assert pd.isna(c.loc[2, "avg_lifespan_change_pct"])
    assert c["avg_lifespan_significance"].tolist() == [
        "significant", "not_significant", "not_reported", "significant"]
    assert c["is_itp"].tolist() == [False, True, False, False]
    assert c.loc[3, "compound_name"] == "TEST_Gamma"  # whitespace stripped
    assert c.loc[3, "compound_key"] == "test_gamma"
    assert pd.isna(c.loc[2, "strain"])  # '' -> NULL
    assert c.loc[0, "pubmed_url"] == "https://pubmed.ncbi.nlm.nih.gov/90000001/"
    assert (c["snapshot_id"] == "snap").all()
    assert not has_errors(validate_clean(raw, c))


def test_validate_clean_data_has_no_errors(tmp_path):
    snap = make_snapshot(tmp_path)
    raw = load_raw_csv(snap / "drugage.csv")
    res = by_id(validate_raw(raw, read_manifest(snap), snap))
    assert not has_errors(list(res.values()))
    assert res["raw.checksums"].passed
    assert not res["format.whitespace"].passed and res["format.whitespace"].affected_rows == 1
    assert not res["release.build_matches_site"].passed  # Build 5 vs announced 6
    assert res["release.entry_count"].severity == "info"


def test_build_matches_site_passes_when_equal(tmp_path):
    snap = make_snapshot(tmp_path, site_build=5)
    raw = load_raw_csv(snap / "drugage.csv")
    assert by_id(validate_raw(raw, read_manifest(snap), snap))["release.build_matches_site"].passed


@pytest.mark.parametrize("bad,check", [
    (row(compound_name=""), "required.compound_name"),
    (row(pubmed_id="PMID123"), "format.pubmed_id"),
    (row(avg_lifespan_significance="maybe"), "vocab.avg_lifespan_significance"),
    (row(ITP="Y"), "vocab.ITP"),
    (row(avg_lifespan_change_percent="ten"), "numeric.avg_lifespan_change_percent"),
    (row(avg_lifespan_change_percent="-150"), "range.avg_lifespan_change_percent.lower"),
])
def test_validate_errors(tmp_path, bad, check):
    res = by_id(validate_raw(raw_df(tmp_path, [*default_rows(), bad])))
    assert not res[check].passed and res[check].severity == "error"
    assert res[check].example_record_ids == [5]
    assert has_errors(list(res.values()))


@pytest.mark.parametrize("bad,check", [
    (row(avg_lifespan_change_percent="250"), "range.avg_lifespan_change_percent.extreme"),
    (row(avg_lifespan_change_percent=""), "consistency.avg_lifespan_significance_without_value"),
])
def test_validate_warnings(tmp_path, bad, check):
    res = by_id(validate_raw(raw_df(tmp_path, [*default_rows(), bad])))
    assert not res[check].passed and res[check].severity == "warning"
    assert not has_errors(list(res.values()))


def test_duplicates_flagged_not_removed(tmp_path):
    rows = [*default_rows(), default_rows()[0]]
    raw = raw_df(tmp_path, rows)
    res = by_id(validate_raw(raw))
    assert res["duplicates.exact_rows"].example_record_ids == [5]
    assert len(clean_drugage(raw, "s")) == 5


def test_schema_change_is_error(tmp_path):
    cols = [c for c in row() if c != "ITP"]
    res = validate_raw(raw_df(tmp_path, columns=cols))
    assert res[-1].check_id == "schema.columns" and not res[-1].passed


def test_unicode_dash_normalised_for_search(tmp_path):
    raw = raw_df(tmp_path, [row(compound_name="TEST_17\u2010alpha\u2010X")])
    c = clean_drugage(raw, "s")
    assert c.loc[0, "compound_name"] == "TEST_17\u2010alpha\u2010X"  # original kept
    assert c.loc[0, "compound_key"] == "test_17-alpha-x"
    assert not by_id(validate_raw(raw))["format.unicode_dash"].passed
