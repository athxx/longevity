"""DrugAge JSON feed: parsing, validation, CSV-vs-JSON diff, build, DrugAge-supplied CIDs.
All records are SYNTHETIC (TEST_ compounds, PubMed IDs >= 90000000)."""

import contextlib
import json

from conftest import default_rows, json_doc, make_snapshot, row

from longevity_lab import config, queries, release_diff
from longevity_lab.build import build
from longevity_lab.clean import clean_drugage
from longevity_lab.provenance import read_manifest
from longevity_lab.sources import drugage, pubchem
from longevity_lab.validate import has_errors, validate_raw


def by_id(results):
    return {r.check_id: r for r in results}


def test_json_to_raw_maps_fields():
    doc = json_doc(default_rows(), extra=[{"pubchem_cid": "111", "control_average": "21.5"}])
    raw = drugage.json_to_raw(doc)
    assert list(raw.columns[:15]) == list(drugage.EXPECTED_COLUMNS)
    assert raw.loc[0, "gender"] == "Hermaphrodite"  # 'sex' -> 'gender'
    assert raw.loc[2, "avg_lifespan_change_percent"] == ""  # JSON null -> ''
    assert raw.loc[0, "drugage_id"] == "9000" and raw.loc[0, "pubchem_cid"] == "111"
    assert raw.loc[0, "paper_title"] == "TEST title"
    c = clean_drugage(raw, "s")
    assert c.loc[0, "drugage_id"] == 9000 and c.loc[0, "drugage_pubchem_cid"] == 111
    assert c.loc[0, "control_average"] == "21.5"
    assert c["drugage_pubchem_cid"].isna().sum() == 3


def test_load_raw_prefers_json(lab_home):
    snap = make_snapshot(lab_home, json_rows=default_rows()[:2])
    raw, fmt = drugage.load_raw(snap)
    assert fmt == "json" and len(raw) == 2


def _validate(doc, site_entries=None):
    raw = drugage.json_to_raw(doc)
    manifest = {"site_announced_release": {"build": 6, "entries": site_entries or len(raw)},
                "bundled_release": {"build": 5, "release_date": "2024-11-29", "entries": 1}}
    return by_id(validate_raw(raw, manifest, fmt="json", json_doc=doc))


def test_json_validation_passes_and_reports_release():
    r = _validate(json_doc(default_rows()))
    assert not has_errors(list(r.values()))
    assert r["schema.columns"].passed
    assert r["release.json_matches_site"].passed
    assert "Build 5" in r["release.csv_bundle_build"].message
    assert "release.build_matches_site" not in r  # CSV-only warning does not apply


def test_json_validation_errors():
    doc = json_doc(default_rows(), extra=[{"id": "9001"}], total=99)  # dup id + wrong total
    r = _validate(doc)
    assert not r["json.total_records"].passed
    assert not r["json.drugage_id_unique"].passed
    assert has_errors(list(r.values()))
    doc = json_doc(default_rows(), extra=[{"id": "x"}, {}, {}, {"pubchem_cid": "abc"}])
    r = _validate(doc)
    assert not r["json.drugage_id_numeric"].passed and not r["json.pubchem_cid_numeric"].passed


def test_json_compound_with_two_cids_warns_and_site_count_mismatch():
    rows = [row(), row(pubmed_id="90000005")]  # same compound twice
    r = _validate(json_doc(rows, extra=[{"pubchem_cid": "1"}, {"pubchem_cid": "2"}]),
                  site_entries=10)
    assert not r["json.compound_cid_consistent"].passed
    assert r["json.compound_cid_consistent"].severity == "warning"
    assert not r["release.json_matches_site"].passed


def test_release_diff_classification():
    csv_rows = [row(), row(compound_name="TEST_Rev", dosage="1 mM"),
                row(compound_name="TEST_Gone", pubmed_id="90000009")]
    json_rows = [row(), row(compound_name="TEST_Rev", dosage="2 mM"),
                 row(compound_name="TEST_Rev", dosage="3 mM"),
                 row(compound_name="TEST_New", pubmed_id="90000010")]
    import pandas as pd
    from conftest import csv_bytes  # noqa: F401  (kept for symmetry with other tests)

    c = pd.DataFrame(csv_rows).astype(str)
    j = drugage.json_to_raw(json_doc(json_rows))
    d, s = release_diff.diff(c, j)
    assert s["unchanged"] == 1
    assert (s["revised_groups"], s["revised_csv_rows"], s["revised_json_rows"]) == (1, 1, 2)
    assert (s["added_groups"], s["added_rows"]) == (1, 1)
    assert (s["removed_groups"], s["removed_rows"]) == (1, 1)
    added = d[d.change_type == "added"].iloc[0]
    assert added["compound_name"] == "TEST_New" and added["side"] == "json"
    assert added["drugage_id"] == "9003" and added["record_id"] == 4
    rev = d[d.change_type == "revised"]
    assert sorted(rev["dosage"]) == ["1 mM", "2 mM", "3 mM"]


def test_build_from_json_snapshot(lab_home):
    jrows = [*default_rows(), row(compound_name="TEST_New", pubmed_id="90000010")]
    make_snapshot(lab_home, json_rows=jrows, site_entries=5,
                  json_extra=[{"pubchem_cid": "111"}])
    res = build()
    r = by_id(res.results)
    assert res.n_records == 5
    assert "1 rows in 1 new groups" in r["release.csv_vs_json"].message
    con = queries.connect()
    assert con.execute("SELECT drugage_format FROM build_info").fetchone()[0] == "json"
    assert con.execute("SELECT drugage_pubchem_cid FROM drugage WHERE record_id = 1"
                       ).fetchone()[0] == 111
    assert con.execute("SELECT count(*) FROM drugage_release_diff WHERE change_type = 'added'"
                       ).fetchone()[0] == 1


class _Client:
    def __init__(self):
        self.names = []

    def request(self, method, url, *, params=None, data=None):
        if url.endswith("/compound/name/cids/JSON"):
            self.names.append(data["name"])
            body, status = {"IdentifierList": {"CID": [222]}}, 200
        else:
            cids = [int(c) for c in data["cid"].split(",")]
            body = {"PropertyTable": {"Properties": [
                {"CID": c, "Title": f"T{c}", "InChIKey": f"K{c}", "CovalentUnitCount": 1}
                for c in cids]}}
            status = 200
        return {"request": {}, "status": status, "body": json.dumps(body), "error": None,
                "fetched_at_utc": "x"}


def test_pubchem_uses_drugage_cid_without_name_lookup(tmp_path):
    c = _Client()
    snap = pubchem.fetch([("a", "TEST_A", 111), ("b", "TEST_B", None)], tmp_path, {}, client=c)
    assert c.names == ["TEST_B"]  # only the compound without a DrugAge CID is looked up
    m = read_manifest(snap)
    assert (m["n_drugage_cids"], m["n_names"], m["n_cids"]) == (1, 1, 2)
    df = pubchem.parse(snap).set_index("compound_key")
    assert df.loc["a", "id_source"] == "drugage" and df.loc["a", "pubchem_cid"] == 111
    assert df.loc["a", "match_status"] == "unique" and df.loc["a", "inchikey"] == "K111"
    assert df.loc["b", "id_source"] == "name_lookup" and df.loc["b", "pubchem_cid"] == 222


def test_cli_fetch_pubchem_passes_drugage_cids(lab_home, monkeypatch):
    from longevity_lab import cli

    make_snapshot(lab_home, json_rows=default_rows(), json_extra=[{"pubchem_cid": "111"}])
    seen = {}

    def fake_fetch(comps, dest, derived, client=None):
        seen["comps"] = sorted(comps)
        raise SystemExit(0)

    monkeypatch.setattr(pubchem, "fetch", fake_fetch)
    with contextlib.suppress(SystemExit):
        cli.main(["fetch-pubchem"])
    assert ("test_alpha", "TEST_Alpha", 111) in seen["comps"]
    assert ("test_beta", "TEST_Beta", None) in seen["comps"]
    assert config.raw_dir("drugage").is_dir()


def test_app_header_for_json_build(lab_home):
    from pathlib import Path

    from streamlit.testing.v1 import AppTest

    make_snapshot(lab_home, json_rows=default_rows(), site_entries=4)
    build()
    app = str(Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py")
    at = AppTest.from_file(app, default_timeout=60).run()
    assert not at.exception
    caps = [c.value for c in at.caption]
    assert any("JSON，4 条，与官网公告 Build 6 的条目数一致" in c for c in caps)
    assert not any("Build 6" in w.value for w in at.warning)  # no stale-build warning
