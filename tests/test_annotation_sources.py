"""PubChem / ChEMBL / Reactome adapters, tested with a fake HTTP client.

All identifiers below are SYNTHETIC (TEST_ names, fake CIDs / ChEMBL IDs / accessions)."""

import json
from urllib.parse import urlparse

import pytest

from longevity_lab.provenance import read_manifest, verify_checksums
from longevity_lab.sources import chembl, pubchem, reactome


class FakeClient:
    def __init__(self, route):
        self.route = route
        self.calls = []

    def request(self, method, url, *, params=None, data=None):
        self.calls.append((method, url, params, data))
        status, body = self.route(method, url, params or {}, data or {})
        return {"request": {"method": method, "url": url, "params": params, "data": data},
                "status": status, "body": body if isinstance(body, str) else json.dumps(body),
                "fetched_at_utc": "2026-01-01T00:00:00+00:00",
                "error": None if status else "ConnectionError"}


# ------------------------------------------------------------------ PubChem ------------------
PC_NAMES = {"TEST_Single": [111], "TEST_Salt": [222], "TEST_Many": [333, 444],
            "TEST_Synonym": [555]}
PC_PROPS = {
    111: {"Title": "TEST_Single", "InChIKey": "KEYSINGLE", "CovalentUnitCount": 1,
          "MolecularFormula": "C1", "MolecularWeight": "12.0", "SMILES": "C"},
    222: {"Title": "TEST Salt", "InChIKey": "KEYSALT", "CovalentUnitCount": 2},
    555: {"Title": "Other preferred name", "InChIKey": "KEYSYN", "CovalentUnitCount": 1},
}


def pubchem_route(method, url, params, data):
    if url.endswith("/compound/name/cids/JSON"):
        name = data["name"]
        if name == "TEST_Broken":
            return None, None
        if name not in PC_NAMES:
            return 404, {"Fault": {"Code": "PUGREST.NotFound"}}
        return 200, {"IdentifierList": {"CID": PC_NAMES[name]}}
    if "/compound/cid/property/" in url:
        cids = [int(c) for c in data["cid"].split(",")]
        return 200, {"PropertyTable": {"Properties": [
            {"CID": c, **PC_PROPS[c]} for c in cids if c in PC_PROPS]}}
    raise AssertionError(url)


def test_pubchem_fetch_and_parse(tmp_path):
    names = [(n.casefold(), n) for n in [*PC_NAMES, "TEST_Missing", "TEST_Broken"]]
    snap = pubchem.fetch(names, tmp_path, {"drugage": "S1"}, client=FakeClient(pubchem_route))
    m = read_manifest(snap)
    assert m["derived_from"] == {"drugage": "S1"} and m["n_failed_requests"] == 1
    assert verify_checksums(snap, m) == []
    df = pubchem.parse(snap).set_index("query_name")
    assert df.loc["TEST_Single", "match_status"] == "unique"
    assert df.loc["TEST_Single", "pubchem_cid"] == 111
    assert df.loc["TEST_Single", "title_matches"] and not df.loc["TEST_Single", "multi_component"]
    assert df.loc["TEST_Salt", "multi_component"]                  # salt/mixture flagged
    assert df.loc["TEST_Salt", "title_matches"]                    # punctuation ignored
    assert not df.loc["TEST_Synonym", "title_matches"]             # synonym-only match
    many = df.loc["TEST_Many"]
    assert many["match_status"] == "multiple" and many["n_cids"] == 2
    assert many["pubchem_cid"] is None or str(many["pubchem_cid"]) == "<NA>"  # never auto-picked
    assert json.loads(many["all_cids"]) == [333, 444]
    assert df.loc["TEST_Missing", "match_status"] == "not_found"
    assert df.loc["TEST_Broken", "match_status"] == "error"


# ------------------------------------------------------------------ ChEMBL -------------------
MOLS = {
    "KEYSINGLE": {"molecule_chembl_id": "CHEMBL_T1", "pref_name": "TEST SINGLE", "max_phase": "4.0",
                  "molecule_hierarchy": {"parent_chembl_id": "CHEMBL_T1"}},
    "KEYSALT": {"molecule_chembl_id": "CHEMBL_T2S", "pref_name": "TEST SALT", "max_phase": None,
                "molecule_hierarchy": {"parent_chembl_id": "CHEMBL_T2"}},
}
MECHS = {"CHEMBL_T2": [{"mec_id": 1, "molecule_chembl_id": "CHEMBL_T2",
                        "parent_molecule_chembl_id": "CHEMBL_T2",
                        "mechanism_of_action": "TEST kinase inhibitor", "action_type": "INHIBITOR",
                        "target_chembl_id": "CHEMBL_TGT1", "direct_interaction": 1,
                        "mechanism_refs": [{"ref_type": "PubMed", "ref_id": "90000009",
                                            "ref_url": "x"}]}]}
TARGETS = {"CHEMBL_TGT1": {"target_chembl_id": "CHEMBL_TGT1", "pref_name": "TEST kinase",
                           "target_type": "PROTEIN COMPLEX", "organism": "Homo sapiens",
                           "target_components": [{"accession": "TESTP1", "component_type":
                                                  "PROTEIN"}, {"accession": "TESTP2",
                                                               "component_type": "PROTEIN"}]}}


def chembl_route(method, url, params, data):
    path = urlparse(url).path
    if path.endswith("/status.json"):
        return 200, {"chembl_db_version": "ChEMBL_TEST", "chembl_release_date": "2026-01-01"}
    meta = {"page_meta": {"next": None}}
    if path.endswith("/molecule.json") and "molecule_synonyms__molecule_synonym__iexact" in params:
        name = params["molecule_synonyms__molecule_synonym__iexact"]
        found = {"TEST_SynOnly": [{"molecule_chembl_id": "CHEMBL_T3", "pref_name": "TEST SYN",
                                   "molecule_hierarchy": {"parent_chembl_id": "CHEMBL_T3"}}],
                 "TEST_Twice": [{"molecule_chembl_id": "CHEMBL_X1"},
                                {"molecule_chembl_id": "CHEMBL_X2"}],
                 "TEST_Alpha": [{"molecule_chembl_id": "CHEMBL_T2S", "pref_name": "TEST SALT",
                                 "molecule_hierarchy": {"parent_chembl_id": "CHEMBL_T2"}}]}
        return 200, {**meta, "molecules": found.get(name, [])}
    if path.endswith("/molecule.json") and "molecule_chembl_id__in" in params:
        parents = {"CHEMBL_T2": {"molecule_chembl_id": "CHEMBL_T2", "pref_name": "TEST PARENT",
                                 "max_phase": "4.0",
                                 "molecule_hierarchy": {"parent_chembl_id": "CHEMBL_T2"}}}
        ids = params["molecule_chembl_id__in"].split(",")
        return 200, {**meta, "molecules": [parents[i] for i in ids if i in parents]}
    if path.endswith("/molecule.json"):
        keys = params["molecule_structures__standard_inchi_key__in"].split(",")
        return 200, {**meta, "molecules": [{**MOLS[k], "molecule_structures": {
            "standard_inchi_key": k}} for k in keys if k in MOLS]}
    if path.endswith("/mechanism.json"):
        ids = params["molecule_chembl_id__in"].split(",")
        return 200, {**meta, "mechanisms": [m for i in ids for m in MECHS.get(i, [])]}
    if path.endswith("/target.json"):
        ids = params["target_chembl_id__in"].split(",")
        return 200, {**meta, "targets": [TARGETS[i] for i in ids if i in TARGETS]}
    raise AssertionError(url)


def test_chembl_fetch_and_parse_resolves_salt_to_parent(tmp_path):
    fc = FakeClient(chembl_route)
    snap = chembl.fetch([("a", "TEST_A", "KEYSINGLE"), ("b", "TEST_B", "KEYSALT"),
                         ("c", "TEST_C", "KEYNONE"), ("d", "TEST_SynOnly", None)],
                        tmp_path, {"pubchem": "P1"}, client=fc)
    m = read_manifest(snap)
    assert m["release"]["chembl_db_version"] == "ChEMBL_TEST"
    assert m["counts"] == {"compounds": 4, "inchikeys": 3, "synonym_lookups": 2,
                           "molecules": 4, "mechanisms": 1, "targets": 1}  # + fetched parent
    syn_calls = [c[2] for c in fc.calls if c[2] and "molecule_synonyms__molecule_synonym__iexact"
                 in c[2]]
    assert [c["molecule_synonyms__molecule_synonym__iexact"] for c in syn_calls] == [
        "TEST_C", "TEST_SynOnly"]  # only compounds not found by InChIKey
    mech_call = next(c for c in fc.calls if c[1].endswith("/mechanism.json"))
    assert set(mech_call[2]["molecule_chembl_id__in"].split(",")) == {
        "CHEMBL_T1", "CHEMBL_T2", "CHEMBL_T2S", "CHEMBL_T3"}  # T3 via synonym fallback
    t = chembl.parse(snap)
    sm = t["chembl_synonym_matches"].set_index("compound_key")
    assert sm.loc["c", "synonym_status"] == "none"
    assert sm.loc["d", "synonym_status"] == "unique"
    assert sm.loc["d", "parent_chembl_id"] == "CHEMBL_T3"
    by_id = t["chembl_molecules"].set_index("molecule_chembl_id")
    assert by_id.loc["CHEMBL_T2", "chembl_pref_name"] == "TEST PARENT"  # parent of the salt
    mol = t["chembl_molecules"].dropna(subset=["inchikey"]).set_index("inchikey")
    assert mol.loc["KEYSALT", "parent_chembl_id"] == "CHEMBL_T2"
    assert mol.loc["KEYSINGLE", "max_phase"] == 4.0
    mech = t["chembl_mechanisms"].iloc[0]
    assert mech["parent_chembl_id"] == "CHEMBL_T2" and mech["direct_interaction"]
    assert json.loads(mech["mechanism_refs"])[0]["id"] == "90000009"
    assert t["target_components"]["accession"].tolist() == ["TESTP1", "TESTP2"]


def test_chembl_follows_pagination(tmp_path):
    pages = iter([
        {"page_meta": {"next": "/chembl/api/data/molecule.json?offset=1"},
         "molecules": [{**MOLS["KEYSINGLE"], "molecule_structures": {
             "standard_inchi_key": "KEYSINGLE"}}]},
        {"page_meta": {"next": None},
         "molecules": [{**MOLS["KEYSALT"], "molecule_structures": {
             "standard_inchi_key": "KEYSALT"}}]},
    ])

    def route(method, url, params, data):
        if "offset=" in url or "molecule_structures__standard_inchi_key__in" in params:
            return 200, next(pages)
        return chembl_route(method, url, params, data)

    snap = chembl.fetch([("a", "A", "KEYSINGLE"), ("b", "B", "KEYSALT")], tmp_path, {},
                        client=FakeClient(route))
    mols = chembl.parse(snap)["chembl_molecules"]
    assert set(mols["inchikey"].dropna()) == {"KEYSINGLE", "KEYSALT"}  # both pages read
    assert "CHEMBL_T2" in set(mols["molecule_chembl_id"])              # + parent of the salt


# ------------------------------------------------------------------ Reactome -----------------
FLAT_NAMES = ("R-HSA-1\tTEST Signal Transduction\tHomo sapiens\n"
              "R-HSA-2\tTEST Kinase signalling\tHomo sapiens\n"
              "R-HSA-3\tTEST Leaf pathway\tHomo sapiens\n"
              "R-HSA-9\tTEST Metabolism\tHomo sapiens\n"
              "R-MMU-3\tTEST Leaf pathway\tMus musculus\n")
FLAT_REL = "R-HSA-1\tR-HSA-2\nR-HSA-2\tR-HSA-3\nR-HSA-9\tR-HSA-3\nR-MMU-1\tR-MMU-3\n"


def reactome_route(method, url, params, data):
    if url.endswith("/data/database/version"):
        return 200, "99"
    if url.endswith("ReactomePathways.txt"):
        return 200, FLAT_NAMES
    if url.endswith("ReactomePathwaysRelation.txt"):
        return 200, FLAT_REL
    acc = url.split("/UniProt/")[1].split("/")[0]
    assert params == {"species": "9606"}
    if acc == "TESTP1":
        return 200, [{"stId": "R-HSA-3", "displayName": "TEST Leaf pathway"}]
    return 404, {"code": 404}


def test_reactome_fetch_parse_and_top_levels(tmp_path):
    snap = reactome.fetch(["TESTP2", "TESTP1"], tmp_path, {"chembl": "C1"},
                          client=FakeClient(reactome_route))
    m = read_manifest(snap)
    assert m["database_version"] == "99" and m["n_failed_requests"] == 0
    assert m["license"].startswith("Creative Commons Public Domain Dedication (CC0)")
    pw = reactome.parse(snap)
    assert len(pw) == 1
    row = pw.iloc[0]
    assert row["accession"] == "TESTP1" and row["reactome_id"] == "R-HSA-3"
    # leaf has two parents -> two top-level categories
    assert row["top_level_pathways"] == "TEST Metabolism; TEST Signal Transduction"
    st = reactome.accession_status(snap).set_index("accession")["reactome_status"].to_dict()
    assert st == {"TESTP1": "found", "TESTP2": "none"}


def test_reactome_flat_file_failure_aborts_without_partial(tmp_path):
    def route(method, url, params, data):
        if url.endswith(".txt"):
            return 503, "busy"
        return reactome_route(method, url, params, data)

    with pytest.raises(reactome.FetchError):
        reactome.fetch(["TESTP1"], tmp_path, {}, client=FakeClient(route))
    assert list(tmp_path.iterdir()) == []


# ------------------------------------------------------------------ end-to-end build ---------
def _chain_route(method, url, params, data):
    """DrugAge synthetic compounds: TEST_Alpha -> salt of parent with a mechanism; TEST_Beta ->
    not in PubChem; TEST_Gamma -> in PubChem but not in ChEMBL."""
    if url.endswith("/compound/name/cids/JSON"):
        cid = {"TEST_Alpha": 222, "TEST_Gamma": 111}.get(data["name"])
        return (200, {"IdentifierList": {"CID": [cid]}}) if cid else (404, {})
    if "/compound/cid/property/" in url:
        return pubchem_route(method, url, params, data)
    if "chembl" in url:
        return chembl_route(method, url, params, data)
    return reactome_route(method, url, params, data)


def test_full_chain_build(lab_home):
    from conftest import make_snapshot

    from longevity_lab import config, queries
    from longevity_lab.build import build

    make_snapshot(lab_home)  # DrugAge snapshot 20260101T000000Z
    fc = FakeClient(_chain_route)
    pc = pubchem.fetch([("test_alpha", "TEST_Alpha"), ("test_beta", "TEST_Beta"),
                        ("test_gamma", "TEST_Gamma")], config.raw_dir("pubchem"),
                       {"drugage": "20260101T000000Z"}, client=fc)
    ci = pubchem.parse(pc)
    comps = [(r.compound_key, r.query_name, r.inchikey if isinstance(r.inchikey, str) else None)
             for r in ci.itertuples()]
    ch = chembl.fetch(comps, config.raw_dir("chembl"), {"pubchem": pc.name}, client=fc)
    accs = chembl.parse(ch)["target_components"]["accession"].tolist()
    reactome.fetch(accs, config.raw_dir("reactome"), {"chembl": ch.name}, client=fc)

    res = build()
    checks = {r.check_id: r for r in res.results}
    assert checks["pubchem.provenance_chain"].passed
    assert checks["chembl.provenance_chain"].passed
    assert checks["reactome.provenance_chain"].passed
    assert not checks["pubchem.multi_component"].passed          # TEST_Alpha matched a salt
    assert checks["pubchem.multi_component"].example_record_ids == [1]
    assert "1 have >= 1 curated mechanism" in checks["chembl.coverage"].message

    con = queries.connect()
    m = con.execute("SELECT compound_key, parent_chembl_id, target_name FROM "
                    "compound_mechanisms").fetchall()
    assert m == [("test_alpha", "CHEMBL_T2", "TEST kinase")]  # salt resolved to parent
    pw = con.execute("SELECT compound_key, accession, pathway_name, top_level_pathways "
                     "FROM compound_pathways").fetchall()
    assert pw == [("test_alpha", "TESTP1", "TEST Leaf pathway",
                   "TEST Metabolism; TEST Signal Transduction")]
    assert {s["source"] for s in queries.snapshots(con)} == {
        "drugage", "pubchem", "chembl", "reactome"}

    t = queries.target_overview(con).iloc[0]
    assert (t["target_name"], t["n_compounds"], t["n_compounds_sig_increase"]) == (
        "TEST kinase", 1, 1)  # TEST_Alpha has a significant +10 % record (row 1)
    assert queries.annotation_coverage(con)["with_mechanism"] == 1
    assert len(queries.compound_pathways(con, "TEST_Alpha")) == 1

    from pathlib import Path

    from streamlit.testing.v1 import AppTest

    app = str(Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py")
    at = AppTest.from_file(app, default_timeout=60).run()
    assert not at.exception
    assert at.selectbox(key="mech_compound").value == "TEST_Alpha"
    assert any("多个组分" in w.value for w in at.warning)  # salt warning shown
    assert any("CHEMBL_T2" in m.value for m in at.markdown)


def test_chain_mismatch_warns(lab_home):
    from conftest import make_snapshot

    from longevity_lab import config
    from longevity_lab.build import build

    make_snapshot(lab_home)
    pubchem.fetch([("test_alpha", "TEST_Alpha")], config.raw_dir("pubchem"),
                  {"drugage": "SOME_OTHER_SNAPSHOT"}, client=FakeClient(_chain_route))
    r = {x.check_id: x for x in build().results}["pubchem.provenance_chain"]
    assert not r.passed and r.severity == "warning" and "SOME_OTHER_SNAPSHOT" in r.message


def test_synonym_fallback_flags_structure_mismatch():
    import pandas as pd

    from longevity_lab.annotations import resolve_compound_chembl

    ci = pd.DataFrame({"compound_key": ["a", "b", "c"], "inchikey": ["K1", "K_PUBCHEM", None],
                       "match_status": ["unique", "unique", "not_found"]})
    mols = pd.DataFrame({"inchikey": ["K1"], "molecule_chembl_id": ["M1"],
                         "parent_chembl_id": ["P1"]})
    syn = pd.DataFrame({"compound_key": ["b", "c", "a"], "synonym_status": ["unique"] * 3,
                        "parent_chembl_id": ["P2", "P3", "P_IGNORED"]})
    cc = resolve_compound_chembl(ci, mols, syn).set_index("compound_key")
    assert cc.loc["a", "match_method"] == "inchikey" and cc.loc["a", "parent_chembl_id"] == "P1"
    assert cc.loc["b", "match_method"] == "chembl_synonym" and cc.loc["b",
                                                                     "pubchem_structure_mismatch"]
    assert not cc.loc["c", "pubchem_structure_mismatch"]  # PubChem never matched: no conflict
