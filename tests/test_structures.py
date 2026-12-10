"""Structure selection and structure reviews on SYNTHETIC data (TEST_ compounds, CIDs
99000000+, ChEMBL ids CHEMBL_TEST*). InChIKeys are made-up strings of the right shape."""

from __future__ import annotations

import json
import tomllib

import pandas as pd
import pytest
from conftest import FakeResponse

from longevity_lab import structures as S
from longevity_lab.sources import pubchem_structure as ps
from longevity_lab.sources.http import Client

K = {  # made-up InChIKeys: same first block = same skeleton
    "salt": "AAAAAAAAAAAAAA-UHFFFAOYSA-N", "parent": "BBBBBBBBBBBBBB-UHFFFAOYSA-N",
    "single": "CCCCCCCCCCCCCC-UHFFFAOYSA-N", "single_stereo": "CCCCCCCCCCCCCC-XXXXXXXXSA-N",
    "wrong": "DDDDDDDDDDDDDD-UHFFFAOYSA-N", "right": "EEEEEEEEEEEEEE-UHFFFAOYSA-N",
    "metal": "FFFFFFFFFFFFFF-UHFFFAOYSA-L", "mix": "GGGGGGGGGGGGGG-UHFFFAOYSA-N",
}


def ci() -> pd.DataFrame:
    rows = [
        # key, name, source, cid, title, inchikey, formula, covalent units
        ("test_salt", "TEST_salt hydrochloride", "drugage", 99000001, "TEST salt HCl",
         K["salt"], "C10H14ClN", 2),
        ("test_single", "TEST_single", "drugage", 99000002, "TEST single", K["single"],
         "C9H12O2", 1),
        ("test_wrong", "TEST_wrong", "drugage", 99000003, "TEST other molecule", K["wrong"],
         "C25H32FN5O3", 1),
        ("test_inorg", "TEST_inorganic", "drugage", 99000004, "TEST chloride", None, "ClNa", 2),
        ("test_metal", "TEST_copper salt", "drugage", 99000005, "TEST copper", K["metal"],
         "C12H22CuO14", 3),
        ("test_mix", "TEST_mixture", "name_lookup", 99000006, "TEST mix", K["mix"],
         "C22H32O4", 2),
        ("test_none", "TEST_unknown", "name_lookup", None, None, None, None, None),
    ]
    df = pd.DataFrame(rows, columns=["compound_key", "query_name", "id_source", "pubchem_cid",
                                     "pubchem_title", "inchikey", "molecular_formula",
                                     "covalent_unit_count"])
    df["match_status"] = ["unique"] * 6 + ["not_found"]
    df["smiles"] = "C"
    return df


STRUCT = {
    "parent": {99000001: 99000011, 99000004: None, 99000005: 99000015, 99000006: None},
    "components": {99000006: [99000021, 99000022]},
    "names": {"TEST_wrong": [99000013]},
    "inchikeys": {K["right"]: [99000013]},
    "descriptions": {99000006: "TEST mix is a mixture of two isomers."},
    "properties": {
        99000011: {"Title": "TEST salt", "MolecularFormula": "C10H13N", "InChIKey": K["parent"],
                   "SMILES": "CN", "CovalentUnitCount": 1},
        99000013: {"Title": "TEST right molecule", "MolecularFormula": "C5H11NO2",
                   "InChIKey": K["right"], "SMILES": "CC(C)C(N)C(=O)O", "CovalentUnitCount": 1},
        99000015: {"Title": "TEST gluconic acid", "MolecularFormula": "C6H12O7",
                   "InChIKey": "HHHHHHHHHHHHHH-UHFFFAOYSA-N", "CovalentUnitCount": 1},
    },
}

CHEMBL = pd.DataFrame([  # molecule id, parent id, inchikey, pref name
    ("CHEMBL_TEST1", "CHEMBL_TEST1", K["parent"], "TEST SALT"),
    ("CHEMBL_TEST2", "CHEMBL_TEST2", K["single_stereo"], "TEST SINGLE"),
    ("CHEMBL_TEST3", "CHEMBL_TEST3", K["right"], "TEST RIGHT"),
], columns=["molecule_chembl_id", "parent_chembl_id", "inchikey", "chembl_pref_name"])
LINKS = pd.DataFrame({"compound_key": ["test_salt", "test_single", "test_wrong"],
                      "molecule_chembl_id": ["CHEMBL_TEST1", "CHEMBL_TEST2", "CHEMBL_TEST3"],
                      "parent_chembl_id": ["CHEMBL_TEST1", "CHEMBL_TEST2", "CHEMBL_TEST3"]})

DOC = """
[[review]]
id = "S01"
compound_name = "TEST_wrong"
issue = "wrong_cid"
conclusion = "drugage_cid_wrong"
decision = "use_cid"
analysis_cid = 99000013
explanation = "TEST"
reviewer = "ai_drafted"
[[review.evidence]]
source = "DRUGAGE"
compound_name = "TEST_wrong"
value = 99000003
[[review.evidence]]
source = "PUBCHEM_CID"
cid = 99000003
field = "MolecularFormula"
value = "C25H32FN5O3"
[[review.evidence]]
source = "PUBCHEM_NAME"
name = "TEST_wrong"
value = [99000013]
[[review.evidence]]
source = "PUBCHEM_INCHIKEY"
inchikey = "EEEEEEEEEEEEEE-UHFFFAOYSA-N"
value = [99000013]
[[review.evidence]]
source = "CHEMBL"
chembl_id = "CHEMBL_TEST3"
field = "pref_name"
value = "TEST RIGHT"

[[review]]
id = "S02"
compound_name = "TEST_mixture"
issue = "mixture"
conclusion = "mixture_no_single_structure"
decision = "exclude"
explanation = "TEST"
reviewer = "user_confirmed"
[[review.evidence]]
source = "PUBCHEM_COMPONENTS"
cid = 99000006
value = [99000022, 99000021]
[[review.evidence]]
source = "PUBCHEM_DESCRIPTION"
cid = 99000006
quote = "a  mixture of two isomers"
[[review.evidence]]
source = "PUBCHEM_PARENT"
cid = 99000006
value = "none"
[[review.evidence]]
source = "PAPER"
paper = "PMID90000001"
quote = "TEST_mixture was fed"
"""


def run(doc: str | None = DOC, struct=STRUCT, papers=None) -> S.Structures:
    return S.evaluate(ci(), LINKS, CHEMBL, struct, tomllib.loads(doc) if doc else None,
                      papers={"PMID90000001": "TEST_mixture was fed to TEST worms."}
                      if papers is None else papers)


def table(res) -> pd.DataFrame:
    return res.tables["compound_structures"].set_index("compound_key")


def checks(res) -> dict:
    return {r.check_id: r for r in res.results}


def test_elements():
    assert S.elements("C12H22CuO14") == {"C", "H", "Cu", "O"} and S.elements(None) == set()


def test_automatic_rules_without_reviews():
    t = table(run(doc=None))
    assert t.loc["test_salt", "structure_status"] == "salt_parent"
    assert t.loc["test_salt", "analysis_cid"] == 99000011
    assert t.loc["test_single", "structure_status"] == "single_component"
    assert t.loc["test_inorg", "structure_status"] == "excluded_inorganic"
    # copper salt: PubChem parent is the organic anion -> NOT used
    m = t.loc["test_metal"]
    assert m.structure_status == "excluded_metal" and "Cu" in m.basis
    assert pd.isna(m.analysis_cid)
    assert t.loc["test_mix", "structure_status"] == "needs_review"
    assert t.loc["test_none", "structure_status"] == "no_structure"


def test_chembl_comparison():
    t = table(run(doc=None))
    assert t.loc["test_salt", "chembl_check"] == "same"                # parent vs ChEMBL
    assert t.loc["test_single", "chembl_check"] == "same_connectivity"  # stereo differs
    assert t.loc["test_wrong", "chembl_check"] == "differs"
    assert t.loc["test_inorg", "chembl_check"] == "no_chembl"
    q = checks(run(doc=None))["structures.review_queue"]
    assert not q.passed and "TEST_wrong" in q.message and "TEST_mixture" in q.message


def test_reviews_decide_and_all_facts_verify():
    res = run()
    c = checks(res)
    assert c["structures.review_schema"].passed and c["structures.evidence"].passed
    assert c["structures.review_queue"].passed
    t = table(res)
    w = t.loc["test_wrong"]
    assert (w.structure_status, w.analysis_cid, w.chembl_check) == ("reviewed", 99000013, "same")
    assert "automatic: single_component" in w.note
    assert t.loc["test_mix", "structure_status"] == "excluded_by_review"
    ev = res.tables["structure_review_evidence"]
    assert set(ev["check"]) == {"verified"} and len(ev) == 9


@pytest.mark.parametrize("old,new", [
    ('value = "C25H32FN5O3"', 'value = "C5H11NO2"'),                 # wrong property
    ('value = 99000003', 'value = 99000013'),                         # wrong DrugAge CID
    ('value = [99000022, 99000021]', 'value = [99000021]'),           # wrong components
    ('quote = "a  mixture of two isomers"', 'quote = "a pure compound"'),
    ('quote = "TEST_mixture was fed"', 'quote = "TEST_mixture was injected"'),
    ('value = "TEST RIGHT"', 'value = "TEST LEFT"'),
])
def test_fact_that_does_not_match_the_records_is_an_error(old, new):
    c = checks(run(DOC.replace(old, new)))["structures.evidence"]
    assert not c.passed and c.severity == "error"


@pytest.mark.parametrize("old,new,needle", [
    ('compound_name = "TEST_mixture"\nissue', 'compound_name = "TEST_nothing"\nissue',
     "not found"),
    ('decision = "exclude"', 'decision = "maybe"', "decision"),
    ('analysis_cid = 99000013', 'analysis_cid = 99000077', "no saved PubChem"),
    ('id = "S02"', 'id = "S01"', "duplicated"),
])
def test_schema_problems(old, new, needle):
    c = checks(run(DOC.replace(old, new)))["structures.review_schema"]
    assert not c.passed and needle in c.message


def test_missing_snapshots_are_not_verified():
    res = run(struct=None, papers={})
    c = checks(res)
    assert c["structures.evidence"].passed and "not checkable" in c["structures.evidence"].message
    assert table(run(doc=None, struct=None)).loc["test_salt", "structure_status"] == \
        "needs_review"


def test_sources_to_fetch(tmp_path):
    p = tmp_path / "s.toml"
    p.write_text(DOC)
    need = S.sources_to_fetch(p)
    assert need["names"] == ["TEST_wrong"] and need["papers"] == ["PMID90000001"]
    assert need["descriptions"] == [99000006] and 99000013 in need["cids"]


# ---------------------------------------------------------------- pubchem_structure source

def _view(heading: str, strings: list[str]) -> bytes:
    return json.dumps({"Record": {"Section": [{"TOCHeading": "Names", "Section": [
        {"TOCHeading": heading, "Information": [
            {"Value": {"StringWithMarkup": [{"String": s} for s in strings]}}]}]}]}}).encode()


class Session:
    def __init__(self):
        self.headers, self.calls = {}, []

    def _resp(self, url, params):
        self.calls.append(url)
        if "pug_view" in url:
            cid = int(url.split("/compound/")[1].split("/")[0])
            if params["heading"] == "Parent Compound":
                return FakeResponse(_view("Parent Compound", ["CID 99000011 (TEST salt)"])) \
                    if cid == 99000001 else FakeResponse(b'{"Fault": {}}', status=404)
            return FakeResponse(_view("Record Description", ["TEST mix is a mixture."]))
        if "cids_type" in str(params):
            return FakeResponse(json.dumps({"IdentifierList": {"CID": [99000021]}}).encode())
        if "/inchikey/" in url:
            return FakeResponse(b'{"Fault": {}}', status=404)
        if "/property/" in url:
            return FakeResponse(json.dumps({"PropertyTable": {"Properties": [
                {"CID": 99000011, "Title": "TEST salt", "CovalentUnitCount": 1}]}}).encode())
        return FakeResponse(json.dumps({"IdentifierList": {"CID": [99000013]}}).encode())

    def get(self, url, params=None, timeout=None):
        return self._resp(url, params or {})

    def post(self, url, data=None, timeout=None):
        return self._resp(url, data or {})


def test_pubchem_structure_fetch_and_parse(tmp_path):
    client = Client(session=Session(), delay=0, backoff=0)
    snap = ps.fetch([99000001, 99000004], tmp_path, {"pubchem": "TEST"}, names=["TEST_wrong"],
                    inchikeys=[K["right"]], descriptions=[99000006], client=client)
    m = json.loads((snap / "manifest.json").read_text())
    assert m["derived_from"] == {"pubchem": "TEST"} and m["n_failed_requests"] == 0
    d = ps.parse(snap)
    assert d["parent"] == {99000001: 99000011, 99000004: None}  # 404 = no parent, not error
    assert d["components"][99000001] == [99000021]
    assert d["names"] == {"TEST_wrong": [99000013]} and d["inchikeys"] == {K["right"]: []}
    assert "mixture" in d["descriptions"][99000006]
    assert d["properties"][99000011]["Title"] == "TEST salt"


# ---------------------------------------------------------------- DrugAge-name check

def test_name_check_classifies_synonym_matches():
    c = ci()
    c["title_matches"] = [False, True, False, True, True, False, None]
    struct = {**STRUCT, "names": {"TEST_salt hydrochloride": [99000031],   # other skeleton
                                  "TEST_wrong": [99000013]}}            # same as review CID
    struct["properties"] = {**STRUCT["properties"], 99000031: {
        "Title": "TEST other", "InChIKey": "ZZZZZZZZZZZZZZ-UHFFFAOYSA-N"}}
    res = S.evaluate(c, LINKS, CHEMBL, struct, None, papers={})
    t = table(res)
    assert t.loc["test_salt", "name_check"] == "points_elsewhere"
    assert t.loc["test_single", "name_check"] == "title_matches"
    assert t.loc["test_wrong", "name_check"] == "points_elsewhere"  # lookup -> 99000013 != 99000003
    assert t.loc["test_mix", "name_check"] == "from_name_lookup"    # not independent
    assert t.loc["test_none", "name_check"] == "not_applicable"
    q = checks(res)["structures.review_queue"]
    assert "TEST_salt hydrochloride" in q.message and "TEST_mixture" in q.message
    # same skeleton (InChIKey first block) is benign: not queued
    struct["properties"][99000031]["InChIKey"] = K["parent"][:14] + "-XXXXXXXXSA-N"
    t2 = table(S.evaluate(c, LINKS, CHEMBL, struct, None, papers={}))
    assert t2.loc["test_salt", "name_check"] == "same_skeleton"
    assert S.names_to_check(c) == ["TEST_mixture", "TEST_salt hydrochloride", "TEST_wrong"]


def test_title_normalisation_keeps_primes_and_signs():
    from longevity_lab.sources.pubchem import _norm

    assert _norm("TEST 3,4'-diol") != _norm("TEST 3',4'-diol")
    assert _norm("(+)-TEST") != _norm("(-)-TEST")
    assert _norm("TEST-alpha  Acid") == _norm("test alpha acid")
