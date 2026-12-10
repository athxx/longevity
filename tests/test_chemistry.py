"""RDKit descriptors / similarity on SYNTHETIC rows (TEST_ names, CIDs 99000000+). The SMILES
are simple real molecules so the expected values are textbook numbers."""

from __future__ import annotations

import pandas as pd
import pytest

from longevity_lab import charts
from longevity_lab import chemistry as C


def structures() -> pd.DataFrame:
    rows = [  # key, name, status, cid, smiles, PubChem formula
        ("t1", "TEST_benzoic", "single_component", 99000001, "OC(=O)c1ccccc1", "C7H6O2"),
        ("t2", "TEST_toluic", "salt_parent", 99000002, "Cc1ccc(C(=O)O)cc1", "C8H8O2"),
        ("t3", "TEST_ethanol", "reviewed", 99000003, "CCO", "C2H6O"),
        ("t4", "TEST_cation", "single_component", 99000004, "C[N+](C)(C)C", "C4H12N+"),
        ("t5", "TEST_excluded", "excluded_by_review", 99000005, "CCCC", "C4H10"),
        ("t6", "TEST_broken", "single_component", 99000006, "C1CC(", "C3H5"),
        ("t7", "TEST_wrongformula", "single_component", 99000007, "CCN", "C2H8N2"),
    ]
    df = pd.DataFrame(rows, columns=["compound_key", "compound_name", "structure_status",
                                     "analysis_cid", "analysis_smiles", "analysis_formula"])
    return df


PROPS = {99000001: {"XLogP": 1.9, "TPSA": 37.3, "HBondDonorCount": 1, "HBondAcceptorCount": 2,
                    "RotatableBondCount": 1, "ExactMass": "122.036779430"}}


@pytest.fixture(scope="module")
def chem():
    return C.compute(structures(), PROPS)


def test_only_usable_structures(chem):
    d = chem.tables["compound_descriptors"].set_index("compound_key")
    assert "t5" not in d.index  # excluded_by_review: never computed on
    assert set(d.index) == {"t1", "t2", "t3", "t4", "t6", "t7"}


def test_textbook_values(chem):
    d = chem.tables["compound_descriptors"].set_index("compound_key")
    b = d.loc["t1"]
    assert b.rdkit_formula == "C7H6O2" and b.formula_matches
    assert b.mol_wt == pytest.approx(122.12, abs=0.01)
    assert b.tpsa == pytest.approx(37.3, abs=0.01) and (b.hbd, b.hba) == (1, 1)
    assert b.murcko_scaffold == "c1ccccc1" and b.lipinski_violations == 0
    assert d.loc["t4", "formal_charge"] == 1 and d.loc["t4", "formula_matches"]
    assert pd.isna(d.loc["t3", "murcko_scaffold"])  # no ring -> no scaffold
    assert b.pubchem_xlogp == 1.9 and b.pubchem_exact_mass == pytest.approx(122.0368)


def test_checks(chem):
    c = {r.check_id: r for r in chem.results}
    assert not c["chemistry.parse"].passed and "TEST_broken" in c["chemistry.parse"].message
    f = c["chemistry.formula"]
    assert not f.passed and "TEST_wrongformula" in f.message
    assert "TPSA: 1/1 within 1" in c["chemistry.pubchem_agreement"].message
    assert "1/1 when S and P are counted" in c["chemistry.pubchem_agreement"].message


def test_similarity_and_space(chem):
    s = chem.tables["compound_similarity"]
    top = s[(s["compound_key"] == "t1") & (s["rank"] == 1)].iloc[0]
    assert top.neighbour_name == "TEST_toluic" and top.same_scaffold
    assert 0 < top.tanimoto < 1
    assert (s["compound_key"] != s["neighbour_key"]).all()  # never its own neighbour
    sp = chem.tables["chemical_space"]
    assert len(sp) == 5 and sp[["pc1", "pc2"]].notna().all().all()


def test_empty_and_chart(chem):
    e = C.compute(structures().iloc[0:0])
    assert all(t.empty for t in e.tables.values())
    sp = chem.tables["chemical_space"].merge(
        chem.tables["compound_descriptors"][["compound_key", "mol_wt", "clogp", "tpsa"]])
    spec = charts.chemical_space_scatter(sp, ["TEST_benzoic"]).to_dict()
    assert spec["layer"][0]["mark"]["type"] == "circle" and len(spec["layer"]) == 2


def test_pubchem_descriptors_fetch_and_parse(tmp_path):
    import json

    from conftest import FakeResponse

    from longevity_lab.sources import pubchem_descriptors as pd_src
    from longevity_lab.sources.http import Client

    class Session:
        headers: dict = {}

        def post(self, url, data=None, timeout=None):
            cids = [int(c) for c in data["cid"].split(",")]
            return FakeResponse(json.dumps({"PropertyTable": {"Properties": [
                {"CID": c, "TPSA": 37.3, "XLogP": 1.9} for c in cids]}}).encode())

    snap = pd_src.fetch([99000002, 99000001, 99000001], tmp_path, {"pubchem_structure": "T"},
                        Client(session=Session(), delay=0, backoff=0))
    m = json.loads((snap / "manifest.json").read_text())
    assert m["n_cids"] == 2 and m["derived_from"] == {"pubchem_structure": "T"}
    assert pd_src.parse(snap)[99000001]["TPSA"] == 37.3
