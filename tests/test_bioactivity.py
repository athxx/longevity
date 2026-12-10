"""Phase 6 on SYNTHETIC data: ChEMBL activities (CHEMBL_TEST* ids, PubMed IDs 90000000+),
the ChEMBL release file and the analogue search (TEST_ compounds; simple real SMILES so the
fingerprints behave like real ones)."""

from __future__ import annotations

import gzip
import hashlib
import json
from urllib.parse import parse_qs, urlparse

import duckdb
import pandas as pd
import pytest
from conftest import FakeResponse

from longevity_lab import analogues as AN
from longevity_lab import bioactivity as B
from longevity_lab.sources import chembl_activity, chembl_bulk
from longevity_lab.sources.http import Client

K_A, K_B, K_C = "TESTAAAAAAAAAA-UHFFFAOYSA-N", "TESTBBBBBBBBBB-UHFFFAOYSA-N", \
    "TESTCCCCCCCCCC-UHFFFAOYSA-N"


def structures() -> pd.DataFrame:
    rows = [  # key, name, status, inchikey, smiles, review, chembl id, chembl_check
        ("a", "TEST_A", "single_component", K_A, "CC(C)Cc1ccc(C(C)C(=O)O)cc1", None, None,
         "same"),
        ("b", "TEST_B", "salt_parent", K_B, "Cc1ccc(C(=O)O)cc1", None, None, "same"),
        ("c", "TEST_C", "reviewed", "TESTTAUTOMER00-UHFFFAOYSA-N", "CCO", "S90",
         "CHEMBL_TEST_C", "differs"),
        ("d", "TEST_D", "single_component", "TESTSTEREO0000-UHFFFAOYSA-N", "CCN", None,
         "CHEMBL_TEST_D", "same_connectivity"),
        ("e", "TEST_E", "single_component", "TESTNONE000000-UHFFFAOYSA-N", "CCC", None, None,
         "no_chembl"),
        ("f", "TEST_F", "excluded_by_review", K_C, None, "S91", None, "not_applicable"),
        ("g", "TEST_G", "single_component", K_C, "CCCl", None, None, "same"),
    ]
    return pd.DataFrame(rows, columns=["compound_key", "compound_name", "structure_status",
                                       "analysis_inchikey", "analysis_smiles", "review_id",
                                       "molecule_chembl_id", "chembl_check"]).assign(
        analysis_cid=range(99000001, 99000008))


REVIEWS = pd.DataFrame({"review_id": ["S90", "S91"],
                        "conclusion": ["same_compound_other_representation", "uncertain"]})


def mol(cid, key, parent=None, name=None):
    return {"molecule_chembl_id": cid, "pref_name": name, "max_phase": "4.0" if name else None,
            "molecule_structures": {"standard_inchi_key": key},
            "molecule_hierarchy": {"parent_chembl_id": parent or cid}}


MOLS = [mol("CHEMBL_TEST_A", K_A, name="TEST A"),
        mol("CHEMBL_TEST_B", K_B),
        mol("CHEMBL_TEST_G1", K_C), mol("CHEMBL_TEST_G2", K_C)]  # one key, two parents


def act(i, parent, target, pchembl, value, **kw):
    return {"activity_id": i, "parent_molecule_chembl_id": parent, "molecule_chembl_id": parent,
            "assay_chembl_id": f"CHEMBL_TEST_ASSAY{i % 2}", "assay_type": "B",
            "target_chembl_id": target, "target_pref_name": f"TEST target {target[-1]}",
            "target_organism": "Homo sapiens", "standard_type": "IC50", "standard_relation": "=",
            "standard_value": value, "standard_units": "nM", "pchembl_value": pchembl,
            "data_validity_comment": None, "potential_duplicate": 0,
            "document_chembl_id": "CHEMBL_TEST_DOC1", "document_year": 2001, **kw}


ACTS = [act(1, "CHEMBL_TEST_A", "CHEMBL_TEST_T1", "7.00", "100"),
        act(2, "CHEMBL_TEST_A", "CHEMBL_TEST_T1", "8.00", "10"),
        act(3, "CHEMBL_TEST_A", "CHEMBL_TEST_T2", "5.00", "10000",
            data_validity_comment="Outside typical range"),
        act(4, "CHEMBL_TEST_C", "CHEMBL_TEST_T1", "6.00", "1000", potential_duplicate=1),
        act(5, "CHEMBL_TEST_C", "CHEMBL_TEST_T1", "9.00", "50")]  # 50 nM is pChEMBL 7.3, not 9
TARGETS = [{"target_chembl_id": "CHEMBL_TEST_T1", "target_type": "SINGLE PROTEIN",
            "organism": "Homo sapiens", "target_components": [
                {"accession": "PTEST1", "target_component_synonyms": [
                    {"component_synonym": "TESTG1", "syn_type": "GENE_SYMBOL"}]}]},
           {"target_chembl_id": "CHEMBL_TEST_T2", "target_type": "SINGLE PROTEIN",
            "organism": "Homo sapiens", "target_components": []}]
ASSAYS = [{"assay_chembl_id": "CHEMBL_TEST_ASSAY0", "confidence_score": 9},
          {"assay_chembl_id": "CHEMBL_TEST_ASSAY1", "confidence_score": 9}]
DOCS = [{"document_chembl_id": "CHEMBL_TEST_DOC1", "pubmed_id": 90000001}]


class ChemblSession:
    """Answers ChEMBL list resources from the fixtures above; records every request."""
    headers: dict = {}

    def __init__(self):
        self.calls = []

    def get(self, url, params=None, timeout=None):
        u = urlparse(url)
        q = {**{k: v[0] for k, v in parse_qs(u.query).items()}, **(params or {})}
        self.calls.append((u.path, q))
        res = u.path.rsplit("/", 1)[-1].removesuffix(".json")
        if res == "status":
            return FakeResponse(json.dumps({"chembl_db_version": "ChEMBL_TEST"}).encode())
        data = {"molecule": ("molecules", MOLS, "molecule_structures__standard_inchi_key__in",
                             lambda m: m["molecule_structures"]["standard_inchi_key"]),
                "activity": ("activities", ACTS, "parent_molecule_chembl_id__in",
                             lambda a: a["parent_molecule_chembl_id"]),
                "assay": ("assays", ASSAYS, "assay_chembl_id__in", lambda a: a["assay_chembl_id"]),
                "target": ("targets", TARGETS, "target_chembl_id__in",
                           lambda t: t["target_chembl_id"]),
                "document": ("documents", DOCS, "document_chembl_id__in",
                             lambda d: d["document_chembl_id"])}[res]
        key, items, field, get = data
        want = set(q[field].split(","))
        body = {key: [x for x in items if get(x) in want], "page_meta": {"next": None}}
        return FakeResponse(json.dumps(body).encode())


@pytest.fixture
def snap(tmp_path):
    session = ChemblSession()
    keys, extra = B.fetch_inputs({"compound_structures": structures(),
                                  "structure_reviews": REVIEWS})
    d = chembl_activity.fetch(keys, extra, tmp_path, {"pubchem_structure": "T"},
                              Client(session=session, delay=0, backoff=0))
    return d, session


def test_resolve_uses_reviewed_structure_never_guesses():
    m = B.resolve(structures(), REVIEWS, MOLS).set_index("compound_key")
    assert m.loc["a", "match_method"] == "analysis_inchikey"
    assert m.loc["a", "parent_chembl_id"] == "CHEMBL_TEST_A" and m.loc["a", "max_phase"] == 4
    assert m.loc["c", "match_method"] == "review_same_compound"  # tautomer accepted by review
    assert m.loc["d", "match_method"] == "stereo_differs"  # another stereoisomer: not used
    assert pd.isna(m.loc["d", "parent_chembl_id"])
    assert m.loc["e", "match_method"] == "not_in_chembl"
    assert m.loc["g", "match_method"] == "ambiguous" and pd.isna(m.loc["g", "parent_chembl_id"])
    assert "f" not in m.index  # excluded structures are never looked up


def test_fetch_saves_raw_and_traces(snap):
    d, session = snap
    m = json.loads((d / "manifest.json").read_text())
    assert m["counts"]["activities"] == 5 and m["n_failed_requests"] == 0
    assert "CHEMBL_TEST_C" in m["queried_parents"]  # review-accepted parent is queried
    act_calls = [q for p, q in session.calls if p.endswith("/activity.json")]
    assert act_calls and all(q["pchembl_value__isnull"] == "false" and "only" in q
                             for q in act_calls)
    a = B.activities(chembl_activity.read(d)).set_index("activity_id")
    assert a.loc[1, "pubmed_id"] == 90000001 and a.loc[1, "confidence_score"] == 9
    assert a.loc[1, "raw_line"] >= 1 and a.loc[1, "target_type"] == "SINGLE PROTEIN"
    assert not a.loc[3, "usable"] and not a.loc[4, "usable"] and a.loc[1, "usable"]


def test_checks_and_views(snap):
    d, _ = snap
    raw = chembl_activity.read(d)
    mols = B.resolve(structures(), REVIEWS, raw["molecules"])
    acts = B.activities(raw)
    m = json.loads((d / "manifest.json").read_text())
    mech = pd.DataFrame({"parent_chembl_id": ["CHEMBL_TEST_A"],
                         "target_chembl_id": ["CHEMBL_TEST_T1"]})
    c = {r.check_id: r for r in B.checks(mols, acts, m, mech)}
    assert not c["bioactivity.pchembl"].passed and "5" in c["bioactivity.pchembl"].message
    assert c["bioactivity.queried"].passed and c["bioactivity.requests"].passed
    assert "1/1 curated" in c["bioactivity.mechanism_targets"].message
    m2 = {**m, "queried_parents": ["CHEMBL_TEST_A"]}  # review added a parent after the fetch
    assert not {r.check_id: r for r in B.checks(mols, acts, m2, mech)}[
        "bioactivity.queried"].passed

    con = duckdb.connect()
    tables = {"compound_activity_molecules": mols, "chembl_activities": acts,
              "activity_target_genes": B.target_genes(raw), "chembl_mechanisms": mech,
              "genage_human": pd.DataFrame({"symbol": ["TESTG1"], "genage_id": [9001],
                                            "why": ["functional"]}),
              "cellage": pd.DataFrame({"gene_symbol": ["TESTX"], "senescence_effect": ["x"]})}
    for name, df in tables.items():
        con.register("_d", df)
        con.execute(f"CREATE TABLE {name} AS SELECT * FROM _d")
        con.unregister("_d")
    for name, sql in B.VIEWS.items():
        con.execute(f"CREATE VIEW {name} AS {sql}")
    t = con.execute("SELECT * FROM compound_target_activity ORDER BY compound_key").df()
    a1 = t[(t.compound_key == "a") & (t.target_chembl_id == "CHEMBL_TEST_T1")].iloc[0]
    assert a1.n_activities == 2 and a1.median_pchembl == 7.5 and a1.is_mechanism_target
    assert not ((t.compound_key == "a") & (t.target_chembl_id == "CHEMBL_TEST_T2")).any()
    g = con.execute("SELECT * FROM compound_activity_ageing_genes").df()
    assert set(g["gene_symbol"]) == {"TESTG1"} and g["in_genage_human"].all()


class FlakySession(ChemblSession):
    """HTTP 500 for activity requests where ``fail(parent_ids, n_th_request_for_them)``."""

    def __init__(self, fail):
        super().__init__()
        self.fail, self.seen = fail, {}

    def get(self, url, params=None, timeout=None):
        if url.endswith("/activity.json") and params:
            ids = tuple(sorted(params["parent_molecule_chembl_id__in"].split(",")))
            self.seen[ids] = self.seen.get(ids, 0) + 1
            if self.fail(ids, self.seen[ids]):
                return FakeResponse(b"server error", status=500)
        return super().get(url, params, timeout)


def flaky_fetch(tmp_path, fail):
    keys, extra = B.fetch_inputs({"compound_structures": structures(),
                                  "structure_reviews": REVIEWS})
    session = FlakySession(fail)
    d = chembl_activity.fetch(keys, extra, tmp_path, {"pubchem_structure": "T"},
                              Client(session=session, delay=0, backoff=0, retries=0),
                              retry_wait=0)
    m = json.loads((d / "manifest.json").read_text())
    return d, m, B.activities(chembl_activity.read(d)), session


def test_failed_batch_is_split_and_retried(tmp_path):
    # Every multi-parent batch fails; TEST_C alone fails once more, then succeeds after the wait.
    d, m, acts, session = flaky_fetch(
        tmp_path, lambda ids, n: len(ids) > 1 or (ids == ("CHEMBL_TEST_C",) and n == 1))
    assert m["n_failed_requests"] == 0 and m["counts"]["activities"] == 5
    assert acts["activity_id"].is_unique  # superseded attempts are not read back
    assert session.seen[("CHEMBL_TEST_C",)] == 2
    sup = m["superseded_attempts"]
    assert sup["n_responses"] > 0
    saved = [json.loads(x) for x in (d / sup["file"]).read_text().splitlines()]
    assert len(saved) == sup["n_responses"] and all(r["status"] != 200 for r in saved)


def test_persistent_failure_stays_visible(tmp_path):
    _, m, acts, _ = flaky_fetch(tmp_path, lambda ids, n: "CHEMBL_TEST_C" in ids)
    assert m["n_failed_requests"] == 1  # the final single-parent attempt
    assert set(acts["parent_chembl_id"]) == {"CHEMBL_TEST_A"}
    c = {r.check_id: r for r in B.checks(B.resolve(structures(), REVIEWS, MOLS), acts, m,
                                         pd.DataFrame(columns=["parent_chembl_id",
                                                               "target_chembl_id"]))}
    assert not c["bioactivity.requests"].passed


def test_load_without_snapshot_is_empty(lab_home):
    out = B.load({"compound_structures": structures()}, [])
    assert all(df.empty for df in out.tables.values())


# ---------------------------------------------------------------- ChEMBL release file

CHEMREPS = [("CHEMBL_TEST1", "CC(C)Cc1ccc(C(C)C(=O)O)cc1", K_A),  # = query TEST_A
            ("CHEMBL_TEST2", "CC(C)Cc1ccc(C(C)C(=O)OC)cc1", "TESTMETHYL0000-UHFFFAOYSA-N"),
            ("CHEMBL_TEST3", "CC(C)Cc1ccc(C(C)C(=O)O)cc1.[Na+]", "TESTSALT000000-UHFFFAOYSA-N"),
            ("CHEMBL_TEST4", "CCCCCCCCCCCC", "TESTALKANE0000-UHFFFAOYSA-N"),
            ("CHEMBL_TEST5", "C1CC(", "TESTBROKEN0000-UHFFFAOYSA-N"),
            ("CHEMBL_TEST6", "CC(C)Cc1ccc(C(C)C(=O)[O-])cc1", "TESTAAAAAAAAAA-UHFFFAOYSA-M"),
            ("CHEMBL_TEST7", "CC(C)CCc1ccc(C(C)C(=O)O)cc1", "TESTHOMOLOG000-UHFFFAOYSA-N")]


def chemreps_gz(rows=CHEMREPS) -> bytes:
    lines = ["\t".join(chembl_bulk.COLUMNS)] + [f"{c}\t{s}\tInChI=1S/TEST\t{k}"
                                                for c, s, k in rows]
    return gzip.compress(("\n".join(lines) + "\n").encode())


class FtpSession:
    headers: dict = {}

    def __init__(self, body: bytes, sha: str | None = None):
        self.body = body
        self.sha = sha or hashlib.sha256(body).hexdigest()

    def get(self, url, params=None, timeout=None):
        name = url.rsplit("/", 1)[-1]
        if name == "checksums.txt":
            return FakeResponse(f"SHA256\tfile\n\n{self.sha}\tchembl_99_chemreps.txt.gz\n"
                                f"{'0' * 64}\tchembl_99_sqlite.tar.gz\n".encode())
        if name == "chembl_99_chemreps.txt.gz":
            return FakeResponse(self.body)
        return FakeResponse(b"TEST licence text")


def test_bulk_fetch_verifies_official_checksum(tmp_path):
    d = chembl_bulk.fetch(tmp_path, Client(session=FtpSession(chemreps_gz()), delay=0))
    m = json.loads((d / "manifest.json").read_text())
    assert m["sha256_verified"] and m["release"]["chembl_db_version"] == "ChEMBL_99"
    assert {f["name"] for f in m["files"]} == {"chembl_99_chemreps.txt.gz", "checksums.txt",
                                               "LICENSE", "REQUIRED.ATTRIBUTION"}
    with pytest.raises(chembl_bulk.FetchError):
        chembl_bulk.fetch(tmp_path / "bad", Client(session=FtpSession(chemreps_gz(), "f" * 64),
                                                   delay=0))
    assert not (tmp_path / "bad").exists() or not any((tmp_path / "bad").iterdir())


def clean_rows() -> pd.DataFrame:
    rows = []
    for key, name, pmids in (("a", "TEST_A", [90000001, 90000002]), ("b", "TEST_B", [90000003])):
        for p in pmids:
            rows.append({"compound_key": key, "compound_name": name, "pubmed_id": p,
                         "avg_lifespan_significance": "significant",
                         "avg_lifespan_change_pct": 12.0, "species": "Caenorhabditis elegans",
                         "snapshot_id": "T"})
    rows.append({**rows[0], "pubmed_id": 90000009, "avg_lifespan_change_pct": -3.0})
    return pd.DataFrame(rows)


def test_query_rule_needs_two_papers():
    q = AN.query_compounds(clean_rows(), structures())
    assert q["compound_key"].tolist() == ["a"]  # TEST_B: only one paper
    assert (q.loc[0, "n_papers_increase"], q.loc[0, "n_papers_decrease"]) == (2, 1)


def test_analogue_search_and_build(lab_home):
    from longevity_lab import config

    bulk = chembl_bulk.fetch(config.raw_dir(chembl_bulk.SOURCE),
                             Client(session=FtpSession(chemreps_gz()), delay=0))
    out = AN.run(clean_rows(), structures(), bulk, {"pubchem_structure": "T"}, workers=1,
                 names=False)
    m = json.loads((out / "manifest.json").read_text())
    assert m["counts"]["n_multi_component_skipped"] == 1 and m["counts"]["n_parse_failed"] == 1
    assert m["queries_in_chemreps"] == {K_A: "CHEMBL_TEST1"}
    ci = pd.DataFrame({"compound_key": ["b"], "inchikey": ["TESTMETHYL0000-UHFFFAOYSA-N"]})
    res = AN.load(clean_rows(), {"compound_structures": structures()},
                  {"compound_identifiers": ci})
    h = res.tables["compound_analogues"].set_index("chembl_id")
    assert "CHEMBL_TEST4" not in h.index  # dissimilar
    assert h.loc["CHEMBL_TEST1", "tanimoto"] == 1 and h.loc["CHEMBL_TEST1", "rank"] == 1
    assert h.loc["CHEMBL_TEST1", "drugage_status"] == "in_drugage"
    assert h.loc["CHEMBL_TEST6", "drugage_status"] == "same_skeleton_as_drugage"
    # the methyl ester is TEST_B's (synthetic) record InChIKey -> counted as in DrugAge
    assert h.loc["CHEMBL_TEST2", "drugage_match"] == "TEST_B"
    c = {r.check_id: r for r in res.results}
    assert c["analogues.checksums"].passed and c["analogues.self_match"].passed
    assert c["analogues.inputs"].passed
    assert res.tables["analogue_queries"].loc[0, "found_itself"]
    assert h.loc["CHEMBL_TEST7", "drugage_status"] == "not_in_drugage"  # a new analogue
    assert 0.6 <= h.loc["CHEMBL_TEST7", "tanimoto"] < 1


def test_query_uses_chembl_drawing_of_same_compound(lab_home):
    """Two tautomer drawings of one molecule (same InChIKey) have low Morgan similarity
    (biguanide: ~0.36); the query must be fingerprinted with ChEMBL's drawing."""
    from longevity_lab import config

    cs = structures()
    cs.loc[cs["compound_key"] == "a", "analysis_smiles"] = "CN(C)C(=N)N=C(N)N"
    rows = [("CHEMBL_TEST1", "CN(C)C(=N)NC(=N)N", K_A)]
    bulk = chembl_bulk.fetch(config.raw_dir(chembl_bulk.SOURCE),
                             Client(session=FtpSession(chemreps_gz(rows)), delay=0))
    out = AN.run(clean_rows(), cs, bulk, {"pubchem_structure": "T"}, workers=1, names=False)
    q = json.loads((out / "queries.json").read_text())[0]
    assert q["search_smiles_source"] == "chembl" and q["search_smiles"] == rows[0][1]
    res = AN.load(clean_rows(), {"compound_structures": cs}, {})
    assert res.tables["analogue_queries"].loc[0, "found_itself"]
