"""Checks against the real, locally downloaded DrugAge snapshot and built database.

Skipped automatically when the data has not been fetched/built (e.g. on a fresh clone).
Run explicitly with:  uv run pytest -m realdata
"""

import os

import duckdb
import pytest

from longevity_lab import config
from longevity_lab.provenance import list_snapshots, read_manifest, verify_checksums
from longevity_lab.sources import drugage
from longevity_lab.validate import has_errors, validate_raw

pytestmark = pytest.mark.realdata


@pytest.fixture(scope="module")
def real():
    for v in ("LONGEVITY_LAB_HOME", "LONGEVITY_LAB_DB"):
        if os.environ.get(v):
            pytest.skip(f"{v} is set")
    snaps = list_snapshots(config.raw_dir("drugage"))
    if not snaps or not config.db_path().is_file():
        pytest.skip("real DrugAge data not fetched/built")
    return snaps[-1], duckdb.connect(str(config.db_path()), read_only=True)


def test_raw_snapshot_integrity(real):
    snap, _ = real
    m = read_manifest(snap)
    assert verify_checksums(snap, m) == []
    assert m["download_url"] == "https://genomics.senescence.info/drugs/dataset.zip"
    assert m["bundled_release"]["build"] is not None


def test_raw_validates_without_errors(real):
    snap, _ = real
    raw, fmt = drugage.load_raw(snap)
    doc = drugage.load_json_doc(snap / drugage.JSON_NAME) if fmt == "json" else None
    assert not has_errors(validate_raw(raw, read_manifest(snap), snap, fmt=fmt, json_doc=doc))


def test_database_matches_raw(real):
    snap, con = real
    n_raw = len(drugage.load_raw(snap)[0])
    assert con.execute("SELECT count(*) FROM drugage").fetchone()[0] == n_raw
    assert con.execute("SELECT count(*) FROM drugage_raw").fetchone()[0] == n_raw
    assert con.execute("SELECT DISTINCT snapshot_id FROM drugage").fetchall() == [(snap.name,)]
    assert con.execute("""SELECT count(*) FROM validation_results
                          WHERE severity = 'error' AND NOT passed""").fetchone()[0] == 0


def test_every_record_traces_to_a_pubmed_id(real):
    _, con = real
    assert con.execute("SELECT count(*) FROM drugage WHERE pubmed_id IS NULL").fetchone()[0] == 0


def test_json_feed_used_when_available(real):
    snap, con = real
    if not (snap / drugage.JSON_NAME).is_file():
        pytest.skip("snapshot has no JSON feed")
    assert con.execute("SELECT drugage_format FROM build_info").fetchone()[0] == "json"
    n_ids = con.execute("SELECT count(DISTINCT drugage_id) FROM drugage").fetchone()[0]
    assert n_ids == con.execute("SELECT count(*) FROM drugage").fetchone()[0]


@pytest.fixture(scope="module")
def real_itp(real):
    con = real[1]
    if con.execute("SELECT count(*) FROM itp_mice").fetchone()[0] == 0:
        pytest.skip("ITP data not fetched/built")
    return con


def test_itp_miller2011_reproduction(real_itp):
    """Regression guard for the reproduction of Miller et al. 2011 Table 2 (C2006).

    Known state (snapshot 20261210T030749Z): every median except the UT male control is
    reproduced within rounding; P90s are not (the deposited data were updated after the
    paper's analysis date). If MPD revises the data, this test tells us what changed.
    """
    rep = real_itp.execute("SELECT * FROM itp_reproduction WHERE reference = ?",
                           ["miller2011_table2"]).df()
    medians = rep[rep["statistic"].isin(["control_median", "treated_median"])]
    bad = {(r.sex, r.site, r.statistic) for r in medians.itertuples() if not r.matches}
    assert bad == {("m", "UT", "control_median")}
    f = rep[(rep["sex"] == "f") & rep["statistic"].str.contains("median")]
    assert f["matches"].all()  # female result fully reproduced


def test_itp_counts_and_checks(real_itp):
    n = real_itp.execute("""SELECT count(*), count(DISTINCT cohort), sum(event)
                            FROM itp_mice""").fetchone()
    assert n[0] > 30000 and n[1] >= 17
    errs = real_itp.execute("""SELECT check_id FROM validation_results
                               WHERE check_id LIKE 'itp.%' AND severity = 'error'
                               AND NOT passed""").fetchall()
    assert errs == []


def test_drugage_itp_crosscheck(real_itp):
    """Regression guard for the DrugAge <-> ITP cross-check (snapshots of 2026-12-10).

    Facts checked against the original papers:
    * record 2608 (rapamycin from 20 months, males; Harrison 2009, PMID 19587680): DrugAge 9 %
      = the paper's mean of site mean-lifespan gains (5/8/15 %), reproduced only when counting
      mice alive at the 600-day start.
    * methylene blue: DrugAge 27 ppm, MPD 28 ppm -> no automatic candidate; the paper itself
      gives both (review R01) -> linked to C2009:MB by the review.
    """
    df = real_itp.execute("SELECT * FROM drugage_itp_crosscheck").df().set_index("record_id")
    assert len(df) == 164 and (df["match_status"] == "matched").sum() >= 130
    r = df.loc[2608]
    assert r["avg_check"] == "consistent" and "mean, site_mean, alive at start" in \
        r["avg_best_definition"]
    mb = df.loc[[2018, 2019]]
    assert set(mb["match_status"]) == {"matched_by_review"}
    assert set(mb["group_code"]) == {"MB"} and all("no_candidate" in n for n in mb["match_note"])
    assert (df["avg_check"] == "recorded_as_zero").sum() >= 5


def test_manual_review_quotes_verified(real_itp):
    """Every quote in curation/drugage_itp_review.toml is found verbatim in the saved PMC /
    PubMed / MPD text, every reviewed record is linked, and no review contradicts an
    automatic match."""
    ev = real_itp.execute("SELECT * FROM curation_evidence").df()
    if ev.empty or (ev["quote_check"] == "source_not_fetched").any():
        pytest.skip("PMC snapshot not fetched (run `longevity-lab fetch-pmc`)")
    assert (ev["quote_check"] == "not_found").sum() == 0
    assert set(ev["quote_check"]) <= {"verified", "not_applicable"}
    cc = real_itp.execute("SELECT * FROM drugage_itp_crosscheck").df().set_index("record_id")
    assert (cc["match_status"] == "review_conflict").sum() == 0
    assert (cc["match_status"] == "matched_by_review").sum() == 22
    # TM5441: file code TM resolved through the reviewed alias A03 (and confirmed by R10)
    assert cc.loc[3244, "group_code"] == "TM" and "R10" in cc.loc[3244, "match_note"]
    # DrugAge significance differs from the paper (R26: "Neither Asta nor Mec significantly
    # altered the female lifespan")
    assert cc.loc[1908, "significance_check"] == "disagrees" and cc.loc[1908, "review_ids"] == "R26"
    q = {r.check_id: r for r in real_itp.execute(
        "SELECT check_id, passed FROM validation_results").df().itertuples()}
    assert q["crosscheck.review_queue"].passed and q["curation.quotes"].passed


def test_compound_structures(real_itp):
    """Structure selection on the real snapshots (2026-12-10). Facts behind the pins are
    re-checked from the raw responses by `structures.evidence` (see curation/structure_review)."""
    cs = real_itp.execute("SELECT * FROM compound_structures").df().set_index("compound_name")
    if cs.empty:
        pytest.skip("structures not built")
    ev = real_itp.execute("SELECT * FROM structure_review_evidence").df()
    if (ev["check"] == "not_fetched").any():
        pytest.skip("run fetch-structures / fetch-pmc")
    assert set(ev["check"]) <= {"verified", "not_applicable"}
    assert (cs["structure_status"] == "needs_review").sum() == 0
    # salt -> PubChem parent; metal salt never reduced to its organic anion
    assert cs.loc["Diphenhydramine HCl", "analysis_cid"] == 3100
    assert cs.loc["Cupric gluconate", "structure_status"] == "excluded_metal"
    # DrugAge's CID for L-valine is another molecule (S01)
    v = cs.loc["L-Valine"]
    assert v["structure_status"] == "reviewed" and v["analysis_cid"] == 6287
    assert cs.loc["Ginseng extract", "structure_status"] == "excluded_by_review"
    unreviewed_differs = cs[(cs["chembl_check"] == "differs") & cs["review_id"].isna()]
    assert unreviewed_differs.empty


def test_hagr_ageing_genes(real_itp):
    """HAGR snapshot 2026-12-10 (GenAge Build 21, CellAge Build 3, AnAge Build 15)."""
    if real_itp.execute("SELECT count(*) FROM genage_human").fetchone()[0] == 0:
        pytest.skip("run fetch-hagr, build")
    n = {t: real_itp.execute(f"SELECT count(*) FROM {t}").fetchone()[0]
         for t in ("genage_human", "genage_models", "cellage", "anage")}
    assert n == {"genage_human": 307, "genage_models": 2205, "cellage": 949, "anage": 4645}
    v = real_itp.execute("""SELECT check_id, passed FROM validation_results
                            WHERE check_id LIKE 'hagr.%' AND severity = 'error'""").fetchall()
    assert v and all(p for _, p in v)
    # every compound -> gene link goes through a human ChEMBL target, exact symbol
    g = real_itp.execute("""SELECT DISTINCT gene_symbol FROM compound_ageing_genes
                            WHERE in_genage_human""").df()["gene_symbol"]
    assert {"PTGS2", "NR3C1", "ESR1"} <= set(g)
    mouse = real_itp.execute("""SELECT max_longevity_yrs FROM drugage_species_longevity
                                WHERE anage_species = 'Mus musculus'""").fetchone()
    assert mouse == (4.0,)


def test_second_pass_structures_and_chemistry(real_itp):
    """Second-pass structure reviews + DrugAge-name check + RDKit (2026-12-10 snapshots)."""
    cs = real_itp.execute("SELECT * FROM compound_structures").df().set_index("compound_name")
    if cs.empty or (cs["name_check"] == "not_fetched").any():
        pytest.skip("run fetch-structures")
    # DrugAge-supplied CIDs that are other molecules -> corrected by review
    assert cs.loc["Tiliroside", "analysis_cid"] == 5320686
    assert cs.loc["PropanthelineBromide", "analysis_cid"] == 4934
    assert cs.loc["Nicotinamide mononucleotide", "analysis_cid"] == 14180
    # classes / proteins / polymers excluded
    # third pass: prime lost in DrugAge's CID (3,4'- vs 3',4'-), wrong molecules excluded
    assert cs.loc["3,4'-Dihydroxyflavone", "analysis_cid"] == 688715
    for n in ("Dafachronic Acid", "JSK", "3,5-dihydroxy-4'-ethyl-trans-stilbene", "Q3M"):
        assert cs.loc[n, "structure_status"] == "excluded_by_review", n
    for n in ("Vitamin E", "Casein", "Colanic acid", "Phosphatidylserine"):
        assert cs.loc[n, "structure_status"] == "excluded_by_review", n
    q = real_itp.execute("""SELECT passed FROM validation_results
                            WHERE check_id = 'structures.review_queue'""").fetchone()
    assert q == (True,)
    d = real_itp.execute("SELECT * FROM compound_descriptors").df()
    if d.empty:
        pytest.skip("chemistry not built")
    assert d["parse_ok"].all() and d["formula_matches"].all()
    assert set(d["structure_status"]) <= {"single_component", "salt_parent", "reviewed"}


def test_phase6_analogues(real_itp):
    """Analogue search over the ChEMBL 37 release file (2026-12-10)."""
    q = real_itp.execute("SELECT * FROM analogue_queries").df()
    if q.empty:
        pytest.skip("run fetch-chembl-structures, analogues --run, build")
    v = dict(real_itp.execute("""SELECT check_id, passed FROM validation_results
                                 WHERE check_id LIKE 'analogues.%'""").fetchall())
    assert v["analogues.checksums"] and v["analogues.self_match"]
    q = q.set_index("compound_name")
    # tautomer fix: metformin is fingerprinted with ChEMBL's own drawing and finds itself
    assert q.loc["Metformin", "found_itself"] and q.loc["Metformin", "search_smiles_source"] == \
        "chembl"
    a = real_itp.execute("""SELECT * FROM compound_analogues WHERE query_name = 'Rapamycin'
                            ORDER BY rank""").df()
    assert a.iloc[0]["tanimoto"] == 1 and a.iloc[0]["drugage_status"] == "in_drugage"
    # everolimus is a DrugAge compound -> never reported as a new candidate
    ev = real_itp.execute("""SELECT inchikey FROM compound_identifiers ci JOIN drugage d
                             USING (compound_key) WHERE d.compound_name = 'Everolimus'
                             LIMIT 1""").fetchone()
    if ev:
        assert not (a["standard_inchi_key"].eq(ev[0])
                    & a["drugage_status"].eq("not_in_drugage")).any()


def test_phase6_bioactivity(real_itp):
    m = real_itp.execute("SELECT * FROM compound_activity_molecules").df()
    if m.empty:
        pytest.skip("run fetch-bioactivity, build")
    v = real_itp.execute("""SELECT check_id, passed FROM validation_results
                            WHERE check_id LIKE 'bioactivity.%' OR check_id =
                            'chembl_activity.checksums'""").fetchall()
    assert all(p for _, p in v), v
    r = m.set_index("compound_name")
    assert r.loc["Rapamycin", "parent_chembl_id"] == "CHEMBL413"
    # mapped through the reviewed structure, not DrugAge's CID (the 3',4' isomer CHEMBL222556)
    assert r.loc["3,4'-Dihydroxyflavone", "parent_chembl_id"] != "CHEMBL222556"
    assert r.loc["Doxycycline", "match_method"] == "review_same_compound"
    t = real_itp.execute("""SELECT * FROM compound_target_activity
                            WHERE compound_name = 'Rapamycin' AND target_name LIKE '%FKBP1A%'
                            """).df()
    assert len(t) and t["median_pchembl"].iloc[0] > 8  # sub-nanomolar FKBP12 binding
