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
    * methylene blue: DrugAge 27 ppm, MPD 28 ppm -> no candidate group.
    """
    df = real_itp.execute("SELECT * FROM drugage_itp_crosscheck").df().set_index("record_id")
    assert len(df) == 164 and (df["match_status"] == "matched").sum() >= 130
    r = df.loc[2608]
    assert r["avg_check"] == "consistent" and "mean, site_mean, alive at start" in \
        r["avg_best_definition"]
    assert set(df.loc[[2018, 2019], "match_status"]) == {"no_candidate"}
    assert (df["avg_check"] == "recorded_as_zero").sum() >= 5
