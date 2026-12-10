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
