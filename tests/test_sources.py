import json

import pytest
from conftest import (
    HOMEPAGE_HTML,
    RELEASE_HTML,
    FakeResponse,
    FakeSession,
    csv_bytes,
    default_rows,
    esummary_doc,
    json_doc,
    zip_bytes,
)

from longevity_lab.provenance import read_manifest, sha256_file, verify_checksums
from longevity_lab.sources import drugage, pubmed


def test_parse_release_notes():
    assert drugage.parse_release_notes(RELEASE_HTML) == {
        "build": 5, "release_date": "2024-11-29", "entries": 3406, "drugs": 1045}


def test_parse_release_notes_missing_fields_are_none_not_guessed():
    assert drugage.parse_release_notes("<p>nothing here</p>") == {
        "build": None, "release_date": None, "entries": None, "drugs": None}


def test_parse_homepage_announcement():
    assert drugage.parse_homepage_announcement(HOMEPAGE_HTML) == {
        "build": 6, "release_date": "2026-11-15", "entries": 3441}
    assert drugage.parse_homepage_announcement("<p/>")["build"] is None


def _zip(tmp_path, members):
    p = tmp_path / "a.zip"
    p.write_bytes(zip_bytes(members))
    return p


def test_safe_extract_ok(tmp_path):
    z = _zip(tmp_path, {"drugage.csv": b"x", "release.html": b"y"})
    out = tmp_path / "out"
    out.mkdir()
    assert [p.name for p in drugage.safe_extract(z, out)] == ["drugage.csv", "release.html"]


@pytest.mark.parametrize("name", ["../evil.csv", "/abs.csv", "sub/drugage.csv", "README"])
def test_safe_extract_rejects_unexpected_or_traversal(tmp_path, name):
    z = _zip(tmp_path, {"drugage.csv": b"x", name: b"y"})
    out = tmp_path / "out"
    out.mkdir()
    with pytest.raises(drugage.ArchiveError):
        drugage.safe_extract(z, out)
    assert not (tmp_path / "evil.csv").exists()


def test_safe_extract_requires_csv(tmp_path):
    z = _zip(tmp_path, {"release.html": b"y"})
    with pytest.raises(drugage.ArchiveError):
        drugage.safe_extract(z, tmp_path)


def test_fetch_writes_snapshot_and_manifest(tmp_path):
    data = zip_bytes({"drugage.csv": csv_bytes(default_rows()),
                      "release.html": RELEASE_HTML.encode()})
    feed = json.dumps(json_doc(default_rows())).encode()
    s = FakeSession({
        drugage.DATASET_URL: FakeResponse(data, headers={"Last-Modified": "Sun, 23 Mar 2025"}),
        drugage.HOMEPAGE_URL: FakeResponse(HOMEPAGE_HTML.encode()),
        drugage.JSON_URL: FakeResponse(feed, headers={"Content-Type": "text/html"}),
    })
    snap = drugage.fetch(tmp_path, session=s)
    m = read_manifest(snap)
    assert m["json_feed"]["n_rows"] == 4 and m["json_feed"]["documented"] is False
    assert (snap / "data.json").read_bytes() == feed  # stored verbatim
    assert m["bundled_release"]["build"] == 5
    assert m["site_announced_release"]["build"] == 6
    assert m["http"]["last_modified"] == "Sun, 23 Mar 2025"
    assert m["license"].startswith("Creative Commons Attribution 3.0")
    assert {f["name"] for f in m["files"]} == {"dataset.zip", "drugage.csv", "release.html",
                                               "data.json"}
    assert verify_checksums(snap, m) == []
    assert not list(tmp_path.glob(".partial-*"))


def test_fetch_cleans_up_on_failure(tmp_path):
    s = FakeSession({drugage.DATASET_URL: FakeResponse(b"", status=503)})
    with pytest.raises(Exception, match="503"):
        drugage.fetch(tmp_path, session=s)
    assert list(tmp_path.iterdir()) == []


def test_checksum_detects_tampering(tmp_path):
    data = zip_bytes({"drugage.csv": b"a,b\n1,2\n"})
    s = FakeSession({drugage.DATASET_URL: FakeResponse(data),
                     drugage.HOMEPAGE_URL: FakeResponse(b""),
                     drugage.JSON_URL: FakeResponse(b"busy", status=503)})
    snap = drugage.fetch(tmp_path, session=s)
    assert "503" in read_manifest(snap)["json_feed"]["error"]  # recorded, not fatal
    assert not (snap / "data.json").exists()
    (snap / "drugage.csv").write_text("tampered")
    assert verify_checksums(snap, read_manifest(snap)) == ["checksum mismatch for drugage.csv"]


def test_pubmed_parse_handles_missing_records():
    rows = pubmed.parse_esummary(esummary_doc([1, 2], missing=(2,)))
    assert rows[0]["title"] == "TEST paper 1" and rows[0]["pub_year"] == 2020
    assert rows[0]["doi"] == "10.0000/test.1" and rows[0]["first_author"] == "Test A"
    assert rows[1] == {"pubmed_id": 2, "found": False, "error": "cannot get document summary"}


def test_pubmed_fetch_batches_and_sends_no_email(tmp_path, monkeypatch):
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    monkeypatch.delenv("NCBI_API_KEY", raising=False)
    monkeypatch.setattr(pubmed, "BATCH_SIZE", 2)

    def respond(data):
        ids = [int(i) for i in data["id"].split(",")]
        return FakeResponse(json.dumps(esummary_doc(ids)).encode())

    s = FakeSession({pubmed.ESUMMARY_URL: respond})
    snap = pubmed.fetch(["3", "1", "2", "1", "bad", ""], tmp_path, session=s, delay=0)
    assert [c[2]["id"] for c in s.calls] == ["1,2", "3"]
    assert all("email" not in c[2] for c in s.calls)
    assert all(c[2]["tool"] == "longevity-lab" for c in s.calls)
    assert read_manifest(snap)["requested_pmids"] == 3
    assert [r["pubmed_id"] for r in pubmed.load_snapshot(snap)] == [1, 2, 3]
    assert sha256_file(snap / "esummary_000.json")
