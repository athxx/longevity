"""Manual review layer on SYNTHETIC data (TEST_ compounds, cohort C9998, PubMed IDs
90000000+, PMC ids 99000000+). Uses the synthetic cross-check fixtures of test_crosscheck."""

from __future__ import annotations

import tomllib

import pandas as pd
import pytest
from test_crosscheck import REFS, TREAT, drugage, mice

from longevity_lab import crosscheck as cc
from longevity_lab import curation

PAPER = ("TEST_eps was fed at 28 ppm (stated as 27 ppm in the results). "
         "TEST_delta was given continuously (TD_on) or every other month (TD_cyc).")
MPD_TEXT = "TEST_delta (TD) C9998 42 ppm 20 mo (on); 20 mo every other (cyc)"

DOC = """
[[review]]
id = "R01"
topic = "dose"
drugage_record_ids = [5]
question = "TEST_eps dose"
conclusion = "source_internally_inconsistent"
explanation = "TEST"
resolve_to = { cohort = "C9998", group_code = "TB" }
reviewer = "ai_drafted"
reviewed_on = "2026-12-10"
[[review.evidence]]
source = "PMC99000001"
quote = "TEST_eps was  fed at 28 ppm"
[[review.evidence]]
source = "url"
url = "https://example.org/TEST"
observed = "TEST lookup"

[[review]]
id = "R02"
topic = "schedule"
drugage_record_ids = [4]
question = "TEST_delta schedule"
conclusion = "drugage_matches_source"
explanation = "TEST"
resolve_to = { cohort = "C9998", group_code = "TD_on" }
reviewer = "user_confirmed"
[[review.evidence]]
source = "PMC99000001"
quote = "given continuously (TD_on)"

[[alias]]
id = "A01"
cohort = "C9998"
file_group_codes = ["TD_on", "TD_cyc"]
mpd_group_code = "TD"
compound_name = "TEST_delta"
reviewer = "ai_drafted"
[[alias.evidence]]
source = "MPD_ITP1"
quote = "TEST_delta (TD) C9998 42 ppm"
"""


def evaluate(doc: str = DOC, texts: dict | None = None, **kw) -> curation.Curation:
    d = drugage()
    m = mice()
    return curation.evaluate(
        tomllib.loads(doc), record_pmids=dict(zip(d["record_id"], d["pubmed_id"], strict=True)),
        groups=set(zip(m["cohort"], m["group_code"], strict=True)),
        texts={"PMC99000001": PAPER} if texts is None else texts, mpd_text=MPD_TEXT,
        article_pmids={"PMC99000001": 90000001}, **kw)


def checks(cur) -> dict:
    return {r.check_id: r for r in cur.results}


def test_valid_document_all_quotes_verified():
    cur = evaluate()
    c = checks(cur)
    assert c["curation.schema"].passed and c["curation.quotes"].passed
    ev = cur.tables["curation_evidence"].set_index(["item_id", "evidence_no"])
    assert ev.loc[("R01", 1), "quote_check"] == "verified"      # whitespace-insensitive
    assert ev.loc[("R01", 2), "quote_check"] == "not_applicable"
    assert ev.loc[("A01", 1), "quote_check"] == "verified"
    assert bool(ev.loc[("R01", 1), "same_paper"])
    assert cur.overrides == {5: {"cohort": "C9998", "group_code": "TB", "review_id": "R01"},
                             4: {"cohort": "C9998", "group_code": "TD_on", "review_id": "R02"}}
    assert cur.aliases[("C9998", "TD_cyc")]["mpd_group_code"] == "TD"
    assert "1 entries" not in c["curation.status"].message and "2 entries drafted" in \
        c["curation.status"].message  # R01 + A01


def test_quote_not_in_source_is_an_error():
    cur = evaluate(DOC.replace("given continuously (TD_on)", "given daily (TD_on)"))
    c = checks(cur)["curation.quotes"]
    assert not c.passed and c.severity == "error" and "R02 #1" in c.message


def test_missing_source_text_is_reported_not_verified():
    cur = evaluate(texts={})
    c = checks(cur)
    assert c["curation.quotes"].passed and "not checkable" in c["curation.quotes"].message
    assert not c["curation.quotes_unchecked"].passed


@pytest.mark.parametrize("old,new,needle", [
    ('conclusion = "drugage_matches_source"', 'conclusion = "probably_fine"', "conclusion"),
    ('drugage_record_ids = [4]', 'drugage_record_ids = [4, 777]', "777"),
    ('group_code = "TD_on" }', 'group_code = "TD_x" }', "TD_x"),
    ('id = "R02"', 'id = "R01"', "duplicated"),
    ('reviewer = "user_confirmed"', 'reviewer = "someone"', "reviewer"),
])
def test_schema_problems_are_errors(old, new, needle):
    c = checks(evaluate(DOC.replace(old, new)))["curation.schema"]
    assert not c.passed and c.severity == "error" and needle in c.message


def test_evidence_from_another_paper_is_flagged():
    cur = curation.evaluate(
        tomllib.loads(DOC), record_pmids={4: 90000001, 5: 90000001},
        groups=None, texts={"PMC99000001": PAPER}, mpd_text=MPD_TEXT,
        article_pmids={"PMC99000001": 90000077})
    assert not checks(cur)["curation.same_paper"].passed


def run(cur: curation.Curation) -> pd.DataFrame:
    return cc.compare(drugage(), mice(), TREAT, REFS, overrides=cur.overrides,
                      aliases=cur.aliases, review_ids=cur.review_ids).set_index("record_id")


def test_review_links_unmatched_record_and_recomputes():
    df = run(evaluate())
    r = df.loc[4]  # automatic: ambiguous (TD_on vs TD_cyc)
    assert r.match_status == "matched_by_review" and r.group_code == "TD_on"
    assert "R02" in r.match_note and "ambiguous" in r.match_note and r.review_ids == "R02"
    assert pd.notna(r.pooled_median_pct) and r.avg_check != "not_matched"
    assert r.mpd_compound_name == "TEST_delta"    # via alias A01 -> MPD code TD
    s = cc.summary(df.reset_index())
    assert s["matched_by_review"] == 2 and s["matched"] == s["matched_automatically"] + 2


def test_review_never_overrides_a_different_automatic_match():
    doc = DOC.replace("drugage_record_ids = [5]", "drugage_record_ids = [1]")
    df = run(evaluate(doc))
    assert df.loc[1, "match_status"] == "review_conflict" and pd.isna(df.loc[1, "group_code"])


def test_review_confirming_automatic_match_keeps_it():
    doc = DOC.replace("drugage_record_ids = [5]", "drugage_record_ids = [1]").replace(
        'group_code = "TB" }', 'group_code = "TA" }')
    r = run(evaluate(doc)).loc[1]
    assert r.match_status == "matched" and "confirmed by review R01" in r.match_note


def test_apply_aliases_only_fills_unmatched_codes():
    m = pd.DataFrame({"cohort": ["C9998"] * 3, "group_code": ["TD_on", "TA", "TD_cyc"],
                      "treatment_match": [None, "exact", "exact"]})
    out = curation.apply_aliases(m, evaluate().aliases)
    assert out["treatment_match"].tolist() == ["alias", "exact", "exact"]


def test_sources_to_fetch(tmp_path):
    p = tmp_path / "r.toml"
    p.write_text(DOC + '\n[[review]]\nid="R9"\n[[review.evidence]]\nsource="PMID90000005"\n')
    assert curation.sources_to_fetch(p) == (["PMC99000001"], [90000005])


def test_repository_review_file_is_well_formed():
    """The committed curation/ file parses and uses only the allowed vocabulary (data-free
    check; quote verification against the real texts is in test_realdata)."""
    doc = tomllib.loads((curation.config.project_root() / curation.REVIEW_FILE)
                        .read_text(encoding="utf-8")) if (
        curation.config.project_root() / curation.REVIEW_FILE).is_file() else None
    if doc is None:
        pytest.skip("no review file")
    for r in doc["review"]:
        assert r["conclusion"] in curation.CONCLUSIONS and r["topic"] in curation.TOPICS
        assert r["reviewer"] in curation.REVIEWERS and r["evidence"]
        for e in r["evidence"]:
            assert e.get("quote") or (e["source"] == "url" and e.get("observed"))
