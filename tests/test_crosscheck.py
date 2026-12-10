"""DrugAge <-> ITP cross-check on SYNTHETIC data (TEST_ compounds, cohort C9998,
PubMed IDs 90000000+). Expected percentages are computed by hand in the comments."""

from __future__ import annotations

import pandas as pd
import pytest

from longevity_lab import crosscheck as cc

REFS = pd.DataFrame({"ref_number": [1], "citation": ["TEST"], "pubmed_id": [90000001]})
TREAT = pd.DataFrame([
    # cohort, code, name, dose text, start text
    ("C9998", "TA", "TEST_alpha", "14 ppm", "9 mo"),
    ("C9998", "TB", "TEST_beta", "2000 ppm", "4 mo"),
    ("C9998", "TG", "TEST_gamma", "2000 ppm", "4 mo"),      # same dose + start as TEST_beta
    ("C9998", "TD", "TEST_delta", "42 ppm", "20 mo (2 schedules)"),
], columns=["cohort", "group_code", "compound_name", "dose_text", "age_at_initiation_text"]
).assign(ref_numbers="1", row_in_table=range(4), mpd_lifespan_note=None)


def mice() -> pd.DataFrame:
    rows = []

    def add(group, dose, start, ages, site="TJL", sex="m"):
        for i, a in enumerate(ages):
            rows.append({"cohort": "C9998", "site": site, "sex": sex, "group_code": group,
                         "mouse_id": f"TEST{group}{site}{sex}{i}", "dose_raw": dose,
                         "age_initiation_raw": start, "age_days": a, "event": 1})

    for site in ("TJL", "UM"):
        # control: one early death at 100 d (before a 9-month = 270 d start)
        add("Control", "0", None, [100, 800, 900, 1000], site)
        add("TA", "14", "9", [880, 990, 1100], site)
        add("TB", "2000", "4", [820, 900, 1000], site)
        add("TG", "2000", "4", [800, 900, 1000], site)
        add("TD_on", "42", "20", [900, 950], site)
        add("TD_cyc", "42", "20 (cycle)", [900, 950], site)
        add("Control", "0", None, [800, 900, 1000], site, "f")
        add("TA", "14", "9", [840, 945, 1050], site, "f")  # median 945 vs 900 -> +5 %
    df = pd.DataFrame(rows)
    df["age_initiation_months"] = pd.to_numeric(df["age_initiation_raw"], errors="coerce")
    return df


def drugage(**over) -> pd.DataFrame:
    base = [
        # record, name, sex, dosage, start, avg %, significance, max %
        (1, "TEST_alpha", "Male", "14 ppm food (2 ppm/day bodyweight)", "9 months", 16.0,
         "significant", None),
        (2, "TEST_alpha", "Female", "14 ppm food", "9 months", 0.0, "not_significant", 0.0),
        (3, "TEST_beta", "Male", "2000 ppm food", "4 months", 0.0, "not_significant", None),
        (4, "TEST_delta", "Male", "42 ppm food", "20 months", 5.0, "significant", None),
        (5, "TEST_eps", "Male", "27 ppm food", "4 months", 1.0, "not_significant", None),
        (6, "TEST_zeta", "Male", "600 ppm food 10-17 months, 1200 ppm food", "10 months", 1.0,
         "not_significant", None),
        (7, "TEST_alpha", "Male", "14 ppm food", "5-9 months", 1.0, "not_significant", None),
        (8, "TEST_alpha", "Male", "14 ppm food", "9 months", 99.0, "significant", None),
    ]
    df = pd.DataFrame(base, columns=["record_id", "compound_name", "gender", "dosage",
                                     "age_at_initiation", "avg_lifespan_change_pct",
                                     "avg_lifespan_significance", "max_lifespan_change_pct"])
    df["drugage_id"] = df["record_id"] + 9000
    df["pubmed_id"] = 90000001
    df["is_itp"] = True
    extra = pd.DataFrame([{"record_id": 9, "compound_name": "TEST_eta", "gender": "Male",
                           "dosage": "14 ppm food", "age_at_initiation": "9 months",
                           "avg_lifespan_change_pct": 1.0, "is_itp": True,
                           "avg_lifespan_significance": "not_significant", "pubmed_id": 90000099,
                           "drugage_id": 9999, "max_lifespan_change_pct": None},
                          {"record_id": 10, "compound_name": "TEST_not_itp", "is_itp": False,
                           "pubmed_id": 90000001}])
    return pd.concat([df, extra], ignore_index=True)


@pytest.fixture(scope="module")
def result() -> pd.DataFrame:
    return cc.compare(drugage(), mice(), TREAT, REFS).set_index("record_id")


@pytest.mark.parametrize("text,value", [
    ("350 ppm food (53 ppm/day bodyweight)", 350.0), ("60,000 ppm food", 60000.0),
    ("42 ppm food every other month", 42.0), ("4.7 ppm food", 4.7),
    ("600 ppm food 10-17 months, 1200 ppm food (17 months-death)", None),
    ("4.7 ppm carnosol, 9 ppm luteolin food", None), (None, None)])
def test_parse_drugage_dose(text, value):
    assert cc.parse_drugage_dose_ppm(text) == value


def test_parse_months_and_numbers():
    assert cc.parse_months("9 months") == 9 and cc.parse_months("5-9 months") is None
    assert cc.parse_number("60,000") == 60000 and cc.parse_number("20 (cycle)") is None


def test_normalize_compound():
    assert cc.normalize_compound("17‐alpha‐estradiol") == cc.normalize_compound("17-a-estradiol")
    assert cc.normalize_compound("TM5441 (PAI-1 inhibitor)") == cc.normalize_compound("TM5441")
    assert cc.normalize_compound("Oxaloacetate") != cc.normalize_compound("oxaloacetic acid")


def test_only_itp_records(result):
    assert 10 not in result.index and len(result) == 9


def test_match_by_dose_and_start_age(result):
    r = result.loc[1]
    assert (r.match_status, r.cohort, r.group_code) == ("matched", "C9998", "TA")
    assert r.name_check == "same" and r.mpd_compound_name == "TEST_alpha"


def test_alive_at_start_definition(result):
    # male TA vs Control, per site: deaths [880,990,1100] vs [100,800,900,1000]
    # all mice: medians 990 vs 850 -> +16.47 %;  alive at 270 d: 990 vs 900 -> +10 %
    r = result.loc[1]
    assert r.pooled_median_pct == pytest.approx((990 / 850 - 1) * 100)
    assert r.avg_check == "consistent" and r.avg_consistent_primary
    assert r.avg_best_definition == "median, pooled, all mice"
    assert "median, pooled, alive at start (270 d): +10.0%" in r.avg_definitions


def test_recorded_as_zero(result):
    r = result.loc[2]  # female: 945 vs 900 = +5 %, DrugAge says 0 and not significant
    assert r.avg_check == "recorded_as_zero" and r.avg_best_value == pytest.approx(5.0)
    assert r.max_check == "recorded_as_zero"


def test_name_breaks_tie_between_same_dose_groups(result):
    r = result.loc[3]
    assert r.match_status == "matched" and r.group_code == "TB"
    assert "resolved by exact" in r.match_note


def test_schedule_ambiguity_is_not_guessed(result):
    r = result.loc[4]
    assert r.match_status == "ambiguous" and pd.isna(r.group_code)
    assert "TD_cyc" in r.match_note and r.avg_check == "not_matched"


def test_unmatched_categories(result):
    assert result.loc[5, "match_status"] == "no_candidate"      # 27 ppm not in the cohort
    assert result.loc[6, "match_status"] == "unparseable"       # two food doses
    assert result.loc[7, "match_status"] == "unparseable"       # "5-9 months"
    assert result.loc[9, "match_status"] == "no_reference"      # PubMed ID not cited by MPD


def test_differs_and_significance(result):
    r = result.loc[8]
    assert r.avg_check == "differs" and r.avg_consistent_primary is False
    assert r.significance_check in ("agrees", "disagrees")


def test_summary(result):
    s = cc.summary(result.reset_index())
    assert s["records"] == 9 and s["matched"] == 4 and s["avg_recorded_as_zero"] == 1
    assert s["avg_differs"] == 1 and s["avg_consistent_primary"] == 1
