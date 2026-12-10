"""Survival statistics on small synthetic data (no real animals).

Reference values for the log-rank tests were computed once with independent implementations
(lifelines 0.30.3 ``logrank_test`` / ``multivariate_logrank_test`` and statsmodels 0.15.0
``survdiff(strata=...)``) on 2026-12-10; on the real ITP C2006 data the same three agreed with
survival.py to ~1e-15 (KM curve, Greenwood CI, medians, 2-group, 6-group and stratified tests).
"""

import math

import numpy as np
import pytest

from longevity_lab import survival as sv

T = [5, 8, 8, 12, 15, 20, 22, 25, 30, 31, 6, 9, 14, 14, 18, 26, 33, 40, 41, 45]
E = [1, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 1, 1]
G = ["A"] * 10 + ["B"] * 10
S = ["x", "y"] * 10


def test_kaplan_meier_by_hand():
    km = sv.kaplan_meier([1, 2, 2, 3, 4, 5], [1, 1, 0, 1, 0, 1]).set_index("time")
    assert km.loc[0.0, "survival"] == 1.0
    assert km.loc[1.0, "survival"] == pytest.approx(5 / 6)
    assert km.loc[2.0, "survival"] == pytest.approx(4 / 6)  # 5/6 * 4/5; censored at 2 too
    assert km.loc[2.0, ["n_at_risk", "n_events", "n_censored"]].tolist() == [5, 1, 1]
    assert km.loc[3.0, "survival"] == pytest.approx(4 / 9)
    assert km.loc[4.0, "survival"] == pytest.approx(4 / 9)  # censoring does not drop S
    assert km.loc[5.0, "survival"] == 0.0
    # Greenwood: S^2 * sum d / (n (n - d))
    assert km.loc[2.0, "std_err"] == pytest.approx((4 / 6) * math.sqrt(1 / 30 + 1 / 20))
    lo, hi = km.loc[2.0, ["ci_lower", "ci_upper"]]
    assert 0 < lo < 4 / 6 < hi < 1
    assert sv.km_median(km.reset_index()) == 3.0


def test_km_median_none_when_curve_stays_above_half():
    assert sv.km_median(sv.kaplan_meier([1, 2, 3], [1, 0, 0])) is None


def test_death_quantile_excludes_censored():
    # censored animals (event 0) are not deaths: median of [10, 30] = 20
    assert sv.death_quantile([10, 20, 30], [1, 0, 1]) == 20.0
    assert sv.death_quantile([10, 20], [0, 0]) is None


def test_logrank_two_groups_matches_lifelines():
    r = sv.logrank(T, E, G)
    assert r["chi2"] == pytest.approx(2.1605257537349467, rel=1e-12)
    assert r["p_value"] == pytest.approx(0.14159623469119087, rel=1e-10)
    assert r["df"] == 1 and sum(r["observed"]) == pytest.approx(sum(r["expected"]))


def test_logrank_three_groups_matches_lifelines():
    g3 = ["A"] * 7 + ["B"] * 7 + ["C"] * 6
    r = sv.logrank(T, E, g3)
    assert r["df"] == 2
    assert r["chi2"] == pytest.approx(8.252017759161433, rel=1e-12)
    assert r["p_value"] == pytest.approx(0.01614719579166681, rel=1e-10)


def test_stratified_logrank_matches_statsmodels():
    r = sv.logrank(T, E, G, strata=S)
    assert r["stratified"]
    assert r["chi2"] == pytest.approx(1.9876576988805388, rel=1e-12)
    assert r["p_value"] == pytest.approx(0.15858600314059002, rel=1e-10)
    # a single stratum is the unstratified test
    assert sv.logrank(T, E, G, strata=["z"] * 20)["chi2"] == pytest.approx(
        sv.logrank(T, E, G)["chi2"])


def test_identical_groups_give_chi2_zero():
    t = [3, 5, 7, 9]
    r = sv.logrank(t + t, [1] * 8, ["A"] * 4 + ["B"] * 4)
    assert r["chi2"] == pytest.approx(0.0, abs=1e-12) and r["p_value"] == pytest.approx(1.0)


def test_group_summary_and_pct_change():
    import pandas as pd

    df = pd.DataFrame({"g": G, "age_days": T, "event": E})
    s = sv.group_summary(df, "g", reference="A").set_index("g")
    assert s.loc["A", "n"] == 10 and s.loc["A", "n_censored"] == 2
    assert s.loc["A", "median_age_at_death"] == np.median([5, 8, 12, 15, 20, 25, 30, 31])
    assert s.loc["A", "median_age_at_death_pct_vs_ref"] == 0
    assert sv.pct_change(110, 100) == pytest.approx(10) and sv.pct_change(1, None) is None


@pytest.mark.parametrize("t,e", [([1, 2], [1]), ([1, float("nan")], [1, 1]), ([1, 2], [1, 2])])
def test_invalid_input(t, e):
    with pytest.raises(ValueError):
        sv.kaplan_meier(t, e)


def test_logrank_needs_two_groups():
    with pytest.raises(ValueError):
        sv.logrank([1, 2], [1, 1], ["A", "A"])
