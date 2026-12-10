"""Survival analysis for individual lifespan data (no plotting, no I/O).

Terminology (see docs/glossary.md):
* ``time``  - age at death or at removal (days)
* ``event`` - 1 = died, 0 = censored (removed from the study alive, or still alive)

Functions
* ``kaplan_meier``  - product-limit survival curve, Greenwood standard error, log-log 95% CI
* ``km_median``     - smallest time with S(t) <= 0.5 (censoring-aware)
* ``death_quantile`` - quantile of age at death among mice that died (removed mice excluded).
  This is the convention of the ITP papers' tables, e.g. Miller et al. 2011 Table 2 note:
  "Estimates of median survival age or (P90) ... excluding mice removed from the study".
* ``logrank``       - k-group log-rank test, optionally stratified (e.g. by test site)

Evidence level of every output: **statistical analysis of measured data**. A significant
log-rank test says survival distributions differ in this experiment; it does not say why.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

Z95 = 1.959963984540054
KM_COLUMNS = ["time", "n_at_risk", "n_events", "n_censored", "survival", "std_err",
              "ci_lower", "ci_upper"]


def _arrays(time, event) -> tuple[np.ndarray, np.ndarray]:
    t = np.asarray(time, dtype=float)
    e = np.asarray(event, dtype=int)
    if t.shape != e.shape:
        raise ValueError("time and event must have the same length")
    if np.isnan(t).any():
        raise ValueError("time contains missing values")
    if not np.isin(e, (0, 1)).all():
        raise ValueError("event must be 0 or 1")
    return t, e


def kaplan_meier(time, event) -> pd.DataFrame:
    """One row per distinct time (plus a t=0 row with S=1). ``survival`` is S(t) just after t."""
    t, e = _arrays(time, event)
    rows = [{"time": 0.0, "n_at_risk": len(t), "n_events": 0, "n_censored": 0, "survival": 1.0,
             "std_err": 0.0, "ci_lower": 1.0, "ci_upper": 1.0}]
    if len(t) == 0:
        return pd.DataFrame(rows, columns=KM_COLUMNS)
    times = np.unique(t)
    order = np.sort(t)
    s, green = 1.0, 0.0
    for ti in times:
        n = len(order) - np.searchsorted(order, ti, side="left")
        d = int(((t == ti) & (e == 1)).sum())
        c = int(((t == ti) & (e == 0)).sum())
        if d:
            s *= 1.0 - d / n
            green += d / (n * (n - d)) if n > d else np.inf
        se = s * np.sqrt(green) if np.isfinite(green) else np.nan
        if 0.0 < s < 1.0 and np.isfinite(green):
            # log(-log S) transform keeps the interval inside (0, 1)
            w = Z95 * np.sqrt(green) / abs(np.log(s))
            lo, hi = s ** np.exp(w), s ** np.exp(-w)
        elif s == 1.0:
            lo = hi = 1.0
        else:
            lo = hi = np.nan
        rows.append({"time": float(ti), "n_at_risk": int(n), "n_events": d, "n_censored": c,
                     "survival": s, "std_err": se, "ci_lower": lo, "ci_upper": hi})
    return pd.DataFrame(rows, columns=KM_COLUMNS)


def km_median(km: pd.DataFrame) -> float | None:
    hit = km.loc[km["survival"] <= 0.5, "time"]
    return float(hit.iloc[0]) if len(hit) else None


def death_quantile(time, event, q: float = 0.5) -> float | None:
    """Quantile of age at death among animals that died (censored animals excluded).
    numpy's default (linear interpolation) is used; for q=0.5 this is the ordinary median."""
    t, e = _arrays(time, event)
    dead = t[e == 1]
    return float(np.quantile(dead, q)) if len(dead) else None


def logrank(time, event, group, strata=None) -> dict:
    """Log-rank test of equal survival across groups (k >= 2), stratified if ``strata`` given:
    observed-minus-expected and its covariance are summed over strata (each stratum has its own
    risk sets). Returns chi2, df, p, and per-group observed / expected deaths."""
    t, e = _arrays(time, event)
    g = np.asarray(group, dtype=object)
    s = np.zeros(len(t), dtype=object) if strata is None else np.asarray(strata, dtype=object)
    labels = sorted(set(g.tolist()), key=str)
    k = len(labels)
    if k < 2:
        raise ValueError("need at least two groups")
    idx = {lab: i for i, lab in enumerate(labels)}
    gi = np.array([idx[x] for x in g])
    obs, exp_, var = np.zeros(k), np.zeros(k), np.zeros((k, k))
    for st in sorted(set(s.tolist()), key=str):
        m = s == st
        ts, es, gs = t[m], e[m], gi[m]
        sorted_by_group = [np.sort(ts[gs == j]) for j in range(k)]
        for ti in np.unique(ts[es == 1]):
            n_j = np.array([len(a) - np.searchsorted(a, ti, side="left")
                            for a in sorted_by_group], dtype=float)
            d_j = np.array([((ts == ti) & (es == 1) & (gs == j)).sum() for j in range(k)],
                           dtype=float)
            n, d = n_j.sum(), d_j.sum()
            obs += d_j
            exp_ += d * n_j / n
            if n > 1:
                p = n_j / n
                var += d * (n - d) / (n - 1) * (np.diag(p) - np.outer(p, p))
    diff = (obs - exp_)[:-1]
    v = var[:-1, :-1]
    chi2 = float(diff @ np.linalg.pinv(v) @ diff) if v.size else 0.0
    df = k - 1
    return {"chi2": chi2, "df": df, "p_value": float(stats.chi2.sf(chi2, df)),
            "groups": labels, "observed": obs.tolist(), "expected": exp_.tolist(),
            "stratified": strata is not None}


def group_summary(df: pd.DataFrame, group_col: str, reference: str | None = None,
                  time_col: str = "age_days", event_col: str = "event") -> pd.DataFrame:
    """Per group: n, deaths, censored, KM median, median / P90 age at death (ITP convention)
    and % change of the ITP-convention median vs ``reference``."""
    rows = []
    for grp, sub in df.groupby(group_col, sort=True):
        km = kaplan_meier(sub[time_col], sub[event_col])
        rows.append({group_col: grp, "n": len(sub), "n_died": int(sub[event_col].sum()),
                     "n_censored": int((sub[event_col] == 0).sum()),
                     "km_median_days": km_median(km),
                     "median_age_at_death": death_quantile(sub[time_col], sub[event_col], 0.5),
                     "p90_age_at_death": death_quantile(sub[time_col], sub[event_col], 0.9)})
    out = pd.DataFrame(rows)
    if reference is not None and not out.empty and (out[group_col] == reference).any():
        ref = out.loc[out[group_col] == reference].iloc[0]
        for c in ("median_age_at_death", "p90_age_at_death"):
            out[f"{c}_pct_vs_ref"] = (out[c] / ref[c] - 1) * 100
    return out


def pct_change(treated: float | None, control: float | None) -> float | None:
    if treated is None or control is None or control == 0:
        return None
    return (treated - control) / control * 100

