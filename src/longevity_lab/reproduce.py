"""Reproduction checks: published numbers vs the same numbers recomputed from raw data.

Each reference value below is copied from the cited table of the original article (official
full text on PubMed Central). Nothing here is an estimate of ours; the comparison is.

miller2011_table2
    Miller RA, et al. Rapamycin, but not resveratrol or simvastatin, extends life span of
    genetically heterogeneous mice. J Gerontol A Biol Sci Med Sci. 2011;66(2):191-201.
    PMID 20974732, PMC3021372, Table 2 "Statistical Estimates of Survival Differences Between
    Control and Rapamycin-Treated Mice" (ITP cohort C2006).
    Table note: medians / P90 exclude mice removed from the study; % change =
    (rapamycin - control) / control; "Mean" = average of the three site values.
"""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from longevity_lab.survival import death_quantile, pct_change

SITES = ("TJL", "UM", "UT")


@dataclass(frozen=True)
class Reference:
    key: str
    title: str
    pubmed_id: int
    source_url: str
    cohort: str
    control: str
    treated: str
    values: dict  # (sex, site, statistic) -> number; site "mean" for averaged % change


_M11 = {}
for sex, ctrl_med, rapa_med, pct_med, mean_med, ctrl_p90, rapa_p90, pct_p90, mean_p90 in [
    ("m", (800, 851, 780), (841, 932, 888), (5, 10, 14), 10,
     (1002, 1061, 985), (1155, 1211, 1167), (15, 14, 18), 16),
    ("f", (889, 891, 843), (1077, 1008, 1006), (21, 13, 19), 18,
     (1064, 1061, 1101), (1220, 1211, 1204), (15, 14, 9), 13),
]:
    for i, site in enumerate(SITES):
        _M11[(sex, site, "control_median")] = ctrl_med[i]
        _M11[(sex, site, "treated_median")] = rapa_med[i]
        _M11[(sex, site, "median_pct_change")] = pct_med[i]
        _M11[(sex, site, "control_p90")] = ctrl_p90[i]
        _M11[(sex, site, "treated_p90")] = rapa_p90[i]
        _M11[(sex, site, "p90_pct_change")] = pct_p90[i]
    _M11[(sex, "mean", "median_pct_change")] = mean_med
    _M11[(sex, "mean", "p90_pct_change")] = mean_p90

MILLER_2011 = Reference(
    key="miller2011_table2",
    title="Miller et al. 2011, Table 2 (ITP C2006, rapamycin from 9 months vs control)",
    pubmed_id=20974732,
    source_url="https://pmc.ncbi.nlm.nih.gov/articles/PMC3021372/",
    cohort="C2006", control="Control", treated="Rapa", values=_M11)

REFERENCES = {MILLER_2011.key: MILLER_2011}

# Published values are rounded to whole days / whole %, so the exact value lies within +-0.5 of
# the printed one. A recomputed value "matches" when it is inside that rounding interval.
TOLERANCE = 0.5
COLUMNS = ["reference", "sex", "site", "statistic", "published", "recomputed", "difference",
           "matches", "unit"]


def _recompute(mice: pd.DataFrame, ref: Reference) -> dict:
    d = mice[(mice["cohort"] == ref.cohort)
             & mice["group_code"].isin([ref.control, ref.treated])]
    out = {}
    for sex in ("m", "f"):
        pct = {"median_pct_change": [], "p90_pct_change": []}
        for site in SITES:
            sub = d[(d["sex"] == sex) & (d["site"] == site)]
            q = {}
            for grp, name in ((ref.control, "control"), (ref.treated, "treated")):
                g = sub[sub["group_code"] == grp]
                q[f"{name}_median"] = death_quantile(g["age_days"], g["event"], 0.5)
                q[f"{name}_p90"] = death_quantile(g["age_days"], g["event"], 0.9)
            q["median_pct_change"] = pct_change(q["treated_median"], q["control_median"])
            q["p90_pct_change"] = pct_change(q["treated_p90"], q["control_p90"])
            for k, v in q.items():
                out[(sex, site, k)] = v
            for k in pct:
                pct[k].append(q[k])
        for k, vals in pct.items():
            out[(sex, "mean", k)] = (None if any(v is None for v in vals)
                                     else sum(vals) / len(vals))
    return out


def compare(mice: pd.DataFrame, ref: Reference = MILLER_2011) -> pd.DataFrame:
    """One row per published number: published, recomputed, difference, matches."""
    got = _recompute(mice, ref)
    rows = []
    for (sex, site, stat), pub in ref.values.items():
        val = got.get((sex, site, stat))
        unit = "pct" if stat.endswith("pct_change") else "days"
        diff = None if val is None else val - pub
        ok = diff is not None and abs(diff) <= TOLERANCE + 1e-9
        rows.append({"reference": ref.key, "sex": sex, "site": site, "statistic": stat,
                     "published": float(pub), "recomputed": val, "difference": diff,
                     "matches": bool(ok), "unit": unit})
    return pd.DataFrame(rows, columns=COLUMNS)
