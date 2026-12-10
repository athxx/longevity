"""DrugAge <-> ITP cross-check: recompute each DrugAge ITP record from the individual-mouse data.

Matching (deterministic, no name guessing):
1. DrugAge ``pubmed_id`` -> number in the MPD reference list -> cohorts whose treatment-table
   rows cite that reference.
2. Within those cohorts, the non-control lifespan-file group whose numeric dose equals the
   DrugAge food dose (the number before "ppm food"; the bodyweight conversion in parentheses
   is ignored) **and** whose numeric age at initiation equals the DrugAge age (months).
   Accepted only when exactly one group fits and no group with the same dose has a
   non-numeric start age (e.g. "20 but every other" - a different schedule); otherwise the
   record is ``ambiguous`` and left for manual review.
3. Only when two groups of the paper share dose and start age (e.g. curcumin and green tea
   extract, both 2000 ppm from 4 months) is the name used, and only as an exact match after
   normalisation (``normalize_compound``). Otherwise names are compared but never used to
   match; differences are flagged in ``name_check``.

Recomputed statistics follow the ITP papers' convention (deaths only, removed mice excluded).
DrugAge's "average lifespan change" is the mean *or* median reported by the paper, and ITP
papers differ in how they summarise, so every record is recomputed under the definitions found
in the papers and the closest one is reported:
* statistic: median or mean age at death;
* aggregation: sites pooled, or the mean of the three per-site % changes (Miller et al. 2011
  Table 2);
* population: all mice, or only mice alive at the age treatment started (Harrison et al. 2009,
  PMID 19587680: site mean lifespan +5/8/15 % in males is reproduced only this way). Months are
  converted at 30 days/month, the ITP papers' own convention (9 months = 270 days in Miller
  2011, 20 months = 600 days in Harrison 2009).
A DrugAge value is ``consistent`` when it is within ``TOLERANCE_PP`` percentage points of at
least one definition; ``avg_definitions`` lists all of them, and ``avg_spread`` shows how much
the choice matters. Because "any of 8 definitions" is lenient, ``avg_consistent_primary`` also
reports agreement with the single default definition (``PRIMARY``). Kaplan-Meier medians and
a site-stratified log-rank test are added for reference.

Evidence level: the comparison is our **statistical re-analysis**; disagreement can come from
DrugAge transcription, from data revised after publication, or from a statistic we did not
reproduce - the table says which number differs, not why.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

from longevity_lab.survival import death_quantile, kaplan_meier, km_median, logrank, pct_change

TOLERANCE_PP = 1.0
DAYS_PER_MONTH = 30
PRIMARY = "median, pooled, all mice"
SEX = {"Male": "m", "Female": "f"}
_DOSE_RE = re.compile(r"^\s*(\d[\d,]*(?:\.\d+)?)\s*ppm\s+food\b", re.I)
_AGE_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*months?\s*$", re.I)
_NUM_RE = re.compile(r"^\s*(\d[\d,]*(?:\.\d+)?)\s*$")

COLUMNS = [
    "record_id", "drugage_id", "compound_name", "gender", "dosage", "age_at_initiation",
    "pubmed_id", "mpd_ref_number", "match_status", "match_note", "cohort", "group_code",
    "mpd_compound_name", "name_check", "n_control", "n_treated",
    "drugage_avg_pct", "drugage_avg_significance", "pooled_median_pct", "site_mean_median_pct",
    "km_median_pct", "avg_check", "avg_consistent_primary", "avg_best_definition",
    "avg_best_value", "avg_difference", "avg_spread", "avg_definitions",
    "logrank_p_stratified", "significance_check",
    "drugage_max_pct", "pooled_p90_pct", "site_mean_p90_pct", "max_check",
    "max_best_definition", "max_definitions", "review_ids"]
MATCHED = ("matched", "matched_by_review")


def parse_drugage_dose_ppm(text) -> float | None:
    """The food dose when the text starts with "<number> ppm food" and names no second food
    dose (e.g. "600 ppm food ..., 1200 ppm food ..." -> None). A bodyweight conversion such as
    "(53 ppm/day bodyweight)" is ignored."""
    if not isinstance(text, str) or len(re.findall(r"ppm\s+food", text, re.I)) != 1:
        return None
    m = _DOSE_RE.match(text)
    return float(m.group(1).replace(",", "")) if m else None


def parse_months(text) -> float | None:
    if not isinstance(text, str):
        return None
    m = _AGE_RE.match(text)
    return float(m.group(1)) if m else None


def parse_number(text) -> float | None:
    """A plain number such as '60,000' or '4.7' (thousands separators allowed), else None."""
    if not isinstance(text, str):
        return None
    m = _NUM_RE.match(text)
    return float(m.group(1).replace(",", "")) if m else None


def normalize_compound(name) -> str:
    s = str(name).casefold()
    s = re.sub(r"[‐-―−]", "-", s)
    s = re.sub(r"\balpha\b", "a", s)
    s = re.sub(r"\bbeta\b", "b", s)
    s = re.sub(r"\(.*?\)", "", s)  # DrugAge adds explanations, e.g. "(PAI-1 inhibitor)"
    return re.sub(r"[^0-9a-z]", "", s)


def _file_groups(mice: pd.DataFrame) -> pd.DataFrame:
    g = (mice[mice["group_code"] != "Control"]
         .groupby(["cohort", "group_code"], as_index=False)
         .agg(dose_raw=("dose_raw", "first"), age_raw=("age_initiation_raw", "first"),
              n_dose=("dose_raw", "nunique"), n_age=("age_initiation_raw", "nunique")))
    g["dose_num"] = g["dose_raw"].map(parse_number)
    g["age_num"] = g["age_raw"].map(parse_number)
    # a group whose rows disagree on dose / start age cannot be matched on them
    g.loc[g["n_dose"] > 1, "dose_num"] = np.nan
    g.loc[g["n_age"] > 1, "age_num"] = np.nan
    return g


def _treatment_name(cited: pd.DataFrame, cohort: str, group: str,
                    aliases: dict | None = None) -> str | None:
    """MPD treatment-table name of a file group: exact code, code + dose suffix, or a reviewed
    alias (``curation/``; e.g. C2014 file code TM = table code TM5441)."""
    alias = (aliases or {}).get((cohort, group))
    if alias is not None:
        if alias.get("mpd_group_code"):
            t = cited[(cited["cohort"] == cohort)
                      & (cited["group_code"] == alias["mpd_group_code"])]
            if len(t) == 1:
                return t["compound_name"].iloc[0]
        return alias.get("compound_name")
    t = cited[(cited["cohort"] == cohort) & cited["group_code"].map(
        lambda c: group == c or str(group).startswith(f"{c}_"))]
    return t["compound_name"].iloc[0] if len(t) == 1 else None


def _match(rec, cited: pd.DataFrame, groups: pd.DataFrame, aliases: dict | None = None
           ) -> tuple[str, str, dict | None]:
    cohorts = sorted(cited["cohort"].unique())
    dose = parse_drugage_dose_ppm(rec.dosage)
    age = parse_months(rec.age_at_initiation)
    if dose is None:
        return "unparseable", f"DrugAge dosage not a single ppm amount: {rec.dosage!r}", None
    if age is None:
        return "unparseable", f"DrugAge age at initiation not 'N months': " \
                              f"{rec.age_at_initiation!r}", None
    c = groups[groups["cohort"].isin(cohorts)]
    same_dose = c[np.isclose(c["dose_num"].astype(float), dose, equal_nan=False)]
    exact = same_dose[np.isclose(same_dose["age_num"].astype(float), age, equal_nan=False)]
    unsure = same_dose[same_dose["age_num"].isna()]
    if len(exact) == 1 and unsure.empty:
        return "matched", "unique dose + start age in the paper's cohorts", exact.iloc[0].to_dict()
    if len(exact) > 1 and unsure.empty:
        key = normalize_compound(rec.compound_name)
        named = exact[[normalize_compound(
            _treatment_name(cited, r.cohort, r.group_code, aliases) or "") == key
            for r in exact.itertuples()]]
        if len(named) == 1:
            return "matched", ("dose + start age shared by several groups; resolved by exact "
                               "(normalised) compound name"), named.iloc[0].to_dict()
    names = ", ".join(f"{r.cohort}:{r.group_code} ({r.age_raw})"
                      for r in pd.concat([exact, unsure]).itertuples())
    if exact.empty and unsure.empty:
        others = ", ".join(f"{r.cohort}:{r.group_code} (start {r.age_raw})"
                           for r in same_dose.itertuples()) or "none"
        return "no_candidate", f"no group with {dose:g} ppm from {age:g} months; same dose: " \
                               f"{others}", None
    return "ambiguous", f"several possible groups: {names}", None


def _pct_by_definition(ctl: pd.DataFrame, trt: pd.DataFrame, stat: str) -> dict[str, float]:
    """% change of ``stat`` (median / mean / p90 age at death), pooled and mean-of-sites."""
    def f(df):
        dead = df.loc[df["event"] == 1, "age_days"].astype(float)
        if dead.empty:
            return None
        return {"median": dead.median(), "mean": dead.mean(),
                "p90": death_quantile(df["age_days"], df["event"], 0.9)}[stat]

    out = {}
    pooled = pct_change(f(trt), f(ctl))
    if pooled is not None:
        out["pooled"] = pooled
    per_site = [pct_change(f(trt[trt["site"] == s]), f(ctl[ctl["site"] == s]))
                for s in sorted(set(ctl["site"]) & set(trt["site"]))]
    per_site = [v for v in per_site if v is not None]
    if per_site:
        out["site_mean"] = float(np.mean(per_site))
    return out


def _stats(mice: pd.DataFrame, cohort: str, group: str, sex: str) -> dict:
    d = mice[(mice["cohort"] == cohort) & (mice["sex"] == sex)
             & mice["group_code"].isin(["Control", group])]
    ctl, trt = d[d["group_code"] == "Control"], d[d["group_code"] == group]
    out = {"n_control": len(ctl), "n_treated": len(trt)}
    if ctl.empty or trt.empty:
        return out
    start = trt["age_initiation_months"].dropna().unique()
    pops = {"all mice": (ctl, trt)}
    if len(start) == 1:
        lo = float(start[0]) * DAYS_PER_MONTH
        pops[f"alive at start ({lo:g} d)"] = (ctl[ctl["age_days"] >= lo],
                                             trt[trt["age_days"] >= lo])
    avg, mx = {}, {}
    for pop, (c, t) in pops.items():
        for stat in ("median", "mean"):
            for agg, v in _pct_by_definition(c, t, stat).items():
                avg[f"{stat}, {agg}, {pop}"] = v
        for agg, v in _pct_by_definition(c, t, "p90").items():
            mx[f"p90, {agg}, {pop}"] = v
    out["avg_defs"], out["max_defs"] = avg, mx
    out["pooled_median_pct"] = avg.get("median, pooled, all mice")
    out["site_mean_median_pct"] = avg.get("median, site_mean, all mice")
    out["pooled_p90_pct"] = mx.get("p90, pooled, all mice")
    out["site_mean_p90_pct"] = mx.get("p90, site_mean, all mice")
    out["km_median_pct"] = pct_change(km_median(kaplan_meier(trt["age_days"], trt["event"])),
                                      km_median(kaplan_meier(ctl["age_days"], ctl["event"])))
    out["logrank_p_stratified"] = logrank(d["age_days"], d["event"], d["group_code"],
                                          strata=d["site"])["p_value"]
    return out


def _closest(value, defs: dict[str, float]) -> tuple[str | None, float | None]:
    if value is None or pd.isna(value) or not defs:
        return None, None
    best = min(defs, key=lambda k: abs(value - defs[k]))
    return best, defs[best]


def _avg_check(row: dict) -> str:
    da = row.get("drugage_avg_pct")
    if da is None or pd.isna(da):
        return "no_drugage_value"
    if row.get("avg_best_value") is None:
        return "not_recomputed"
    if abs(row["avg_difference"]) <= TOLERANCE_PP:
        return "consistent"
    if da == 0 and row.get("drugage_avg_significance") == "not_significant":
        return "recorded_as_zero"
    return "differs"


def _sig_check(row: dict) -> str:
    p = row.get("logrank_p_stratified")
    s = row.get("drugage_avg_significance")
    if p is None or pd.isna(p) or s not in ("significant", "not_significant"):
        return "not_comparable"
    return "agrees" if (p < 0.05) == (s == "significant") else "disagrees"


def _max_check(row: dict, defs: dict[str, float]) -> tuple[str, str | None]:
    dm = row.get("drugage_max_pct")
    if dm is None or pd.isna(dm):
        return "no_drugage_value", None
    best, val = _closest(dm, defs)
    if best is None:
        return "not_recomputed", None
    if abs(dm - val) <= TOLERANCE_PP:
        return "consistent", best
    return ("recorded_as_zero" if dm == 0 else "differs"), best


def _fmt_defs(defs: dict[str, float]) -> str | None:
    return "; ".join(f"{k}: {v:+.1f}%" for k, v in defs.items()) or None


def _apply_override(status: str, note: str, grp: dict | None, ov: dict, groups: pd.DataFrame
                    ) -> tuple[str, str, dict | None]:
    """A reviewed ``resolve_to`` (curation/) links a record the automatic matching could not
    settle. It never replaces a different automatic match: that is reported as a conflict."""
    target = groups[(groups["cohort"] == ov["cohort"]) & (groups["group_code"] == ov["group_code"])]
    if target.empty:
        return "review_conflict", f"{ov['review_id']}: {ov['cohort']}:{ov['group_code']} " \
                                  "not in the lifespan files", None
    if status == "matched":
        if (grp["cohort"], grp["group_code"]) == (ov["cohort"], ov["group_code"]):
            return status, f"{note}; confirmed by review {ov['review_id']}", grp
        return "review_conflict", (f"automatic match {grp['cohort']}:{grp['group_code']} "
                                   f"differs from review {ov['review_id']} "
                                   f"({ov['cohort']}:{ov['group_code']})"), None
    return "matched_by_review", (f"review {ov['review_id']} -> {ov['cohort']}:"
                                 f"{ov['group_code']} (automatic: {status}: {note})"), \
        target.iloc[0].to_dict()


def compare(drugage: pd.DataFrame, mice: pd.DataFrame, treatments: pd.DataFrame,
            references: pd.DataFrame, overrides: dict[int, dict] | None = None,
            aliases: dict | None = None, review_ids: dict[int, str] | None = None
            ) -> pd.DataFrame:
    """One row per DrugAge ITP record (``is_itp``).

    ``overrides`` (record_id -> {cohort, group_code, review_id}), ``aliases`` ((cohort, file
    code) -> {mpd_group_code, compound_name}) and ``review_ids`` (record_id -> review ids) come
    from the manual review layer (curation.py); all default to none."""
    overrides, review_ids = overrides or {}, review_ids or {}
    recs = drugage[drugage["is_itp"].fillna(False).astype(bool)].sort_values("record_id")
    if recs.empty or mice.empty:
        return pd.DataFrame(columns=COLUMNS)
    groups = _file_groups(mice)
    ref_of = {int(p): int(n) for n, p in zip(references["ref_number"], references["pubmed_id"],
                                             strict=True) if pd.notna(p)}
    cites = treatments.assign(refs=treatments["ref_numbers"].fillna("").str.split(","))
    rows = []
    for rec in recs.itertuples():
        row = {c: getattr(rec, c, None) for c in ("record_id", "drugage_id", "compound_name",
                                                  "gender", "dosage", "age_at_initiation",
                                                  "pubmed_id")}
        row.update(drugage_avg_pct=rec.avg_lifespan_change_pct,
                   drugage_avg_significance=rec.avg_lifespan_significance,
                   drugage_max_pct=rec.max_lifespan_change_pct)
        ref = ref_of.get(int(rec.pubmed_id)) if pd.notna(rec.pubmed_id) else None
        row["mpd_ref_number"] = ref
        sex = SEX.get(rec.gender)
        status, note, grp, cited = None, None, None, cites
        if ref is None:
            status, note = "no_reference", "PubMed ID not in the MPD reference list"
        elif sex is None:
            status, note = "unparseable", f"sex {rec.gender!r}"
        else:
            cited = cites[cites["refs"].map(lambda r, ref=ref: str(ref) in r)]
            status, note, grp = _match(rec, cited, groups, aliases)
        ov = overrides.get(int(rec.record_id))
        if ov is not None and sex is not None:
            status, note, grp = _apply_override(status, note, grp, ov, groups)
            cited = cites
        row.update(match_status=status, match_note=note,
                   review_ids=review_ids.get(int(rec.record_id)))
        if grp is not None:
            row.update(cohort=grp["cohort"], group_code=grp["group_code"])
            mpd_name = _treatment_name(cited, grp["cohort"], grp["group_code"], aliases)
            row["mpd_compound_name"] = mpd_name
            row["name_check"] = ("no_mpd_name" if mpd_name is None else
                                 "same" if normalize_compound(mpd_name)
                                 == normalize_compound(rec.compound_name) else "differs")
            row.update(_stats(mice, grp["cohort"], grp["group_code"], sex))
        avg_defs, max_defs = row.pop("avg_defs", {}), row.pop("max_defs", {})
        best, val = _closest(row["drugage_avg_pct"], avg_defs)
        row.update(avg_best_definition=best, avg_best_value=val,
                   avg_difference=None if val is None else row["drugage_avg_pct"] - val,
                   avg_spread=(max(avg_defs.values()) - min(avg_defs.values()))
                   if avg_defs else None,
                   avg_definitions=_fmt_defs(avg_defs), max_definitions=_fmt_defs(max_defs))
        if row["match_status"] in MATCHED:
            row["avg_check"] = _avg_check(row)
            prim = avg_defs.get(PRIMARY)
            da = row["drugage_avg_pct"]
            row["avg_consistent_primary"] = (None if prim is None or da is None or pd.isna(da)
                                             else bool(abs(da - prim) <= TOLERANCE_PP))
            row["max_check"], row["max_best_definition"] = _max_check(row, max_defs)
        else:
            row["avg_check"], row["max_check"] = "not_matched", "not_matched"
        row["significance_check"] = _sig_check(row)
        rows.append(row)
    return pd.DataFrame(rows).reindex(columns=COLUMNS)


def summary(df: pd.DataFrame) -> dict[str, int]:
    m = df[df["match_status"].isin(MATCHED)]
    return {
        "records": len(df), "matched": len(m),
        "matched_automatically": int((df["match_status"] == "matched").sum()),
        "matched_by_review": int((df["match_status"] == "matched_by_review").sum()),
        "not_matched": int((~df["match_status"].isin(MATCHED)).sum()),
        "avg_consistent_any": int((m["avg_check"] == "consistent").sum()),
        "avg_consistent_primary": int(m["avg_consistent_primary"].fillna(False).sum()),
        "avg_recorded_as_zero": int((m["avg_check"] == "recorded_as_zero").sum()),
        "avg_differs": int((m["avg_check"] == "differs").sum()),
        "sig_agrees": int((df["significance_check"] == "agrees").sum()),
        "sig_disagrees": int((df["significance_check"] == "disagrees").sum()),
        "max_consistent": int((m["max_check"] == "consistent").sum()),
        "max_recorded_as_zero": int((m["max_check"] == "recorded_as_zero").sum()),
        "max_differs": int((m["max_check"] == "differs").sum()),
        "name_differs": int((m["name_check"] == "differs").sum()),
    }
