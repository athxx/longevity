"""Build-time loading of ITP individual-mouse lifespan data (phase 3).

Tables (always created; empty when ``fetch-itp`` has not been run):
* ``itp_mice``         - one row per mouse; ``record_id`` = 1-based position in the concatenated
                         files, ``source_file`` + ``source_row`` = cell location in the .xlsx
* ``itp_files``        - per sheet: original headers, extra / missing columns, MPD file id, URL,
                         SHA-256
* ``itp_treatments``   - the treatment table printed on the MPD project page (verbatim texts)
* ``itp_references``   - the numbered reference list on that page (with PubMed IDs)
* ``itp_reproduction`` - published numbers vs recomputed ones (reproduce.py)
* ``drugage_itp_crosscheck`` - every DrugAge ITP record recomputed from the raw data
                         (crosscheck.py; built by ``crosscheck_table`` once DrugAge is cleaned)
"""

from __future__ import annotations

import json
import warnings
from dataclasses import dataclass, field
from typing import Any

import pandas as pd

from longevity_lab import config, crosscheck, curation, reproduce
from longevity_lab.provenance import list_snapshots, read_manifest
from longevity_lab.sources import itp
from longevity_lab.validate import CheckResult, match_treatment, validate_itp

SCHEMAS: dict[str, dict[str, str]] = {
    "itp_mice": {
        "record_id": "int64", "source_file": "string", "source_sheet": "string",
        "source_row": "int64", "population": "string", "cohort": "string", "site": "string",
        "sex": "string", "mouse_id": "string", "group_code": "string", "dose_raw": "string",
        "dose_value": "Float64", "age_initiation_raw": "string",
        "age_initiation_months": "Int64", "status": "string", "dead": "Int64",
        "age_days": "Int64", "event": "int64", "file_note": "string",
        "treatment_match": "string", "snapshot_id": "string"},
    "itp_files": {
        "source_file": "string", "sheet": "string", "n_rows": "Int64",
        "original_columns": "string", "extra_columns": "string", "missing_columns": "string",
        "mpd_file_id": "Int64", "url": "string", "sha256": "string"},
    "itp_treatments": {
        "row_in_table": "Int64", "compound_name": "string", "group_code": "string",
        "cohort": "string", "dose_text": "string", "age_at_initiation_text": "string",
        "mpd_lifespan_note": "string", "ref_numbers": "string"},
    "itp_references": {"ref_number": "Int64", "citation": "string", "pubmed_id": "Int64"},
    "itp_reproduction": {
        "reference": "string", "sex": "string", "site": "string", "statistic": "string",
        "published": "Float64", "recomputed": "Float64", "difference": "Float64",
        "matches": "boolean", "unit": "string"},
    "drugage_itp_crosscheck": {
        "record_id": "Int64", "drugage_id": "Int64", "compound_name": "string",
        "gender": "string", "dosage": "string", "age_at_initiation": "string",
        "pubmed_id": "Int64", "mpd_ref_number": "Int64", "match_status": "string",
        "match_note": "string", "cohort": "string", "group_code": "string",
        "mpd_compound_name": "string", "name_check": "string", "n_control": "Int64",
        "n_treated": "Int64", "drugage_avg_pct": "Float64",
        "drugage_avg_significance": "string", "pooled_median_pct": "Float64",
        "site_mean_median_pct": "Float64", "km_median_pct": "Float64", "avg_check": "string",
        "avg_consistent_primary": "boolean", "avg_best_definition": "string",
        "avg_best_value": "Float64", "avg_difference": "Float64", "avg_spread": "Float64",
        "avg_definitions": "string", "logrank_p_stratified": "Float64",
        "significance_check": "string", "drugage_max_pct": "Float64",
        "pooled_p90_pct": "Float64", "site_mean_p90_pct": "Float64", "max_check": "string",
        "max_best_definition": "string", "max_definitions": "string",
        "review_ids": "string"},
}


def conform(table: str, df: pd.DataFrame | None) -> pd.DataFrame:
    schema = SCHEMAS[table]
    out = (pd.DataFrame({c: pd.Series(dtype=t) for c, t in schema.items()})
           if df is None or df.empty else df.copy())
    for c, t in schema.items():
        if c not in out:
            out[c] = pd.Series(pd.NA, index=out.index, dtype=t)
        out[c] = out[c].astype(t)
    return out[list(schema)]


CROSSCHECK = "drugage_itp_crosscheck"


@dataclass
class Lifespan:
    tables: dict[str, pd.DataFrame]
    snapshots: list[dict[str, Any]] = field(default_factory=list)
    results: list[CheckResult] = field(default_factory=list)
    page_html: str | None = None  # saved MPD project page (for checking review quotes)


def load(snapshot_id: str | None = None) -> Lifespan:
    snaps = list_snapshots(config.raw_dir(itp.SOURCE))
    if snapshot_id is not None:
        snaps = [s for s in snaps if s.name == snapshot_id]
    if not snaps:
        return Lifespan({t: conform(t, None) for t in SCHEMAS if t != CROSSCHECK}, [],
                        [CheckResult(
            "itp.data", "info", True,
            "ITP individual lifespan data not fetched (run `longevity-lab fetch-itp`)")])
    snap = snaps[-1]
    manifest = read_manifest(snap)
    with warnings.catch_warnings():  # openpyxl: "Unknown extension is not supported"
        warnings.simplefilter("ignore", UserWarning)
        raw, file_info = itp.load_raw(snap, manifest)
    mice = itp.clean_mice(raw, snap.name)
    mice.insert(0, "record_id", range(1, len(mice) + 1))
    page = (snap / itp.PAGE_NAME).read_text(encoding="utf-8")
    treatments, references = itp.parse_treatments(page), itp.parse_references(page)

    results = validate_itp(mice, file_info, treatments, manifest, snap)
    results.append(CheckResult(
        "itp.treatment_table", "warning", not treatments.empty,
        f"{len(treatments)} rows parsed from the MPD treatment table, "
        f"{len(references)} references" if not treatments.empty else
        "MPD treatment table not found on the saved project page (layout changed?)"))

    pairs = mice[["cohort", "group_code"]].drop_duplicates()
    pairs["treatment_match"] = [
        "control" if g == "Control" else match_treatment(treatments, c, g)
        for c, g in zip(pairs["cohort"], pairs["group_code"], strict=True)]
    mice = mice.merge(pairs, on=["cohort", "group_code"], how="left")

    by_name = {f["name"]: f for f in manifest.get("lifespan_files", [])}
    sha = {f["name"]: f["sha256"] for f in manifest.get("files", [])}
    file_info["mpd_file_id"] = file_info["source_file"].map(
        lambda n: by_name.get(n, {}).get("mpd_file_id"))
    file_info["url"] = file_info["source_file"].map(lambda n: by_name.get(n, {}).get("url"))
    file_info["sha256"] = file_info["source_file"].map(sha)

    repro = reproduce.compare(mice)
    n_ok, n = int(repro["matches"].sum()), len(repro)
    med = repro[repro["statistic"].str.contains("median")]
    results.append(CheckResult(
        "itp.reproduction.miller2011", "info", n_ok == n,
        f"Miller et al. 2011 Table 2: {n_ok}/{n} published numbers reproduced within rounding "
        f"(medians and median % changes: {int(med['matches'].sum())}/{len(med)}); "
        "see the ITP tab for the differences", n - n_ok))

    tables = {"itp_mice": mice, "itp_files": file_info, "itp_treatments": treatments,
              "itp_references": references, "itp_reproduction": repro}
    return Lifespan({t: conform(t, df) for t, df in tables.items()},
                    [{"source": itp.SOURCE, "snapshot_id": snap.name,
                      "manifest_json": json.dumps(manifest, ensure_ascii=False)}], results, page)


def crosscheck_table(clean_drugage: pd.DataFrame, life: Lifespan,
                     cur: curation.Curation | None = None
                     ) -> tuple[pd.DataFrame, list[CheckResult]]:
    """DrugAge ITP records vs the raw ITP data (empty when ITP was not fetched). ``cur`` is the
    manual review layer: reviewed group links, group-code aliases, review ids per record."""
    t = life.tables
    if t["itp_mice"].empty:
        return conform(CROSSCHECK, None), []
    cur = cur or curation.empty()
    df = crosscheck.compare(clean_drugage, t["itp_mice"], t["itp_treatments"],
                            t["itp_references"], overrides=cur.overrides, aliases=cur.aliases,
                            review_ids=cur.review_ids)
    s = crosscheck.summary(df)
    msg = (f"DrugAge ITP records recomputed from raw ITP data: {s['matched']}/{s['records']} "
           f"matched to a cohort group ({s['matched_by_review']} via manual review); "
           f"average lifespan change consistent (+-"
           f"{crosscheck.TOLERANCE_PP:g} pp) with the default definition for "
           f"{s['avg_consistent_primary']}, with any published definition for "
           f"{s['avg_consistent_any']}; {s['avg_recorded_as_zero']} non-significant results "
           f"recorded as 0 % in DrugAge; {s['avg_differs']} differ under every definition; "
           f"significance agrees with stratified log-rank for {s['sig_agrees']}, disagrees for "
           f"{s['sig_disagrees']}")
    bad = df[(df["avg_check"] == "differs") | (df["match_status"] == "no_candidate")]
    res = [CheckResult("crosscheck.drugage_itp", "warning", bad.empty, msg, len(bad),
                       [int(i) for i in bad["record_id"].head(20)])]
    # items that need a person: not matched, value differs, or name differs - and no review yet
    todo = df[((~df["match_status"].isin(crosscheck.MATCHED)) | (df["avg_check"] == "differs")
               | (df["name_check"] == "differs")) & df["review_ids"].isna()]
    conflicts = df[df["match_status"] == "review_conflict"]
    res.append(CheckResult(
        "crosscheck.review_queue", "warning", todo.empty and conflicts.empty,
        "every unmatched / differing cross-check record has a manual review"
        if todo.empty and conflicts.empty else
        f"{len(todo)} cross-check record(s) need a manual review (not matched; value, "
        f"significance or name differs); {len(conflicts)} review(s) conflict with the "
        "automatic match",
        len(todo) + len(conflicts),
        [int(i) for i in pd.concat([conflicts, todo])["record_id"].head(20)]))
    return conform(CROSSCHECK, df), res
