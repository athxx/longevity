"""Data validation rules for DrugAge.

Severity:
* ``error``   - the data cannot be trusted as loaded; ``build`` aborts unless --force is given.
* ``warning`` - a real data-quality issue users must know about; shown in the workbench.
* ``info``    - descriptive facts about completeness.

Each result lists up to 20 example ``record_id`` values (1-based raw CSV row numbers).
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab.clean import (
    ITP_MAP,
    NUMERIC_COLUMNS,
    SIGNIFICANCE_COLUMNS,
    SIGNIFICANCE_MAP,
    UNICODE_DASHES,
)
from longevity_lab.provenance import verify_checksums
from longevity_lab.sources.drugage import EXPECTED_COLUMNS, JSON_EXTRA_MAP
from longevity_lab.sources.itp import EXPECTED_COLUMNS as EXPECTED_ITP_COLUMNS

EXTREME_EFFECT_PCT = 200.0
_NUM_RE = re.compile(r"^-?\d+(\.\d+)?$")
MAX_EXAMPLES = 20


@dataclass
class CheckResult:
    check_id: str
    severity: str  # error | warning | info
    passed: bool
    message: str
    affected_rows: int = 0
    example_record_ids: list[int] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _examples(mask: pd.Series) -> list[int]:
    return [int(i) + 1 for i in mask[mask].index[:MAX_EXAMPLES]]


def _rule(check_id: str, severity: str, mask: pd.Series, ok: str, bad: str) -> CheckResult:
    n = int(mask.sum())
    return CheckResult(check_id, severity, n == 0, ok if n == 0 else bad.format(n=n), n,
                       _examples(mask))


def validate_raw(
    raw: pd.DataFrame,
    manifest: dict[str, Any] | None = None,
    snapshot_dir: Path | None = None,
    fmt: str = "csv",
    json_doc: dict[str, Any] | None = None,
) -> list[CheckResult]:
    """``fmt`` = 'csv' (official dataset.zip) or 'json' (website feed; see sources/drugage.py)."""
    results: list[CheckResult] = []

    # --- integrity & schema --------------------------------------------------------------
    if manifest is not None and snapshot_dir is not None:
        problems = verify_checksums(snapshot_dir, manifest)
        results.append(CheckResult(
            "raw.checksums", "error", not problems,
            "All raw files match their recorded SHA-256" if not problems else "; ".join(problems),
        ))

    cols = list(raw.columns)
    missing = [c for c in EXPECTED_COLUMNS if c not in cols]
    allowed = set(EXPECTED_COLUMNS) | (set(JSON_EXTRA_MAP.values()) if fmt == "json" else set())
    extra = [c for c in cols if c not in allowed]
    results.append(CheckResult(
        "schema.columns", "error", not missing and (fmt == "json" or not extra),
        f"Columns match the expected DrugAge {fmt.upper()} schema"
        if not missing and not extra else f"missing={missing} unexpected={extra}",
    ))
    if fmt == "json" and extra and not missing:
        results.append(CheckResult("schema.json_new_fields", "warning", False,
                                   f"JSON feed has new, unknown fields {extra} (kept in raw)"))
    if missing:
        return results  # row-level checks would fail on missing columns
    core = list(EXPECTED_COLUMNS)

    results.append(CheckResult("rows.nonempty", "error", len(raw) > 0, f"{len(raw)} rows",
                               len(raw)))

    s = {c: raw[c].astype("string").str.strip() for c in cols}

    # --- required fields ---------------------------------------------------------------
    for col in ("compound_name", "species", "pubmed_id"):
        results.append(_rule(f"required.{col}", "error", s[col] == "",
                             f"{col} present in every row", f"{{n}} rows with empty {col}"))
    results.append(_rule(
        "format.pubmed_id", "error", (s["pubmed_id"] != "") & ~s["pubmed_id"].str.isdigit(),
        "All PubMed IDs are numeric", "{n} rows with non-numeric pubmed_id"))

    # --- controlled vocabularies ---------------------------------------------------------
    for col in SIGNIFICANCE_COLUMNS:
        results.append(_rule(
            f"vocab.{col}", "error", ~s[col].isin(list(SIGNIFICANCE_MAP)),
            f"{col} uses only S/NS/NA", f"{{n}} rows with unknown {col} code"))
    results.append(_rule("vocab.ITP", "error", ~s["ITP"].isin(list(ITP_MAP)),
                         "ITP uses only Yes/No", "{n} rows with unknown ITP value"))

    # --- numeric fields ------------------------------------------------------------------
    for col in NUMERIC_COLUMNS:
        nonnum = (s[col] != "") & ~s[col].str.match(_NUM_RE)
        results.append(_rule(f"numeric.{col}", "error", nonnum,
                             f"{col} is numeric where present",
                             f"{{n}} non-numeric values in {col}"))
        v = pd.to_numeric(s[col].mask(s[col] == ""), errors="coerce")
        if "lifespan" in col:
            # A lifespan cannot shrink by more than 100 %.
            results.append(_rule(f"range.{col}.lower", "error", v < -100,
                                 f"{col} >= -100 %", f"{{n}} rows with {col} < -100 %"))
            results.append(_rule(
                f"range.{col}.extreme", "warning", v.abs() >= EXTREME_EFFECT_PCT,
                f"No |{col}| >= {EXTREME_EFFECT_PCT:g} %",
                f"{{n}} rows with |{col}| >= {EXTREME_EFFECT_PCT:g} % (verify in source paper)"))

    # --- consistency ---------------------------------------------------------------------
    for val_col, sig_col in (("avg_lifespan_change_percent", "avg_lifespan_significance"),
                             ("max_lifespan_change_percent", "max_lifespan_significance"),
                             ("weight_change_percent", "weight_change_significance")):
        mask = (s[val_col] == "") & s[sig_col].isin(["S", "NS"])
        results.append(_rule(
            f"consistency.{sig_col}_without_value", "warning", mask,
            f"Every {sig_col} code has a value",
            f"{{n}} rows report {sig_col} but no {val_col}"))

    # --- duplicates & formatting ---------------------------------------------------------
    dup = raw[core].duplicated(keep="first")  # JSON ids make every row unique, so compare data
    results.append(_rule("duplicates.exact_rows", "warning", dup,
                         "No exact duplicate rows",
                         "{n} rows are exact duplicates of an earlier row (kept, not removed)"))
    ws = pd.Series(False, index=raw.index)
    for c in core:
        ws |= raw[c].astype("string") != s[c]
    results.append(_rule("format.whitespace", "info", ws, "No stray whitespace",
                         "{n} rows had leading/trailing whitespace (stripped in clean table)"))

    dashes = s["compound_name"].str.contains(f"[{UNICODE_DASHES}]", regex=True)
    results.append(_rule("format.unicode_dash", "info", dashes,
                         "No Unicode dashes in compound names",
                         "{n} compound names contain Unicode dashes (normalised to '-' for "
                         "search; original spelling kept)"))

    # --- completeness (info) -------------------------------------------------------------
    for col in ("avg_lifespan_change_percent", "max_lifespan_change_percent", "strain",
                "dosage", "age_at_initiation", "treatment_duration"):
        empty = s[col] == ""
        results.append(CheckResult(
            f"completeness.{col}", "info", True,
            f"{col}: {int(empty.sum())}/{len(raw)} empty ({empty.mean():.0%})",
            int(empty.sum())))
    unknown_sex = s["gender"].isin(["Unknown", ""])
    results.append(CheckResult(
        "completeness.gender", "info", True,
        f"gender Unknown/empty in {int(unknown_sex.sum())}/{len(raw)} rows "
        f"({unknown_sex.mean():.0%})", int(unknown_sex.sum())))

    n_micro_sign = int(s["dosage"].str.contains("\u00b5").sum())
    n_greek_mu = int(s["dosage"].str.contains("\u03bc").sum())
    results.append(_rule(
        "format.dosage_unicode", "info", s["dosage"].str.contains("[\u2009\u00a0\u202f]"),
        "Dosage text has no thin/no-break spaces",
        "{n} dosage texts contain thin/no-break spaces; micro is written as U+00B5 in "
        f"{n_micro_sign} and as U+03BC in {n_greek_mu} rows (kept as published)"))

    if fmt == "json":
        results.extend(_json_checks(raw, s, json_doc))

    # --- release metadata ----------------------------------------------------------------
    if manifest is not None:
        results.extend(_release_checks(len(raw), manifest, fmt))
    return results


def _json_checks(raw: pd.DataFrame, s: dict[str, pd.Series],
                 doc: dict[str, Any] | None) -> list[CheckResult]:
    out = []
    if doc is not None:
        items = doc.get("data", [])
        total = doc.get("iTotalRecords")
        out.append(CheckResult("json.total_records", "error", total == len(items),
                               f"iTotalRecords={total}, items={len(items)}"))
        keysets = {frozenset(i) for i in items}
        out.append(CheckResult("json.uniform_keys", "error", len(keysets) <= 1,
                               "Every item has the same fields" if len(keysets) <= 1 else
                               f"{len(keysets)} different field sets across items"))
    ids = s["drugage_id"]
    out.append(_rule("json.drugage_id_numeric", "error", ~ids.str.fullmatch(r"\d+"),
                     "Every DrugAge id is numeric", "{n} rows with missing/non-numeric id"))
    out.append(_rule("json.drugage_id_unique", "error", ids.duplicated(keep="first"),
                     "DrugAge ids are unique", "{n} rows repeat an earlier DrugAge id"))
    cid = s["pubchem_cid"]
    out.append(_rule("json.pubchem_cid_numeric", "error", (cid != "") & ~cid.str.fullmatch(r"\d+"),
                     "pubchem_cid numeric where present", "{n} non-numeric pubchem_cid values"))
    key = s["compound_name"].str.casefold()
    n_cid = pd.DataFrame({"k": key, "c": cid.mask(cid == "")}).groupby("k")["c"].nunique()
    bad = key.isin(n_cid[n_cid > 1].index)
    out.append(_rule("json.compound_cid_consistent", "warning", bad,
                     "Each compound has a single DrugAge PubChem CID",
                     "{n} rows belong to compounds with several different DrugAge CIDs"))
    no_cid = key.drop_duplicates()[~key.drop_duplicates().isin(
        pd.Series(key[cid != ""]).unique())]
    out.append(CheckResult("json.compounds_without_cid", "info", True,
                           f"{len(no_cid)}/{key.nunique()} compounds have no DrugAge PubChem CID "
                           "(PubChem name lookup is used for these)", len(no_cid)))
    return out


def _release_checks(n_rows: int, manifest: dict[str, Any], fmt: str = "csv"
                    ) -> list[CheckResult]:
    out = []
    bundled = manifest.get("bundled_release") or {}
    site = manifest.get("site_announced_release") or {}
    if fmt == "json":
        if site.get("entries") is not None:
            same = site["entries"] == n_rows
            out.append(CheckResult(
                "release.json_matches_site", "warning", same,
                f"JSON feed has {n_rows} records; the DrugAge homepage announces Build "
                f"{site.get('build')} with {site['entries']} entries"
                + ("" if same else " - counts differ (site stats may lag or lead the data)")))
        if bundled.get("build") is not None:
            out.append(CheckResult(
                "release.csv_bundle_build", "info", True,
                f"The official dataset.zip in the same snapshot is Build {bundled['build']} "
                f"({bundled.get('release_date')}); this platform uses the JSON feed"))
        return out
    if bundled.get("entries") is not None:
        same = bundled["entries"] == n_rows
        out.append(CheckResult(
            "release.entry_count", "info", same,
            f"CSV has {n_rows} rows; bundled release notes (Build {bundled.get('build')}) state "
            f"{bundled['entries']} entries"
            + ("" if same else " - DrugAge notes that current stats may differ from the build"),
        ))
    if bundled.get("build") is not None and site.get("build") is not None:
        same = bundled["build"] == site["build"]
        out.append(CheckResult(
            "release.build_matches_site", "warning", same,
            f"Downloaded archive is Build {bundled['build']}"
            + ("" if same else
               f", but the DrugAge homepage announces Build {site['build']} "
               f"({site.get('release_date')}, {site.get('entries')} entries). Data in this "
               "platform corresponds to the downloaded build, not the announced one."),
        ))
    return out


def validate_clean(raw: pd.DataFrame, clean: pd.DataFrame) -> list[CheckResult]:
    res = [CheckResult("clean.row_count", "error", len(raw) == len(clean),
                       f"raw={len(raw)} clean={len(clean)} rows")]
    res.append(CheckResult("clean.record_id_unique", "error", clean["record_id"].is_unique,
                           "record_id is unique"))
    if "drugage_id" in raw:
        lost = clean["drugage_id"].isna() & (raw["drugage_id"].str.strip() != "")
        res.append(_rule("clean.mapped.drugage_id", "error", lost,
                         "drugage_id: every raw value parsed", "{n} raw drugage_id values lost"))
    for col in [*SIGNIFICANCE_COLUMNS.values(), "is_itp", "pubmed_id"]:
        lost = clean[col].isna() & (raw[col if col != "is_itp" else "ITP"].str.strip() != "")
        res.append(_rule(f"clean.mapped.{col}", "error", lost,
                         f"{col}: every raw value mapped", f"{{n}} raw {col} values lost"))
    for src, dst in NUMERIC_COLUMNS.items():
        lost = clean[dst].isna() & (raw[src].str.strip() != "")
        res.append(_rule(f"clean.mapped.{dst}", "error", lost,
                         f"{dst}: every raw value parsed", f"{{n}} raw {src} values lost"))
    return res


def has_errors(results: list[CheckResult]) -> bool:
    return any(r.severity == "error" and not r.passed for r in results)


def format_report(results: list[CheckResult]) -> str:
    icon = {"error": "ERROR", "warning": "WARN ", "info": "info "}
    lines = []
    for r in results:
        status = "ok  " if r.passed else "FAIL"
        lines.append(f"[{icon[r.severity]}] {status} {r.check_id}: {r.message}")
    return "\n".join(lines)


# --- ITP individual lifespan data (sources/itp.py) --------------------------------------------
ITP_STATUS = {"dead", "removed"}
ITP_SEXES = {"m", "f"}
ITP_SITES = {"TJL", "UM", "UT"}
ITP_MAX_PLAUSIBLE_AGE_DAYS = 1800  # ~4.9 years; older UM-HET3 mice would deserve a look


def _itp_ids(mask: pd.Series, mice: pd.DataFrame) -> list[int]:
    return [int(i) for i in mice.loc[mask, "record_id"].head(MAX_EXAMPLES)]


def _itp_rule(check_id: str, severity: str, mask: pd.Series, mice: pd.DataFrame, ok: str,
              bad: str) -> CheckResult:
    n = int(mask.sum())
    return CheckResult(check_id, severity, n == 0, ok if n == 0 else bad.format(n=n), n,
                       _itp_ids(mask, mice))


def validate_itp(mice: pd.DataFrame, file_info: pd.DataFrame, treatments: pd.DataFrame,
                 manifest: dict[str, Any], snapshot_dir: Path | None = None) -> list[CheckResult]:
    """``mice`` = itp.clean_mice output with a 1-based ``record_id`` (position in the
    concatenated table; ``source_file`` + ``source_row`` locate the row in the spreadsheet)."""
    out: list[CheckResult] = []
    if snapshot_dir is not None:
        problems = verify_checksums(snapshot_dir, manifest)
        out.append(CheckResult("itp.checksums", "error", not problems,
                               "All ITP files match their recorded SHA-256" if not problems
                               else "; ".join(problems)))
    missing = file_info[file_info["missing_columns"] != ""]
    out.append(CheckResult(
        "itp.schema.columns", "error", missing.empty,
        f"{len(file_info)} sheets have all {len(EXPECTED_ITP_COLUMNS)} expected columns"
        if missing.empty else "; ".join(f"{r.source_file}: missing {r.missing_columns}"
                                        for r in missing.itertuples())))
    extra = file_info[file_info["extra_columns"] != ""]
    if not extra.empty:
        out.append(CheckResult("itp.schema.extra_columns", "info", False,
                               "Extra columns kept as file_note: " + "; ".join(
                                   f"{r.source_file}: {r.extra_columns}"
                                   for r in extra.itertuples())))
    out.append(CheckResult("itp.rows.nonempty", "error", len(mice) > 0, f"{len(mice)} mice",
                           len(mice)))
    if not missing.empty or mice.empty:
        return out
    file_cohort = "C" + mice["source_file"].str.extract(r"ITP_C(\d{4})_", expand=False)
    out.append(_itp_rule("itp.cohort_matches_file", "error", mice["cohort"] != file_cohort, mice,
                         "cohort column matches the file name in every row",
                         "{n} rows whose cohort differs from the file name"))
    out.append(_itp_rule("itp.status_values", "error",
                         ~mice["status"].str.lower().isin(ITP_STATUS).fillna(False), mice,
                         "status is 'dead' or 'removed' in every row",
                         "{n} rows with another status value"))
    out.append(_itp_rule("itp.dead_matches_status", "error",
                         mice["dead"].fillna(-1).astype(int) != mice["event"], mice,
                         "dead = 1 exactly when status = dead",
                         "{n} rows where dead disagrees with status"))
    out.append(_itp_rule("itp.age_present", "error",
                         mice["age_days"].isna() | (mice["age_days"].fillna(0) <= 0), mice,
                         "age (days) is a positive number in every row",
                         "{n} rows with missing / non-numeric / non-positive age"))
    out.append(_itp_rule("itp.age_plausible", "warning",
                         mice["age_days"].fillna(0) > ITP_MAX_PLAUSIBLE_AGE_DAYS, mice,
                         f"no age above {ITP_MAX_PLAUSIBLE_AGE_DAYS} days",
                         f"{{n}} mice older than {ITP_MAX_PLAUSIBLE_AGE_DAYS} days (check)"))
    out.append(_itp_rule("itp.sex_values", "error",
                         ~mice["sex"].isin(ITP_SEXES).fillna(False), mice,
                         "sex is m or f in every row", "{n} rows with another sex value"))
    out.append(_itp_rule("itp.site_values", "warning",
                         ~mice["site"].isin(ITP_SITES).fillna(False), mice,
                         "site is TJL, UM or UT in every row", "{n} rows with another site"))
    out.append(_itp_rule("itp.group_present", "error", mice["group_code"].isna(), mice,
                         "group present in every row", "{n} rows without group"))
    dup = mice.duplicated(["cohort", "mouse_id"], keep=False)
    out.append(_itp_rule("itp.duplicate_mouse_id", "warning", dup, mice,
                         "mouse id unique within each cohort",
                         "{n} rows share a mouse id with another row of the same cohort "
                         "(kept)"))
    out.append(_itp_rule("itp.file_notes", "info", mice["file_note"].notna(), mice,
                         "no row-level notes in the files",
                         "{n} rows carry a note from the file (see file_note)"))
    text_dose = mice["dose_raw"].notna() & mice["dose_value"].isna()
    out.append(_itp_rule("itp.dose_text", "info", text_dose, mice,
                         "every dose is a plain number",
                         "{n} rows have a non-numeric dose (kept verbatim, e.g. combinations)"))
    out.append(CheckResult(
        "itp.removed", "info", True,
        f"{int((mice['event'] == 0).sum())} mice removed from the study (censored at removal "
        "age; excluded from ITP-style medians)", int((mice["event"] == 0).sum())))
    codes = mice.loc[mice["group_code"] != "Control", ["cohort", "group_code"]].drop_duplicates()
    unmatched = [f"{r.cohort}:{r.group_code}" for r in codes.itertuples()
                 if match_treatment(treatments, r.cohort, r.group_code) is None]
    out.append(CheckResult(
        "itp.group_codes_in_treatment_table", "info", not unmatched,
        f"all {len(codes)} treatment group codes found in the MPD treatment table"
        if not unmatched else
        f"{len(unmatched)}/{len(codes)} group codes not found in the MPD treatment table "
        f"(shown as raw codes, not guessed): {', '.join(unmatched)}", len(unmatched)))
    skipped = manifest.get("skipped_files", [])
    if skipped:
        out.append(CheckResult("itp.skipped_files", "info", True,
                               "Not downloaded: " + "; ".join(
                                   f"{s['name']} ({s['reason']})" for s in skipped)))
    return out


def match_treatment(treatments: pd.DataFrame, cohort: str, group_code: str) -> str | None:
    """'exact' when the treatment table lists this cohort + code; 'dose_suffix' when the code is
    a table code plus a dose-level suffix (e.g. Res_hi for Res); otherwise None. No other
    (fuzzy / case-insensitive) matching."""
    t = treatments[treatments["cohort"] == cohort]
    if (t["group_code"] == group_code).any():
        return "exact"
    if any(str(group_code).startswith(f"{c}_") for c in t["group_code"].dropna()):
        return "dose_suffix"
    return None
