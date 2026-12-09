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
from longevity_lab.sources.drugage import EXPECTED_COLUMNS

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
) -> list[CheckResult]:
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
    extra = [c for c in cols if c not in EXPECTED_COLUMNS]
    results.append(CheckResult(
        "schema.columns", "error", not missing and not extra,
        "Columns match the expected DrugAge schema"
        if not missing and not extra else f"missing={missing} unexpected={extra}",
    ))
    if missing:
        return results  # row-level checks would fail on missing columns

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
    dup = raw.duplicated(keep="first")
    results.append(_rule("duplicates.exact_rows", "warning", dup,
                         "No exact duplicate rows",
                         "{n} rows are exact duplicates of an earlier row (kept, not removed)"))
    ws = pd.Series(False, index=raw.index)
    for c in cols:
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

    # --- release metadata ----------------------------------------------------------------
    if manifest is not None:
        results.extend(_release_checks(len(raw), manifest))
    return results


def _release_checks(n_rows: int, manifest: dict[str, Any]) -> list[CheckResult]:
    out = []
    bundled = manifest.get("bundled_release") or {}
    site = manifest.get("site_announced_release") or {}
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
