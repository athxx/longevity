"""Cleaning of the raw DrugAge table.

Rules (all non-destructive; the raw table is kept verbatim alongside the clean one):

* ``record_id`` = 1-based row position in the raw CSV, so every clean row traces back to raw.
* Leading/trailing whitespace is stripped; empty strings become NULL.
* Numeric effect columns are parsed to float. Non-numeric values become NULL *and* are reported
  by validation (they are never silently dropped).
* Significance codes are mapped as published: ``S`` -> significant, ``NS`` -> not_significant,
  ``NA`` -> not_reported. ``not_reported`` means DrugAge gives no significance information; we do
  not infer one.
* Dosage, age at initiation and treatment duration stay as free text: units are heterogeneous
  (mM, %, mg/kg, ppm ...) and converting them would require assumptions we do not make.
* Rows are never deleted or deduplicated here; duplicates are flagged by validation.
* JSON-feed snapshots add ``drugage_id`` (DrugAge's own record id), ``drugage_pubchem_cid``
  (the PubChem CID DrugAge assigns to the compound), ``control_average``, ``pvalue``, ``notes``.
"""

from __future__ import annotations

import pandas as pd

SIGNIFICANCE_MAP = {"S": "significant", "NS": "not_significant", "NA": "not_reported"}
ITP_MAP = {"Yes": True, "No": False}

NUMERIC_COLUMNS = {
    "avg_lifespan_change_percent": "avg_lifespan_change_pct",
    "max_lifespan_change_percent": "max_lifespan_change_pct",
    "weight_change_percent": "weight_change_pct",
}
SIGNIFICANCE_COLUMNS = {
    "avg_lifespan_significance": "avg_lifespan_significance",
    "max_lifespan_significance": "max_lifespan_significance",
    "weight_change_significance": "weight_change_significance",
}
TEXT_COLUMNS = [
    "compound_name",
    "species",
    "strain",
    "dosage",
    "age_at_initiation",
    "treatment_duration",
    "gender",
]


def load_raw_csv(path) -> pd.DataFrame:
    """Read every cell as text, exactly as published ('NA' stays the string 'NA')."""
    return pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8")


def _strip(s: pd.Series) -> pd.Series:
    return s.astype("string").str.strip()


def _blank_to_na(s: pd.Series) -> pd.Series:
    s = _strip(s)
    return s.mask(s == "")


# Unicode hyphens/dashes/minus that appear in published compound names (e.g. U+2010).
UNICODE_DASHES = "\u2010\u2011\u2012\u2013\u2014\u2212"
_DASH_TABLE = str.maketrans(dict.fromkeys(UNICODE_DASHES, "-"))


def normalize_name(text: str) -> str:
    """Search normalisation: Unicode dashes -> '-', case-folded, whitespace collapsed."""
    return " ".join(text.translate(_DASH_TABLE).casefold().split())


def compound_key(s: pd.Series) -> pd.Series:
    return _strip(s).map(normalize_name, na_action="ignore").astype("string")


def clean_drugage(raw: pd.DataFrame, snapshot_id: str) -> pd.DataFrame:
    out = pd.DataFrame(index=raw.index)
    out["record_id"] = pd.Series(range(1, len(raw) + 1), index=raw.index, dtype="Int64")
    for col in TEXT_COLUMNS:
        out[col] = _blank_to_na(raw[col])
    out["compound_key"] = compound_key(raw["compound_name"])
    for src, dst in NUMERIC_COLUMNS.items():
        out[dst] = pd.to_numeric(_blank_to_na(raw[src]), errors="coerce").astype("Float64")
    for src, dst in SIGNIFICANCE_COLUMNS.items():
        out[dst] = _strip(raw[src]).map(SIGNIFICANCE_MAP).astype("string")
    out["is_itp"] = _strip(raw["ITP"]).map(ITP_MAP).astype("boolean")
    out["pubmed_id"] = pd.to_numeric(_blank_to_na(raw["pubmed_id"]), errors="coerce").astype(
        "Int64"
    )
    out["pubmed_url"] = (
        "https://pubmed.ncbi.nlm.nih.gov/" + out["pubmed_id"].astype("string") + "/"
    )
    # Fields only present in the JSON feed (NULL for CSV snapshots). Kept as published text,
    # except IDs which are parsed to integers (validation reports any that fail to parse).
    def opt(col: str) -> pd.Series:
        if col in raw:
            return _blank_to_na(raw[col])
        return pd.Series(pd.NA, index=raw.index, dtype="string")

    out["drugage_id"] = pd.to_numeric(opt("drugage_id"), errors="coerce").astype("Int64")
    out["drugage_pubchem_cid"] = pd.to_numeric(opt("pubchem_cid"), errors="coerce").astype(
        "Int64")
    out["control_average"] = opt("control_average")  # control-group lifespan, unit not given
    out["pvalue"] = opt("pvalue")
    out["notes"] = opt("notes")
    out["snapshot_id"] = snapshot_id
    return out.reset_index(drop=True)
