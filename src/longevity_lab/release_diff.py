"""Record-level comparison between the official CSV bundle and the JSON feed of one snapshot.

Records have no shared id across the two formats, so the comparison is done on the 15 published
CSV fields (whitespace-stripped):

1. Rows identical on all 15 fields are 'unchanged' (multiset match, so duplicates count).
2. Remaining rows are grouped by (compound_name, species, pubmed_id) = "one compound tested in
   one species in one paper":
   * group only in JSON  -> 'added'
   * group only in CSV   -> 'removed'
   * group on both sides -> 'revised' (old rows and new rows are listed side by side; we do NOT
     guess which old row became which new row).
"""

from __future__ import annotations

from collections import Counter, defaultdict

import pandas as pd

from longevity_lab.sources.drugage import EXPECTED_COLUMNS

GROUP = ("compound_name", "species", "pubmed_id")
COLUMNS = ["change_type", "side", "record_id", "drugage_id", *EXPECTED_COLUMNS]


def _tuples(df: pd.DataFrame) -> list[tuple[str, ...]]:
    core = df[list(EXPECTED_COLUMNS)].astype(str).apply(lambda s: s.str.strip())
    return list(core.itertuples(index=False, name=None))


def diff(csv_raw: pd.DataFrame, json_raw: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    ct, jt = _tuples(csv_raw), _tuples(json_raw)
    left_c = Counter(ct) - Counter(jt)
    left_j = Counter(jt) - Counter(ct)
    gi = [EXPECTED_COLUMNS.index(c) for c in GROUP]

    def leftovers(tuples, remaining):
        rem = Counter(remaining)
        out = defaultdict(list)
        for i, t in enumerate(tuples):
            if rem[t] > 0:
                rem[t] -= 1
                out[tuple(t[k] for k in gi)].append(i)
        return out

    oc, oj = leftovers(ct, left_c), leftovers(jt, left_j)
    rows = []
    jid = json_raw["drugage_id"] if "drugage_id" in json_raw else pd.Series("", json_raw.index)

    def emit(kind, side, idxs, tuples, ids=None):
        for i in idxs:
            rows.append([kind, side, i + 1, ids.iloc[i] if ids is not None else "",
                         *tuples[i]])

    for g in sorted(set(oc) | set(oj)):
        if g in oc and g in oj:
            emit("revised", "csv", oc[g], ct)
            emit("revised", "json", oj[g], jt, jid)
        elif g in oj:
            emit("added", "json", oj[g], jt, jid)
        else:
            emit("removed", "csv", oc[g], ct)
    df = pd.DataFrame(rows, columns=COLUMNS).astype({"record_id": "Int64"})
    summary = {
        "csv_rows": len(ct), "json_rows": len(jt),
        "unchanged": len(ct) - sum(left_c.values()),
        "revised_groups": sum(1 for g in oc if g in oj),
        "revised_csv_rows": sum(len(oc[g]) for g in oc if g in oj),
        "revised_json_rows": sum(len(oj[g]) for g in oj if g in oc),
        "added_groups": sum(1 for g in oj if g not in oc),
        "added_rows": sum(len(oj[g]) for g in oj if g not in oc),
        "removed_groups": sum(1 for g in oc if g not in oj),
        "removed_rows": sum(len(oc[g]) for g in oc if g not in oj),
    }
    return df, summary
