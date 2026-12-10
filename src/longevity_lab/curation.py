"""Manual review layer (phase 4b): ``curation/drugage_itp_review.toml``.

The review file records conclusions drawn from the ORIGINAL papers about records the automatic
cross-check could not settle (dose / start age / schedule mismatches, differing values, name
differences) plus aliases for ITP lifespan-file group codes that the MPD treatment table writes
differently. It is a separate, versioned layer: DrugAge and the raw ITP data are never edited.

What the build verifies automatically (``evaluate``):
* the schema: known topics / conclusions / reviewers / structure flags, unique ids;
* every referenced DrugAge ``record_id`` exists, every ``resolve_to`` group exists in the ITP
  lifespan files, and every alias file code exists in its cohort;
* **every evidence quote appears verbatim** (after ``pmc.normalize_text`` and case folding) in
  the cited text: a PMC full text (``PMC<id>``), a PubMed title + abstract (``PMID<id>``) or the
  saved MPD ITP1 project page (``MPD_ITP1``). A quote that is not found is a build error.
  Evidence with ``source = "url"`` (e.g. a PubChem lookup) records what was observed and when;
  it cannot be re-checked offline (``quote_check = not_applicable``);
* whether a PMC / PubMed source is the paper the DrugAge records cite (``same_paper``).

Evidence level: entries are **curated** conclusions. ``reviewer = "ai_drafted"`` means drafted
by the assistant from the quoted text; ``"ai_rechecked"`` means drafted and then checked again in
an independent second AI pass with its corrections applied. Neither has been confirmed by a
person (only ``"user_confirmed"`` has).
"""

from __future__ import annotations

import hashlib
import json
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab import config
from longevity_lab.provenance import list_snapshots, read_manifest
from longevity_lab.sources import itp, pmc
from longevity_lab.validate import CheckResult

REVIEW_FILE = Path("curation") / "drugage_itp_review.toml"
TOPICS = {"dose", "start_age", "schedule", "value", "significance", "name", "group_code"}
CONCLUSIONS = {"drugage_matches_source", "source_internally_inconsistent",
               "drugage_differs_from_source", "naming_variant", "resolved_by_elimination",
               "undetermined"}
REVIEWERS = {"ai_drafted", "ai_rechecked", "user_confirmed"}
STRUCTURE_FLAGS = {"uncertain", "mixture"}
MPD_SOURCE = "MPD_ITP1"
URL_SOURCE = "url"

SCHEMAS: dict[str, dict[str, str]] = {
    "curation_reviews": {
        "review_id": "string", "topic": "string", "drugage_record_ids": "string",
        "question": "string", "conclusion": "string", "explanation": "string",
        "resolve_cohort": "string", "resolve_group_code": "string",
        "structure_flag": "string", "reviewer": "string", "reviewed_on": "string",
        "n_evidence": "Int64", "n_quotes_verified": "Int64", "n_quotes_not_found": "Int64"},
    "curation_review_records": {"review_id": "string", "record_id": "Int64"},
    "curation_evidence": {
        "item_id": "string", "item_type": "string", "evidence_no": "Int64",
        "source": "string", "location": "string", "quote": "string", "url": "string",
        "observed": "string", "quote_check": "string", "source_pmid": "Int64",
        "same_paper": "boolean"},
    "curation_aliases": {
        "alias_id": "string", "cohort": "string", "file_group_code": "string",
        "mpd_group_code": "string", "compound_name": "string", "reviewer": "string",
        "note": "string", "evidence_verified": "boolean"},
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


@dataclass
class Curation:
    tables: dict[str, pd.DataFrame]
    results: list[CheckResult] = field(default_factory=list)
    snapshots: list[dict[str, Any]] = field(default_factory=list)

    @property
    def overrides(self) -> dict[int, dict]:
        """record_id -> {cohort, group_code, review_id} for reviews with ``resolve_to``."""
        r = self.tables["curation_reviews"].dropna(subset=["resolve_cohort"])
        rec = self.tables["curation_review_records"]
        out = {}
        for row in rec[rec["review_id"].isin(r["review_id"])].itertuples():
            rv = r[r["review_id"] == row.review_id].iloc[0]
            out[int(row.record_id)] = {"cohort": rv["resolve_cohort"],
                                       "group_code": rv["resolve_group_code"],
                                       "review_id": row.review_id}
        return out

    @property
    def review_ids(self) -> dict[int, str]:
        """record_id -> comma-separated ids of every review that mentions it."""
        rec = self.tables["curation_review_records"]
        return {int(k): ",".join(sorted(g)) for k, g in rec.groupby("record_id")["review_id"]}

    @property
    def aliases(self) -> dict[tuple[str, str], dict]:
        """(cohort, file group code) -> {mpd_group_code, compound_name, alias_id}."""
        a = self.tables["curation_aliases"]
        return {(r.cohort, r.file_group_code): {
            "mpd_group_code": None if pd.isna(r.mpd_group_code) else r.mpd_group_code,
            "compound_name": r.compound_name, "alias_id": r.alias_id} for r in a.itertuples()}


def empty(results: list[CheckResult] | None = None) -> Curation:
    return Curation({t: conform(t, None) for t in SCHEMAS}, results or [])


def mpd_page_text(page_html: str) -> str:
    """The MPD project page as normalised plain text (table cells separated by spaces)."""
    return pmc.normalize_text(itp._text(page_html))


def _quote_check(ev: dict, texts: dict[str, str] | None, mpd_text: str | None) -> str:
    src = ev.get("source")
    if src == URL_SOURCE:
        return "not_applicable"
    if not ev.get("quote"):
        return "missing_quote"
    text = mpd_text if src == MPD_SOURCE else (texts or {}).get(src)
    if text is None:
        return "source_not_fetched"
    return "verified" if pmc.contains_quote(text, ev["quote"]) else "not_found"


def _source_pmid(src: str, article_pmids: dict[str, int]) -> int | None:
    if src.startswith("PMID"):
        return int(src[4:])
    return article_pmids.get(src)


def evaluate(doc: dict, *, record_pmids: dict[int, int | None],
             groups: set[tuple[str, str]] | None, texts: dict[str, str] | None,
             mpd_text: str | None, article_pmids: dict[str, int] | None = None) -> Curation:
    """Check a parsed review document against the data it refers to.

    ``record_pmids``: DrugAge record_id -> PubMed ID; ``groups``: (cohort, group code) pairs in
    the ITP lifespan files (None = ITP not fetched); ``texts``: ``pmc.load_texts`` output (None =
    PMC not fetched); ``mpd_text``: ``mpd_page_text`` of the saved MPD page."""
    article_pmids = article_pmids or {}
    problems: list[str] = []
    reviews, links, evidence, aliases = [], [], [], []
    seen: set[str] = set()

    def ev_rows(item_id: str, item_type: str, evs: list[dict], pmids: set[int]) -> list[dict]:
        rows = []
        for i, ev in enumerate(evs, 1):
            src = str(ev.get("source", ""))
            if not src:
                problems.append(f"{item_id} evidence {i}: no source")
            elif src == URL_SOURCE and not (ev.get("url") and ev.get("observed")):
                problems.append(f"{item_id} evidence {i}: url evidence needs url + observed")
            elif src not in (URL_SOURCE, MPD_SOURCE) and not (
                    src.startswith("PMC") or src.startswith("PMID")):
                problems.append(f"{item_id} evidence {i}: unknown source {src!r}")
            spmid = _source_pmid(src, article_pmids) if src[:3] == "PMC" or src[:4] == "PMID" \
                else None
            rows.append({"item_id": item_id, "item_type": item_type, "evidence_no": i,
                         "source": src, "location": ev.get("location"),
                         "quote": ev.get("quote"), "url": ev.get("url"),
                         "observed": ev.get("observed"),
                         "quote_check": _quote_check(ev, texts, mpd_text),
                         "source_pmid": spmid,
                         "same_paper": None if spmid is None or not pmids
                         else spmid in pmids})
        if not rows:
            problems.append(f"{item_id}: no evidence")
        return rows

    for r in doc.get("review", []):
        rid = str(r.get("id", ""))
        if not rid or rid in seen:
            problems.append(f"review id {rid!r} missing or duplicated")
        seen.add(rid)
        for key, allowed in (("topic", TOPICS), ("conclusion", CONCLUSIONS),
                             ("reviewer", REVIEWERS)):
            if r.get(key) not in allowed:
                problems.append(f"{rid}: {key} {r.get(key)!r} not in {sorted(allowed)}")
        if r.get("structure_flag") not in (None, *STRUCTURE_FLAGS):
            problems.append(f"{rid}: structure_flag {r['structure_flag']!r}")
        ids = [int(i) for i in r.get("drugage_record_ids", [])]
        if not ids:
            problems.append(f"{rid}: no drugage_record_ids")
        missing = [i for i in ids if i not in record_pmids]
        if missing:
            problems.append(f"{rid}: DrugAge record_id(s) not in this snapshot: {missing}")
        res = r.get("resolve_to") or {}
        if res and groups is not None and (res.get("cohort"), res.get("group_code")) \
                not in groups:
            problems.append(f"{rid}: resolve_to {res.get('cohort')}:{res.get('group_code')} "
                            "is not a group in the ITP lifespan files")
        pmids = {p for i in ids if (p := record_pmids.get(i)) is not None}
        evs = ev_rows(rid, "review", r.get("evidence", []), pmids)
        evidence += evs
        links += [{"review_id": rid, "record_id": i} for i in ids]
        reviews.append({
            "review_id": rid, "topic": r.get("topic"),
            "drugage_record_ids": ",".join(map(str, ids)), "question": r.get("question"),
            "conclusion": r.get("conclusion"), "explanation": r.get("explanation"),
            "resolve_cohort": res.get("cohort"), "resolve_group_code": res.get("group_code"),
            "structure_flag": r.get("structure_flag"), "reviewer": r.get("reviewer"),
            "reviewed_on": str(r.get("reviewed_on", "")) or None,
            "n_evidence": len(evs),
            "n_quotes_verified": sum(e["quote_check"] == "verified" for e in evs),
            "n_quotes_not_found": sum(e["quote_check"] == "not_found" for e in evs)})

    for a in doc.get("alias", []):
        aid = str(a.get("id", ""))
        if not aid or aid in seen:
            problems.append(f"alias id {aid!r} missing or duplicated")
        seen.add(aid)
        if a.get("reviewer") not in REVIEWERS:
            problems.append(f"{aid}: reviewer {a.get('reviewer')!r}")
        if not a.get("compound_name"):
            problems.append(f"{aid}: no compound_name")
        evs = ev_rows(aid, "alias", a.get("evidence", []), set())
        evidence += evs
        ok = all(e["quote_check"] == "verified" for e in evs)
        for code in a.get("file_group_codes", []):
            if groups is not None and (a.get("cohort"), code) not in groups:
                problems.append(f"{aid}: {a.get('cohort')}:{code} not in the ITP lifespan files")
            aliases.append({"alias_id": aid, "cohort": a.get("cohort"), "file_group_code": code,
                            "mpd_group_code": a.get("mpd_group_code"),
                            "compound_name": a.get("compound_name"),
                            "reviewer": a.get("reviewer"), "note": a.get("note"),
                            "evidence_verified": ok})

    ev = pd.DataFrame(evidence)
    tables = {"curation_reviews": pd.DataFrame(reviews),
              "curation_review_records": pd.DataFrame(links), "curation_evidence": ev,
              "curation_aliases": pd.DataFrame(aliases)}
    tables = {t: conform(t, df) for t, df in tables.items()}
    ev = tables["curation_evidence"]
    results = [CheckResult(
        "curation.schema", "error", not problems,
        f"{len(reviews)} reviews, {len({a['alias_id'] for a in aliases})} group-code aliases "
        f"({len(aliases)} file codes): structure and references OK"
        if not problems else f"{len(problems)} problem(s) in {REVIEW_FILE}: "
        + "; ".join(problems[:10]), len(problems))]

    nf = ev[ev["quote_check"].isin(["not_found", "missing_quote"])]
    unchecked = ev[ev["quote_check"] == "source_not_fetched"]
    n_ver = int((ev["quote_check"] == "verified").sum())
    results.append(CheckResult(
        "curation.quotes", "error", nf.empty,
        f"{n_ver} evidence quotes found verbatim in the cited text"
        + (f"; {len(unchecked)} not checkable (source not fetched: "
           f"{', '.join(sorted(set(unchecked['source'])))}; run `longevity-lab fetch-pmc`)"
           if len(unchecked) else "")
        + (f"; {int((ev['quote_check'] == 'not_applicable').sum())} url observations "
           "(not checkable offline)" if (ev["quote_check"] == "not_applicable").any() else "")
        if nf.empty else
        f"{len(nf)} quote(s) NOT found in the cited text: "
        + "; ".join(f"{r.item_id} #{r.evidence_no} ({r.source})" for r in nf.head(10).itertuples()),
        len(nf)))
    if len(unchecked):
        results.append(CheckResult("curation.quotes_unchecked", "warning", False,
                                   f"{len(unchecked)} quote(s) could not be checked because "
                                   "their source text is not in the PMC snapshot",
                                   len(unchecked)))
    other = ev[ev["same_paper"].eq(False).fillna(False)]
    results.append(CheckResult(
        "curation.same_paper", "warning", other.empty,
        "every PMC / PubMed evidence source is the paper cited by its DrugAge records"
        if other.empty else
        f"{len(other)} evidence item(s) come from a paper other than the one the DrugAge records "
        "cite: " + ", ".join(f"{r.item_id} ({r.source})" for r in other.head(10).itertuples()),
        len(other)))
    rv = tables["curation_reviews"]
    n_draft = int((rv["reviewer"] != "user_confirmed").sum()) + int(
        (tables["curation_aliases"].drop_duplicates("alias_id")["reviewer"]
         != "user_confirmed").sum())
    counts = rv["conclusion"].value_counts().to_dict()
    results.append(CheckResult(
        "curation.status", "info", True,
        f"manual review: {len(rv)} reviews ("
        + ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
        + f"); {n_draft} entries drafted by the assistant and not yet confirmed by a person"))
    return Curation(tables, results)


def load(clean_drugage: pd.DataFrame, itp_mice: pd.DataFrame, page_html: str | None,
         path: Path | None = None) -> Curation:
    """Read the review file and check it against this build's data (see ``evaluate``)."""
    path = path or config.project_root() / REVIEW_FILE
    if not path.is_file():
        return empty([CheckResult("curation.file", "info", True,
                                  f"no manual review file ({REVIEW_FILE})")])
    raw = path.read_bytes()
    doc = tomllib.loads(raw.decode("utf-8"))
    record_pmids = {int(r): (None if pd.isna(p) else int(p)) for r, p in
                    zip(clean_drugage["record_id"], clean_drugage["pubmed_id"], strict=True)}
    groups = (None if itp_mice.empty else
              set(zip(itp_mice["cohort"], itp_mice["group_code"], strict=True)))
    snaps = list_snapshots(config.raw_dir(pmc.SOURCE))
    texts, article_pmids, snapshots = None, {}, []
    if snaps:
        manifest = read_manifest(snaps[-1])
        texts = pmc.load_texts(snaps[-1])
        article_pmids = {a["pmcid"]: int(a["pmid"]) for a in manifest.get("articles", [])
                         if a.get("pmid")}
        snapshots.append({"source": pmc.SOURCE, "snapshot_id": snaps[-1].name,
                          "manifest_json": json.dumps(manifest, ensure_ascii=False)})
    cur = evaluate(doc, record_pmids=record_pmids, groups=groups, texts=texts,
                   mpd_text=mpd_page_text(page_html) if page_html else None,
                   article_pmids=article_pmids)
    sha = hashlib.sha256(raw).hexdigest()
    snapshots.append({"source": "curation", "snapshot_id": sha[:12],
                      "manifest_json": json.dumps({"path": str(REVIEW_FILE), "sha256": sha},
                                                  ensure_ascii=False)})
    cur.snapshots = snapshots
    return cur


def apply_aliases(mice: pd.DataFrame, aliases: dict[tuple[str, str], dict]) -> pd.DataFrame:
    """Set ``treatment_match = 'alias'`` for file codes covered by a reviewed alias (only where
    the automatic match found nothing)."""
    if mice.empty or not aliases:
        return mice
    out = mice.copy()
    key = pd.Series(list(zip(out["cohort"], out["group_code"], strict=True)), index=out.index)
    hit = key.map(lambda k: k in aliases) & out["treatment_match"].isna()
    out.loc[hit, "treatment_match"] = "alias"
    return out


def sources_to_fetch(path: Path | None = None) -> tuple[list[str], list[int]]:
    """PMC ids and PubMed ids cited as evidence in the review file (for ``fetch-pmc``)."""
    path = path or config.project_root() / REVIEW_FILE
    doc = tomllib.loads(path.read_text(encoding="utf-8"))
    srcs = {str(e.get("source", "")) for item in doc.get("review", []) + doc.get("alias", [])
            for e in item.get("evidence", [])}
    return (sorted(s for s in srcs if s.startswith("PMC")),
            sorted(int(s[4:]) for s in srcs if s.startswith("PMID")))
