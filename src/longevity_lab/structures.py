"""Phase 4c: which chemical structure should analyses use for each DrugAge compound?

``compound_identifiers`` (annotations.py) records the PubChem record DrugAge supplies or the name
lookup finds. That record is often not the structure a structure-based analysis should use:
a salt (diphenhydramine *hydrochloride*), a metal salt whose active species may be the metal
(copper gluconate), a mixture (silymarin), or simply a wrong CID. ``compound_structures`` gives,
per DrugAge compound, a ``structure_status`` and - when usable - the **analysis structure**:

Automatic rules (deterministic, in this order; ``basis`` names the rule):
1. a manual review in ``curation/structure_review.toml`` decides (``basis`` = review id);
2. no unique PubChem record                     -> ``no_structure``
3. formula without carbon                       -> ``excluded_inorganic``
4. any metal other than Li/Na/K/Rb/Cs           -> ``excluded_metal`` (the active species may be
   the metal ion, and PubChem's "parent" of a metal salt / complex is the organic ligand without
   the metal - e.g. EUK-8 without manganese, chlorophyll without magnesium - a different
   substance)
5. one covalent unit                            -> ``single_component`` (record used as is)
6. salt / hydrate with a PubChem parent compound that is one organic covalent unit
                                                -> ``salt_parent`` (analysis structure = parent)
7. otherwise                                    -> ``needs_review``

A review can also choose a different CID (``decision = "use_cid"``) or exclude the compound
(``decision = "exclude"``, e.g. mixtures). Every review fact is **structured evidence checked
against the saved raw responses** at build time (PubChem properties / parent / components /
name and InChIKey lookups / description text, ChEMBL molecules, DrugAge's CID); a fact that
does not match is a build error.

``chembl_check`` compares the analysis structure with the ChEMBL molecule the compound was
linked to (annotations.py): ``same`` (InChIKey), ``same_record`` (ChEMBL holds the same salt
record whose parent we use), ``same_connectivity`` (first InChIKey block: same skeleton,
stereo / charge / protonation differ), ``differs``, ``no_chembl_structure``, ``no_chembl``.
Unreviewed ``differs`` and ``needs_review`` form the review queue.

Evidence level: automatic rules = deterministic processing of database records; reviews =
curated (``reviewer`` ai_drafted / ai_rechecked until a person confirms -> user_confirmed).
Nothing here changes the raw data.
"""

from __future__ import annotations

import hashlib
import json
import re
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab import config
from longevity_lab.provenance import read_manifest
from longevity_lab.sources import pmc, pubchem_structure
from longevity_lab.validate import CheckResult

REVIEW_FILE = Path("curation") / "structure_review.toml"
ALKALI = {"Li", "Na", "K", "Rb", "Cs"}
METALS = ALKALI | {
    "Be", "Mg", "Ca", "Sr", "Ba", "Al", "Ga", "In", "Tl", "Sn", "Pb", "Bi", "Sc", "Ti", "V", "Cr",
    "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Y", "Zr", "Nb", "Mo", "Ru", "Rh", "Pd", "Ag", "Cd", "Hf",
    "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Th", "U"}
USABLE = ("single_component", "salt_parent", "reviewed")
STATUSES = USABLE + ("excluded_inorganic", "excluded_metal", "excluded_by_review",
                     "needs_review", "no_structure")
ISSUES = {"wrong_cid", "mixture", "polymer", "extract", "salt_component", "representation",
          "stereo", "metal", "name_only_match"}
CONCLUSIONS = {"drugage_cid_wrong", "mixture_no_single_structure", "polymer_no_structure",
               "name_is_extract", "salt_main_component", "same_compound_other_representation",
               "stereo_differs", "synonym_match_unverified", "other_database_differs",
               "uncertain"}
DECISIONS = {"use_cid", "exclude"}
REVIEWERS = {"ai_drafted", "ai_rechecked", "user_confirmed"}
EVIDENCE_SOURCES = {"PUBCHEM_CID", "PUBCHEM_PARENT", "PUBCHEM_COMPONENTS", "PUBCHEM_NAME",
                    "PUBCHEM_INCHIKEY", "PUBCHEM_DESCRIPTION", "CHEMBL", "DRUGAGE", "PAPER",
                    "url"}
CHEMBL_FIELDS = {"pref_name", "inchikey", "full_molformula"}
PUBCHEM_FIELDS = {"Title", "MolecularFormula", "InChIKey", "CovalentUnitCount", "SMILES"}
_ELEMENT_RE = re.compile(r"[A-Z][a-z]?")

SCHEMAS: dict[str, dict[str, str]] = {
    "compound_structures": {
        "compound_key": "string", "compound_name": "string", "record_cid": "Int64",
        "id_source": "string", "record_title": "string", "record_formula": "string",
        "covalent_unit_count": "Int64", "structure_status": "string", "basis": "string",
        "note": "string", "analysis_cid": "Int64", "analysis_title": "string",
        "analysis_formula": "string", "analysis_inchikey": "string", "analysis_smiles": "string",
        "molecule_chembl_id": "string", "chembl_inchikey": "string", "chembl_check": "string",
        "name_check": "string", "name_lookup_cids": "string",
        "review_id": "string", "reviewer": "string"},
    "structure_reviews": {
        "review_id": "string", "compound_key": "string", "compound_name": "string",
        "issue": "string", "conclusion": "string", "decision": "string",
        "analysis_cid": "Int64", "explanation": "string", "reviewer": "string",
        "reviewed_on": "string", "n_evidence": "Int64", "n_verified": "Int64",
        "n_failed": "Int64"},
    "structure_review_evidence": {
        "review_id": "string", "evidence_no": "Int64", "source": "string", "key": "string",
        "field": "string", "expected": "string", "observed": "string", "check": "string"},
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


def elements(formula: str | None) -> set[str]:
    return set(_ELEMENT_RE.findall(formula)) if isinstance(formula, str) else set()


@dataclass
class Facts:
    """Everything evidence can be checked against (all from saved raw responses)."""
    props: dict[int, dict] = field(default_factory=dict)      # PubChem CID -> properties
    parent: dict[int, int | None] = field(default_factory=dict)
    components: dict[int, list[int]] = field(default_factory=dict)
    names: dict[str, list[int]] = field(default_factory=dict)
    inchikeys: dict[str, list[int]] = field(default_factory=dict)
    descriptions: dict[int, str] = field(default_factory=dict)
    chembl: dict[str, dict] = field(default_factory=dict)  # ChEMBL id -> pref_name/inchikey/...
    drugage_cid: dict[str, int] = field(default_factory=dict)  # compound name -> DrugAge CID
    papers: dict[str, str] | None = None                       # pmc.load_texts (None: no PMC)
    fetched: bool = False                                      # pubchem_structure available


def facts_from(ci: pd.DataFrame, chembl_molecules: pd.DataFrame,
               struct: dict[str, Any] | None) -> Facts:
    f = Facts()
    for r in ci.dropna(subset=["pubchem_cid"]).itertuples():
        f.props[int(r.pubchem_cid)] = {
            "Title": r.pubchem_title, "MolecularFormula": r.molecular_formula,
            "InChIKey": r.inchikey, "SMILES": r.smiles,
            "CovalentUnitCount": None if pd.isna(r.covalent_unit_count)
            else int(r.covalent_unit_count)}
        if r.id_source == "drugage":
            f.drugage_cid[r.query_name] = int(r.pubchem_cid)
    if struct:
        f.fetched = True
        f.props.update({int(k): v for k, v in struct["properties"].items()})
        for k in ("parent", "components", "names", "inchikeys", "descriptions"):
            setattr(f, k, struct[k])
    for r in chembl_molecules.itertuples():
        f.chembl.setdefault(r.molecule_chembl_id, {"pref_name": r.chembl_pref_name,
                                                   "inchikey": r.inchikey})
    return f


def chembl_raw_molecules(snapshot_dir: Path) -> dict[str, dict]:
    """ChEMBL id -> {pref_name, inchikey, full_molformula} from the saved molecule responses."""
    from longevity_lab.provenance import read_jsonl

    out: dict[str, dict] = {}
    for name in ("molecules.jsonl", "synonym_lookup.jsonl"):
        p = snapshot_dir / name
        for rec in read_jsonl(p) if p.is_file() else []:
            if rec.get("status") != 200 or not rec.get("body"):
                continue
            for m in json.loads(rec["body"]).get("molecules", []):
                out[m["molecule_chembl_id"]] = {
                    "pref_name": m.get("pref_name"),
                    "inchikey": (m.get("molecule_structures") or {}).get("standard_inchi_key"),
                    "full_molformula": (m.get("molecule_properties") or {})
                    .get("full_molformula")}
    return out


def _norm_list(v) -> list[int]:
    return sorted(int(x) for x in (v if isinstance(v, list) else [v]))


def check_evidence(ev: dict, f: Facts) -> tuple[str, str, str, str]:
    """(key, field, observed, check) - check is verified / mismatch / not_fetched /
    not_applicable / invalid."""
    src = ev.get("source")
    exp = ev.get("value")
    if src == "url":
        ok = ev.get("url") and ev.get("observed")
        return ev.get("url") or "", "", ev.get("observed") or "", \
            "not_applicable" if ok else "invalid"
    if src == "PUBCHEM_CID":
        cid, fld = int(ev.get("cid", 0)), ev.get("field")
        if fld not in PUBCHEM_FIELDS:
            return str(cid), str(fld), "", "invalid"
        p = f.props.get(cid)
        if p is None:
            return str(cid), fld, "", "not_fetched"
        obs = p.get(fld)
        return str(cid), fld, str(obs), "verified" if str(obs) == str(exp) else "mismatch"
    if src in ("PUBCHEM_PARENT", "PUBCHEM_COMPONENTS", "PUBCHEM_DESCRIPTION"):
        cid = int(ev.get("cid", 0))
        table = {"PUBCHEM_PARENT": f.parent, "PUBCHEM_COMPONENTS": f.components,
                 "PUBCHEM_DESCRIPTION": f.descriptions}[src]
        if cid not in table:
            return str(cid), "", "", "not_fetched"
        obs = table[cid]
        if src == "PUBCHEM_PARENT":
            ok = (obs is None and exp == "none") or (obs is not None and exp == obs)
            return str(cid), "parent", "none" if obs is None else str(obs), \
                "verified" if ok else "mismatch"
        if src == "PUBCHEM_COMPONENTS":
            return str(cid), "components", json.dumps(obs), \
                "verified" if sorted(obs) == _norm_list(exp) else "mismatch"
        quote = ev.get("quote") or ""
        return str(cid), "description", quote, \
            "verified" if quote and pmc.contains_quote(pmc.normalize_text(obs), quote) \
            else "mismatch"
    if src in ("PUBCHEM_NAME", "PUBCHEM_INCHIKEY"):
        key = ev.get("name") if src == "PUBCHEM_NAME" else ev.get("inchikey")
        table = f.names if src == "PUBCHEM_NAME" else f.inchikeys
        if key not in table:
            return str(key), "cids", "", "not_fetched"
        obs = table[key]
        return str(key), "cids", json.dumps(obs), \
            "verified" if sorted(obs) == _norm_list(exp) else "mismatch"
    if src == "PAPER":
        pid, quote = str(ev.get("paper", "")), ev.get("quote") or ""
        if f.papers is None or pid not in f.papers:
            return pid, "text", quote, "not_fetched"
        return pid, "text", quote, \
            "verified" if quote and pmc.contains_quote(f.papers[pid], quote) else "mismatch"
    if src == "CHEMBL":
        cid, fld = ev.get("chembl_id"), ev.get("field")
        if fld not in CHEMBL_FIELDS:
            return str(cid), str(fld), "", "invalid"
        m = f.chembl.get(cid)
        if m is None:
            return str(cid), fld, "", "not_fetched"
        obs = m.get(fld)
        return str(cid), fld, str(obs), "verified" if str(obs) == str(exp) else "mismatch"
    if src == "DRUGAGE":
        name = ev.get("compound_name")
        obs = f.drugage_cid.get(name)
        return str(name), "pubchem_cid", str(obs), \
            "verified" if obs is not None and obs == exp else "mismatch"
    return "", "", "", "invalid"


def sources_to_fetch(path: Path | None = None) -> dict[str, list]:
    """Names / InChIKeys / description CIDs / CIDs that the review file's evidence needs."""
    path = path or config.project_root() / REVIEW_FILE
    out: dict[str, set] = {"names": set(), "inchikeys": set(), "descriptions": set(),
                           "cids": set(), "papers": set()}
    if path.is_file():
        for r in tomllib.loads(path.read_text(encoding="utf-8")).get("review", []):
            if r.get("analysis_cid"):
                out["cids"].add(int(r["analysis_cid"]))
            for e in r.get("evidence", []):
                s = e.get("source")
                if s == "PUBCHEM_NAME":
                    out["names"].add(e["name"])
                elif s == "PUBCHEM_INCHIKEY":
                    out["inchikeys"].add(e["inchikey"])
                elif s == "PUBCHEM_DESCRIPTION":
                    out["descriptions"].add(int(e["cid"]))
                elif s in ("PUBCHEM_CID", "PUBCHEM_PARENT", "PUBCHEM_COMPONENTS"):
                    out["cids"].add(int(e["cid"]))
                elif s == "PAPER":
                    out["papers"].add(str(e["paper"]))
    return {k: sorted(v) for k, v in out.items()}


def evaluate_reviews(doc: dict, ci: pd.DataFrame, f: Facts
                     ) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    key_of = dict(zip(ci["query_name"], ci["compound_key"], strict=True))
    problems: list[str] = []
    reviews, evidence, seen, seen_keys = [], [], set(), set()
    for r in doc.get("review", []):
        rid = str(r.get("id", ""))
        if not rid or rid in seen:
            problems.append(f"review id {rid!r} missing or duplicated")
        seen.add(rid)
        name = r.get("compound_name")
        ckey = key_of.get(name)
        if ckey is None:
            problems.append(f"{rid}: DrugAge compound {name!r} not found")
        elif ckey in seen_keys:
            problems.append(f"{rid}: {name!r} reviewed twice")
        seen_keys.add(ckey)
        for k, allowed in (("issue", ISSUES), ("conclusion", CONCLUSIONS),
                           ("decision", DECISIONS), ("reviewer", REVIEWERS)):
            if r.get(k) not in allowed:
                problems.append(f"{rid}: {k} {r.get(k)!r} not in {sorted(allowed)}")
        acid = r.get("analysis_cid")
        if r.get("decision") == "use_cid":
            if not acid:
                problems.append(f"{rid}: decision use_cid needs analysis_cid")
            elif f.fetched and int(acid) not in f.props:
                problems.append(f"{rid}: analysis_cid {acid} has no saved PubChem properties")
            elif f.fetched and (f.props[int(acid)].get("CovalentUnitCount") or 0) > 1:
                problems.append(f"{rid}: analysis_cid {acid} is not a single covalent unit")
        rows = []
        for i, ev in enumerate(r.get("evidence", []), 1):
            if ev.get("source") not in EVIDENCE_SOURCES:
                problems.append(f"{rid} evidence {i}: unknown source {ev.get('source')!r}")
            k, fld, obs, chk = check_evidence(ev, f)
            exp = ev.get("quote") if ev.get("source") in ("PUBCHEM_DESCRIPTION", "PAPER") \
                else ev.get("value")
            rows.append({"review_id": rid, "evidence_no": i, "source": ev.get("source"),
                         "key": k, "field": fld,
                         "expected": exp if isinstance(exp, str) or exp is None
                         else json.dumps(exp),
                         "observed": obs, "check": chk})
        if not rows:
            problems.append(f"{rid}: no evidence")
        evidence += rows
        reviews.append({
            "review_id": rid, "compound_key": ckey, "compound_name": name,
            "issue": r.get("issue"), "conclusion": r.get("conclusion"),
            "decision": r.get("decision"), "analysis_cid": acid,
            "explanation": r.get("explanation"), "reviewer": r.get("reviewer"),
            "reviewed_on": str(r.get("reviewed_on", "")) or None, "n_evidence": len(rows),
            "n_verified": sum(x["check"] == "verified" for x in rows),
            "n_failed": sum(x["check"] in ("mismatch", "invalid") for x in rows)})
    return pd.DataFrame(reviews), pd.DataFrame(evidence), problems


def _analysis(f: Facts, cid: int | None) -> dict:
    p = f.props.get(cid, {}) if cid is not None else {}
    return {"analysis_cid": cid, "analysis_title": p.get("Title"),
            "analysis_formula": p.get("MolecularFormula"),
            "analysis_inchikey": p.get("InChIKey"), "analysis_smiles": p.get("SMILES")}


def classify(r, f: Facts) -> dict:
    """Automatic rules 2-7 for one compound_identifiers row."""
    if r.match_status != "unique" or pd.isna(r.pubchem_cid):
        return {"structure_status": "no_structure",
                "basis": f"rule: PubChem name match {r.match_status}"}
    cid = int(r.pubchem_cid)
    el = elements(r.molecular_formula)
    if "C" not in el:
        return {"structure_status": "excluded_inorganic", "basis": "rule: no carbon"}
    metals = sorted((el & METALS) - ALKALI)
    if metals:
        return {"structure_status": "excluded_metal",
                "basis": f"rule: contains {', '.join(metals)}"}
    if pd.notna(r.covalent_unit_count) and int(r.covalent_unit_count) == 1:
        return {"structure_status": "single_component", "basis": "rule: one covalent unit",
                **_analysis(f, cid)}
    if not f.fetched:
        return {"structure_status": "needs_review",
                "basis": "rule: salt / mixture; parent compounds not fetched "
                         "(run `longevity-lab fetch-structures`)"}
    par = f.parent.get(cid)
    pp = f.props.get(par, {}) if par is not None else {}
    if par is not None and pp.get("CovalentUnitCount") == 1 and "C" in elements(
            pp.get("MolecularFormula")) and not (elements(pp.get("MolecularFormula"))
                                                 & METALS):
        return {"structure_status": "salt_parent", "basis": f"rule: PubChem parent CID {par}",
                **_analysis(f, par)}
    return {"structure_status": "needs_review",
            "basis": "rule: several covalent units and no single organic PubChem parent"
            + (f" (components {f.components.get(cid)})" if cid in f.components else "")}


def _chembl_check(ana_key, chembl_key, has_link: bool, record_key=None) -> str:
    if not has_link:
        return "no_chembl"
    if not isinstance(ana_key, str):
        return "not_applicable"
    if not isinstance(chembl_key, str):
        return "no_chembl_structure"
    if ana_key == chembl_key:
        return "same"
    if chembl_key == record_key:  # ChEMBL holds the same salt record; we use its parent
        return "same_record"
    return "same_connectivity" if ana_key[:14] == chembl_key[:14] else "differs"


NAME_CHECKS = {
    "title_matches": "PubChem title = DrugAge name",
    "confirms": "PubChem name lookup of the DrugAge name returns the CID used",
    "same_skeleton": "name lookup returns another record of the same skeleton (InChIKey first "
                     "block equal: only stereo / charge / isotope annotation differs)",
    "points_elsewhere": "PubChem name lookup returns other CID(s) with a different skeleton",
    "name_not_found": "PubChem does not know the DrugAge name",
    "from_name_lookup": "CID itself came from the name lookup (no independent check)",
    "not_fetched": "name lookup not fetched (run `longevity-lab fetch-structures`)",
    "not_applicable": "no PubChem record",
}


def names_to_check(ci: pd.DataFrame) -> list[str]:
    """DrugAge names whose PubChem record title differs (the 'synonym' matches)."""
    m = (ci["match_status"] == "unique") & ~ci["title_matches"].fillna(True).astype(bool)
    return sorted(ci.loc[m, "query_name"].dropna().unique())


def _name_check(r, f: Facts, used: set[int], keys: set[str]) -> tuple[str, str | None]:
    if r.match_status != "unique" or pd.isna(r.pubchem_cid):
        return "not_applicable", None
    tm = getattr(r, "title_matches", pd.NA)
    if pd.notna(tm) and bool(tm):
        return "title_matches", None
    if r.id_source == "name_lookup":
        return "from_name_lookup", None
    if r.query_name not in f.names:
        return "not_fetched", None
    got = f.names[r.query_name]
    txt = json.dumps(got)
    if not got:
        return "name_not_found", txt
    if used & set(got):
        return "confirms", txt
    blocks = {k[:14] for k in keys if isinstance(k, str)}
    other = {(f.props.get(c) or {}).get("InChIKey") for c in got}
    if blocks & {k[:14] for k in other if isinstance(k, str)}:
        return "same_skeleton", txt
    return "points_elsewhere", txt


def compound_structures(ci: pd.DataFrame, compound_chembl: pd.DataFrame,
                        chembl_molecules: pd.DataFrame, f: Facts,
                        reviews: pd.DataFrame) -> pd.DataFrame:
    mol_key = (chembl_molecules.drop_duplicates("molecule_chembl_id")
               .set_index("molecule_chembl_id")["inchikey"].to_dict())
    link = compound_chembl.drop_duplicates("compound_key").set_index("compound_key")
    rv = reviews.set_index("compound_key") if not reviews.empty else pd.DataFrame()
    rows = []
    for r in ci.itertuples():
        out = {"compound_key": r.compound_key, "compound_name": r.query_name,
               "record_cid": r.pubchem_cid, "id_source": r.id_source,
               "record_title": r.pubchem_title, "record_formula": r.molecular_formula,
               "covalent_unit_count": r.covalent_unit_count}
        auto = classify(r, f)
        if r.compound_key in rv.index:
            v = rv.loc[r.compound_key]
            out.update(review_id=v["review_id"], reviewer=v["reviewer"],
                       note=f"automatic: {auto['structure_status']} ({auto['basis']})")
            if v["decision"] == "use_cid" and pd.notna(v["analysis_cid"]):
                out.update(structure_status="reviewed", basis=f"review {v['review_id']}",
                           **_analysis(f, int(v["analysis_cid"])))
            else:
                out.update(structure_status="excluded_by_review",
                           basis=f"review {v['review_id']}")
        else:
            out.update(auto)
        if r.compound_key in link.index:
            mid = link.loc[r.compound_key, "parent_chembl_id"]
            mid = mid if isinstance(mid, str) and mid in mol_key else \
                link.loc[r.compound_key, "molecule_chembl_id"]
            out["molecule_chembl_id"] = mid
            out["chembl_inchikey"] = mol_key.get(mid)
        out["chembl_check"] = _chembl_check(out.get("analysis_inchikey"),
                                            out.get("chembl_inchikey"),
                                            r.compound_key in link.index, r.inchikey)
        used = {int(c) for c in (r.pubchem_cid, auto.get("analysis_cid")) if pd.notna(c)}
        keys = {r.inchikey, out.get("analysis_inchikey")}
        out["name_check"], out["name_lookup_cids"] = _name_check(r, f, used, keys)
        rows.append(out)
    return pd.DataFrame(rows)


@dataclass
class Structures:
    tables: dict[str, pd.DataFrame]
    results: list[CheckResult] = field(default_factory=list)
    snapshots: list[dict[str, Any]] = field(default_factory=list)


def evaluate(ci: pd.DataFrame, compound_chembl: pd.DataFrame, chembl_molecules: pd.DataFrame,
             struct: dict[str, Any] | None, doc: dict | None,
             chembl_raw: dict[str, dict] | None = None,
             papers: dict[str, str] | None = None) -> Structures:
    f = facts_from(ci, chembl_molecules, struct)
    for k, v in (chembl_raw or {}).items():
        f.chembl[k] = {**f.chembl.get(k, {}), **v}
    f.papers = papers
    reviews, ev, problems = evaluate_reviews(doc or {}, ci, f)
    reviews, ev = conform("structure_reviews", reviews), conform("structure_review_evidence", ev)
    cs = conform("compound_structures",
                 compound_structures(ci, compound_chembl, chembl_molecules, f, reviews))
    res = [CheckResult("structures.review_schema", "error", not problems,
                       f"{len(reviews)} structure reviews: structure and references OK"
                       if not problems else f"{len(problems)} problem(s) in {REVIEW_FILE}: "
                       + "; ".join(problems[:10]), len(problems))]
    bad = ev[ev["check"].isin(["mismatch", "invalid"])]
    unchecked = ev[ev["check"] == "not_fetched"]
    res.append(CheckResult(
        "structures.evidence", "error", bad.empty,
        f"{int((ev['check'] == 'verified').sum())} review facts match the saved PubChem / "
        f"ChEMBL / DrugAge records" + (f"; {len(unchecked)} not checkable (run "
                                        "`longevity-lab fetch-structures`)" if len(unchecked)
                                        else "")
        if bad.empty else f"{len(bad)} review fact(s) do NOT match the saved records: "
        + "; ".join(f"{r.review_id} #{r.evidence_no} {r.source} {r.key} {r.field}: expected "
                    f"{r.expected!r}, saved {r.observed!r}" for r in bad.head(5).itertuples()),
        len(bad)))
    counts = cs["structure_status"].value_counts()
    n_use = int(cs["structure_status"].isin(USABLE).sum())
    res.append(CheckResult(
        "structures.summary", "info", True,
        f"{len(cs)} compounds: {n_use} have an analysis structure ("
        + ", ".join(f"{k} {int(counts.get(k, 0))}" for k in STATUSES) + ")"))
    nc = cs["name_check"].value_counts()
    res.append(CheckResult(
        "structures.name_check", "info", True,
        "DrugAge name vs the PubChem record used: "
        + ", ".join(f"{k} {int(nc.get(k, 0))}" for k in NAME_CHECKS)))
    todo = cs[(cs["structure_status"] == "needs_review")
              | (cs["chembl_check"].isin(["differs"])
                 | cs["name_check"].isin(["points_elsewhere", "from_name_lookup"]))
              & cs["review_id"].isna() & cs["structure_status"].isin(USABLE)]
    res.append(CheckResult(
        "structures.review_queue", "warning", todo.empty,
        "every salt / mixture, PubChem-ChEMBL structure difference and DrugAge name that "
        "PubChem maps elsewhere is resolved"
        if todo.empty else f"{len(todo)} compound(s) need a structure review: "
        + ", ".join(todo["compound_name"].head(15)), len(todo)))
    return Structures({"compound_structures": cs, "structure_reviews": reviews,
                       "structure_review_evidence": ev}, res)


def load(ann_tables: dict[str, pd.DataFrame], ann_snapshots: list[dict],
         path: Path | None = None) -> Structures:
    """Uses the annotation tables of this build and the pubchem_structure snapshot derived from
    the same PubChem snapshot."""
    from longevity_lab.annotations import _pick  # snapshot selection by provenance chain

    ci = ann_tables["compound_identifiers"]
    if ci.empty:
        return Structures({t: conform(t, None) for t in SCHEMAS}, [])
    pc_id = next((s["snapshot_id"] for s in ann_snapshots if s["source"] == "pubchem"), None)
    res: list[CheckResult] = []
    snaps = []
    d = _pick(pubchem_structure.SOURCE, "pubchem", pc_id, res) if pc_id else None
    struct = None
    if d is not None:
        struct = pubchem_structure.parse(d)
        snaps.append({"source": pubchem_structure.SOURCE, "snapshot_id": d.name,
                      "manifest_json": json.dumps(read_manifest(d), ensure_ascii=False)})
    else:
        res.append(CheckResult("structures.parents", "info", True,
                               "PubChem parent compounds not fetched (run `longevity-lab "
                               "fetch-structures`); salts are left as needs_review"))
    path = path or config.project_root() / REVIEW_FILE
    doc = None
    if path.is_file():
        raw = path.read_bytes()
        doc = tomllib.loads(raw.decode("utf-8"))
        sha = hashlib.sha256(raw).hexdigest()
        snaps.append({"source": "curation_structures", "snapshot_id": sha[:12],
                      "manifest_json": json.dumps({"path": str(REVIEW_FILE), "sha256": sha})})
    ch_id = next((s["snapshot_id"] for s in ann_snapshots if s["source"] == "chembl"), None)
    chembl_raw = chembl_raw_molecules(config.raw_dir("chembl") / ch_id) if ch_id else None
    from longevity_lab.provenance import list_snapshots

    pmc_snaps = list_snapshots(config.raw_dir(pmc.SOURCE))
    papers = pmc.load_texts(pmc_snaps[-1]) if pmc_snaps else None
    out = evaluate(ci, ann_tables["compound_chembl"], ann_tables["chembl_molecules"], struct,
                   doc, chembl_raw, papers)
    out.results = res + out.results
    out.snapshots = snaps
    return out
