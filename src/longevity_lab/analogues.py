"""Structural analogues in ChEMBL of compounds with replicated lifespan extension (phase 6b).

Query compounds: usable analysis structures with a **significant increase of average lifespan**
reported in DrugAge by at least ``MIN_PAPERS`` distinct publications (PubMed IDs), in any
species. This replication rule is our choice, not a DrugAge category.

Search (``longevity-lab analogues``, slow, run on demand): every structure in the ChEMBL release
file (``chembl_bulk`` snapshot) is fingerprinted with the same Morgan fingerprint as
``chemistry.py`` (radius 2, 2048 bits) and compared with every query (Tanimoto). Hits with
Tanimoto >= ``THRESHOLD`` are saved (top ``TOP_K`` per query) in a *derived* snapshot
``data/derived/analogues/<id>/`` whose manifest records the inputs (snapshot IDs + checksums),
parameters and RDKit version. Multi-component SMILES (salts / mixtures, containing '.') are
skipped: ChEMBL lists their parent compounds separately.

Build: each hit is classified against DrugAge (exact InChIKey of any DrugAge compound record or
analysis structure -> ``in_drugage``; same InChIKey first block, i.e. same skeleton but another
stereo / isotope form -> ``same_skeleton_as_drugage``; else ``not_in_drugage``).

Evidence level: the similarity is **computed**. "Not in DrugAge" only means DrugAge has no
lifespan record for that structure - not that nobody tested it. That a structural analogue
might also extend lifespan is a **hypothesis** (similar structures often, but by no means
always, have similar activity); nothing here is a recommendation to take any compound.
"""

from __future__ import annotations

import csv
import gzip
import heapq
import json
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab import __version__, config
from longevity_lab.chemistry import FP_BITS, FP_RADIUS
from longevity_lab.provenance import (
    SnapshotWriter,
    list_snapshots,
    read_manifest,
    sha256_file,
    verify_checksums,
)
from longevity_lab.structures import USABLE
from longevity_lab.validate import CheckResult

SOURCE = "analogues"
MIN_PAPERS, THRESHOLD, TOP_K, CHUNK = 2, 0.6, 100, 20000
HITS = "hits.csv.gz"
HIT_COLUMNS = ["query_key", "chembl_id", "tanimoto", "chemreps_line", "canonical_smiles",
               "standard_inchi_key"]
SCHEMAS: dict[str, dict[str, str]] = {
    "analogue_queries": {
        "compound_key": "string", "compound_name": "string", "analysis_cid": "Int64",
        "analysis_inchikey": "string", "n_papers_increase": "Int64",
        "n_papers_decrease": "Int64", "n_papers_total": "Int64", "species": "string",
        "search_smiles_source": "string", "n_hits": "Int64", "found_itself": "boolean"},
    "compound_analogues": {
        "query_key": "string", "query_name": "string", "rank": "Int64", "chembl_id": "string",
        "tanimoto": "Float64", "canonical_smiles": "string", "standard_inchi_key": "string",
        "drugage_status": "string", "drugage_match": "string", "chembl_pref_name": "string",
        "max_phase": "Float64", "chemreps_line": "Int64"},
}
VIEWS = {
    # one row per ChEMBL compound not in DrugAge: how many query compounds it resembles
    "analogue_candidates": """
        SELECT chembl_id, any_value(chembl_pref_name) AS chembl_pref_name,
               any_value(max_phase) AS max_phase, any_value(canonical_smiles) AS canonical_smiles,
               max(tanimoto) AS best_tanimoto, arg_max(query_name, tanimoto) AS most_similar_to,
               count(DISTINCT query_key) AS n_query_compounds,
               string_agg(DISTINCT query_name, '; ') AS similar_to
        FROM compound_analogues
        WHERE drugage_status = 'not_in_drugage'
        GROUP BY chembl_id""",
}


def derived_dir() -> Path:
    return config.data_dir() / "derived" / SOURCE


def conform(table: str, df: pd.DataFrame | None) -> pd.DataFrame:
    schema = SCHEMAS[table]
    out = (pd.DataFrame({c: pd.Series(dtype=t) for c, t in schema.items()})
           if df is None or df.empty else df.copy())
    for c, t in schema.items():
        if c not in out:
            out[c] = pd.Series(pd.NA, index=out.index, dtype=t)
        if t in ("Int64", "Float64"):
            out[c] = pd.to_numeric(out[c], errors="coerce")
        out[c] = out[c].astype(t)
    return out[list(schema)]


def query_compounds(clean: pd.DataFrame, cs: pd.DataFrame,
                    min_papers: int = MIN_PAPERS) -> pd.DataFrame:
    use = cs[cs["structure_status"].isin(USABLE) & cs["analysis_smiles"].notna()]
    d = clean[clean["compound_key"].isin(use["compound_key"]) & clean["pubmed_id"].notna()]
    sig = d["avg_lifespan_significance"] == "significant"
    pct = pd.to_numeric(d["avg_lifespan_change_pct"], errors="coerce")
    up = d[sig & (pct > 0)].groupby("compound_key")["pubmed_id"].nunique()
    down = d[sig & (pct < 0)].groupby("compound_key")["pubmed_id"].nunique()
    tot = d.groupby("compound_key")["pubmed_id"].nunique()
    species = d[sig & (pct > 0)].groupby("compound_key")["species"].agg(
        lambda s: "; ".join(sorted(set(s.dropna()))))
    q = use[use["compound_key"].isin(up[up >= min_papers].index)][
        ["compound_key", "compound_name", "analysis_cid", "analysis_inchikey", "analysis_smiles"]]
    q = q.assign(n_papers_increase=q["compound_key"].map(up),
                 n_papers_decrease=q["compound_key"].map(down).fillna(0).astype(int),
                 n_papers_total=q["compound_key"].map(tot),
                 species=q["compound_key"].map(species))
    return q.sort_values("compound_key").reset_index(drop=True)


# ---------------------------------------------------------------- search (multiprocessing)

_Q: list = []


def _init(query_smiles: list[str]) -> None:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=FP_RADIUS, fpSize=FP_BITS)
    _Q[:] = [gen, [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in query_smiles]]


def _search_chunk(args: tuple[list[tuple[int, list[str]]], float]) -> tuple[list, int, int]:
    from rdkit import Chem, DataStructs

    rows, threshold = args
    gen, qfps = _Q
    fps, meta, n_fail, n_multi = [], [], 0, 0
    for line, (cid, smi, _inchi, key) in rows:
        if "." in smi:
            n_multi += 1
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            n_fail += 1
            continue
        fps.append(gen.GetFingerprint(mol))
        meta.append((line, cid, smi, key))
    hits = []
    if fps:
        for qi, qfp in enumerate(qfps):
            for j, s in enumerate(DataStructs.BulkTanimotoSimilarity(qfp, fps)):
                if s >= threshold:
                    hits.append((qi, s, *meta[j]))
    return hits, n_fail, n_multi


def _chunks(path: Path, size: int):
    from longevity_lab.sources.chembl_bulk import iter_chemreps

    buf = []
    for item in iter_chemreps(path):
        buf.append(item)
        if len(buf) == size:
            yield buf
            buf = []
    if buf:
        yield buf


def search(queries: pd.DataFrame, chemreps: Path, threshold: float = THRESHOLD,
           top_k: int = TOP_K, workers: int | None = None) -> tuple[pd.DataFrame, dict]:
    """``queries`` needs ``search_smiles`` (see ``run``) - the representation fingerprinted."""
    smiles = queries["search_smiles"].tolist()
    qik = queries["analysis_inchikey"].tolist()
    best: list[list] = [[] for _ in smiles]  # min-heaps of (tanimoto, line, ...)
    stats = {"n_structures": 0, "n_parse_failed": 0, "n_multi_component_skipped": 0}
    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    jobs = ((c, threshold) for c in _chunks(chemreps, CHUNK))
    if workers == 1:  # in-process (tests, small inputs)
        _init(smiles)
        results, ex = map(_search_chunk, jobs), None
    else:
        ex = ProcessPoolExecutor(workers, initializer=_init, initargs=(smiles,))
        results = ex.map(_search_chunk, jobs, chunksize=1)
    try:
        for chunk_hits, n_fail, n_multi in results:
            stats["n_parse_failed"] += n_fail
            stats["n_multi_component_skipped"] += n_multi
            for qi, s, line, cid, smi, key in chunk_hits:
                item = (s, key == qik[qi], -line, cid, smi, key)  # own record wins ties
                h = best[qi]
                if len(h) < top_k:
                    heapq.heappush(h, item)
                elif item > h[0]:
                    heapq.heapreplace(h, item)
    finally:
        if ex is not None:
            ex.shutdown()
    rows = [{"query_key": queries["compound_key"].iat[qi], "chembl_id": cid,
             "tanimoto": round(s, 4), "chemreps_line": -neg, "canonical_smiles": smi,
             "standard_inchi_key": key}
            for qi, h in enumerate(best)
            for s, _own, neg, cid, smi, key in sorted(h, reverse=True)]
    return pd.DataFrame(rows, columns=HIT_COLUMNS), stats


def fetch_names(chembl_ids: list[str], client=None) -> tuple[dict[str, dict], list[dict]]:
    """pref_name / max_phase of hit compounds from the ChEMBL API (the chemreps file has no
    names). Skipped (empty) when the API is unavailable; the raw responses are returned."""
    from longevity_lab.sources import chembl
    from longevity_lab.sources.http import Client

    client = client or Client(delay=0.2, timeout=120, retries=1)
    if chembl.chembl_version(client) is None:
        return {}, []
    recs = []
    for i in range(0, len(chembl_ids), chembl.BATCH):
        recs += chembl._get_all(client, "molecule", {
            "molecule_chembl_id__in": ",".join(chembl_ids[i:i + chembl.BATCH]),
            "only": "molecule_chembl_id,pref_name,max_phase,molecule_type"})
    info = {m["molecule_chembl_id"]: {"pref_name": m.get("pref_name"),
                                      "max_phase": m.get("max_phase"),
                                      "molecule_type": m.get("molecule_type")}
            for m in chembl._items(recs, "molecules")}
    return info, recs


def run(clean: pd.DataFrame, cs: pd.DataFrame, bulk_dir: Path, derived_from: dict[str, str],
        dest_root: Path | None = None, workers: int | None = None,
        names: bool = True, client=None) -> Path:
    from longevity_lab.provenance import write_jsonl
    from longevity_lab.sources.chembl_bulk import iter_chemreps

    bm = read_manifest(bulk_dir)
    chemreps = bulk_dir / bm["chemreps_file"]
    q = query_compounds(clean, cs)
    # Morgan fingerprints depend on how a structure is drawn (tautomers: metformin as drawn by
    # PubChem vs ChEMBL has Tanimoto 0.36 with itself). When the query's InChIKey is in the
    # ChEMBL file, fingerprint ChEMBL's own drawing so both sides use one representation.
    qkeys = set(q["analysis_inchikey"].dropna())
    in_file: dict[str, list[str]] = {}
    n_structures = 0
    for _, (cid, smi, _inchi, key) in iter_chemreps(chemreps):
        n_structures += 1
        if key in qkeys and "." not in smi and key not in in_file:
            in_file[key] = [cid, smi]
    chembl_smi = q["analysis_inchikey"].map({k: v[1] for k, v in in_file.items()})
    q = q.assign(search_smiles=chembl_smi.fillna(q["analysis_smiles"]),
                 search_smiles_source=chembl_smi.notna().map({True: "chembl",
                                                              False: "pubchem_analysis"}))
    hits, stats = search(q, chemreps, workers=workers)
    stats["n_structures"] = n_structures
    info, recs = fetch_names(sorted(set(hits["chembl_id"])), client) if names else ({}, [])
    with SnapshotWriter(dest_root or derived_dir()) as snap:
        with gzip.open(snap.dir / HITS, "wt", newline="", encoding="utf-8") as fh:
            hits.to_csv(fh, index=False, quoting=csv.QUOTE_MINIMAL)
        (snap.dir / "queries.json").write_text(
            q.to_json(orient="records", force_ascii=False, indent=1), encoding="utf-8")
        if recs:
            write_jsonl(snap.dir / "molecule_names.jsonl", recs)
            (snap.dir / "molecules.json").write_text(json.dumps(info, ensure_ascii=False),
                                                    encoding="utf-8")
        import rdkit

        return snap.finish({
            "source": SOURCE, "kind": "derived (computed locally, not downloaded)",
            "derived_from": {**derived_from, "chembl_bulk": bulk_dir.name},
            "inputs": {"chemreps_file": bm["chemreps_file"],
                       "chemreps_sha256": sha256_file(chemreps),
                       "chembl_release": bm.get("release")},
            "parameters": {"fingerprint": f"Morgan radius {FP_RADIUS}, {FP_BITS} bits (RDKit)",
                           "similarity": "Tanimoto", "threshold": THRESHOLD, "top_k": TOP_K,
                           "query_rule": f"usable analysis structure with a significant "
                                         f"increase of average lifespan in >= {MIN_PAPERS} "
                                         "distinct PubMed IDs (DrugAge)",
                           "skipped": "multi-component SMILES (containing '.')",
                           "query_representation": "ChEMBL's SMILES for queries whose InChIKey "
                                                   "is in the file, else the analysis SMILES"},
            "queries_in_chemreps": {k: v[0] for k, v in in_file.items()},
            "names": {"fetched": bool(recs), "n_named": len(info),
                      "n_failed_requests": sum(r["status"] != 200 for r in recs)}
            if names else {"fetched": False, "reason": "disabled"},
            "counts": {"queries": len(q), "hits": len(hits), **stats},
            "rdkit_version": rdkit.__version__, "tool": f"longevity-lab {__version__}",
        })


# ---------------------------------------------------------------- build

@dataclass
class Analogues:
    tables: dict[str, pd.DataFrame]
    results: list[CheckResult] = field(default_factory=list)
    snapshots: list[dict[str, Any]] = field(default_factory=list)


def classify(hits: pd.DataFrame, drugage_keys: dict[str, str]) -> pd.DataFrame:
    """drugage_keys: InChIKey -> DrugAge compound name (every record and analysis structure)."""
    blocks = {k[:14]: n for k, n in drugage_keys.items()}
    full = hits["standard_inchi_key"].map(drugage_keys)
    skel = hits["standard_inchi_key"].str[:14].map(blocks)
    status = pd.Series("not_in_drugage", index=hits.index)
    status[skel.notna()] = "same_skeleton_as_drugage"
    status[full.notna()] = "in_drugage"
    return hits.assign(drugage_status=status, drugage_match=full.fillna(skel))


def load(clean: pd.DataFrame, struct_tables: dict[str, pd.DataFrame],
         ann_tables: dict[str, pd.DataFrame]) -> Analogues:
    empty = Analogues({t: conform(t, None) for t in SCHEMAS})
    cs = struct_tables.get("compound_structures")
    snaps = list_snapshots(derived_dir())
    if cs is None or cs.empty or not snaps:
        empty.results = [CheckResult("analogues.snapshot", "info", True,
                                     "analogue search not run (run `longevity-lab "
                                     "fetch-chembl-structures`, then `longevity-lab analogues`)")]
        return empty
    d = snaps[-1]
    m = read_manifest(d)
    res: list[CheckResult] = []
    problems = verify_checksums(d, m)
    res.append(CheckResult("analogues.checksums", "error", not problems,
                           "analogue search files match SHA-256" if not problems
                           else "; ".join(problems)))
    q_now = query_compounds(clean, cs)
    q_then = pd.read_json(d / "queries.json", orient="records", dtype={"compound_key": str})
    same_q = (set(q_now["compound_key"]) == set(q_then["compound_key"]) and
              dict(zip(q_now["compound_key"], q_now["analysis_smiles"], strict=True))
              == dict(zip(q_then["compound_key"], q_then["analysis_smiles"], strict=True)))
    res.append(CheckResult(
        "analogues.inputs", "warning", same_q,
        f"analogue search {d.name} used the current query compounds and structures"
        if same_q else f"query compounds / structures changed since analogue search {d.name} "
        "(re-run `longevity-lab analogues`); showing the saved results"))
    hits = pd.read_csv(d / HITS, dtype={"query_key": str, "chembl_id": str})
    keys: dict[str, str] = {}
    ci = ann_tables.get("compound_identifiers", pd.DataFrame())
    name = dict(zip(cs["compound_key"], cs["compound_name"], strict=True))
    for frame, col in ((ci, "inchikey"), (cs, "analysis_inchikey"), (cs, "chembl_inchikey")):
        if col in frame:
            for k, v in zip(frame["compound_key"], frame[col], strict=True):
                if isinstance(v, str):
                    keys.setdefault(v, name.get(k, k))
    hits = classify(hits, keys)
    hits["query_name"] = hits["query_key"].map(dict(zip(q_then["compound_key"],
                                                        q_then["compound_name"], strict=True)))
    hits["rank"] = hits.groupby("query_key").cumcount() + 1
    names = d / "molecules.json"
    if names.is_file():
        info = json.loads(names.read_text(encoding="utf-8"))
        hits["chembl_pref_name"] = hits["chembl_id"].map(
            {k: v.get("pref_name") for k, v in info.items()})
        hits["max_phase"] = hits["chembl_id"].map({k: v.get("max_phase") for k, v in info.items()})
    qk = dict(zip(q_then["compound_key"], q_then["analysis_inchikey"], strict=True))
    found = hits[hits["standard_inchi_key"] == hits["query_key"].map(qk)]["query_key"]
    q = q_then.assign(n_hits=q_then["compound_key"].map(hits["query_key"].value_counts())
                      .fillna(0).astype(int),
                      found_itself=q_then["compound_key"].isin(set(found)))
    tables = {"analogue_queries": conform("analogue_queries", q),
              "compound_analogues": conform("compound_analogues", hits)}
    st = hits["drugage_status"].value_counts().to_dict()
    new = hits[hits["drugage_status"] == "not_in_drugage"]
    res.append(CheckResult(
        "analogues.summary", "info", True,
        f"{len(q)} query compounds (significant average-lifespan increase in >= {MIN_PAPERS} "
        f"papers); {len(hits)} hits with Tanimoto >= {m['parameters']['threshold']} in ChEMBL "
        f"{(m['inputs'].get('chembl_release') or {}).get('chembl_db_version')}: "
        + ", ".join(f"{k} {v}" for k, v in sorted(st.items()))
        + f"; {new['chembl_id'].nunique()} distinct compounds not in DrugAge "
        f"({new.loc[new['tanimoto'] >= 0.7, 'chembl_id'].nunique()} with Tanimoto >= 0.7)"))
    expect = set(m.get("queries_in_chemreps", {}))
    miss = q[q["analysis_inchikey"].isin(expect) & ~q["found_itself"]]
    res.append(CheckResult(
        "analogues.self_match", "warning", miss.empty,
        f"every query compound present in the ChEMBL file ({len(expect)}/{len(q)}) found its "
        "own record at Tanimoto 1" if miss.empty else
        f"{len(miss)} query compounds present in the ChEMBL file did not find themselves: "
        + ", ".join(miss["compound_name"].head(10)), len(miss)))
    snap = {"source": SOURCE, "snapshot_id": d.name,
            "manifest_json": json.dumps(m, ensure_ascii=False)}
    return Analogues(tables, res, [snap])
