"""Command line interface: ``uv run longevity-lab <command>``."""

from __future__ import annotations

import argparse
import json
import sys

import pandas as pd

from longevity_lab import config, reproduce
from longevity_lab.build import ValidationFailed, build
from longevity_lab.clean import clean_drugage
from longevity_lab.provenance import list_snapshots, read_manifest, resolve_snapshot
from longevity_lab.sources import (
    alliance,
    chembl,
    drugage,
    hagr,
    itp,
    pmc,
    pubchem,
    pubchem_descriptors,
    pubchem_structure,
    pubmed,
    reactome,
)
from longevity_lab.validate import format_report, validate_raw


def cmd_fetch_drugage(args) -> int:
    snap = drugage.fetch(config.raw_dir(drugage.SOURCE))
    m = read_manifest(snap)
    jf = m.get("json_feed", {})
    print(f"Saved snapshot {snap}")
    print(f"  CSV bundle      : {m['bundled_release']}")
    print(f"  site announces  : {m['site_announced_release']}")
    print(f"  JSON feed       : {jf.get('n_rows')} rows" + (f" ERROR {jf['error']}"
                                                            if jf.get("error") else ""))
    return 0


def cmd_fetch_pubmed(args) -> int:
    snap_dir = resolve_snapshot(config.raw_dir(drugage.SOURCE), args.snapshot)
    pmids = drugage.load_raw(snap_dir)[0]["pubmed_id"].tolist()
    out = pubmed.fetch(pmids, config.raw_dir(pubmed.SOURCE))
    print(f"Saved PubMed metadata snapshot {out} ({read_manifest(out)['requested_pmids']} IDs)")
    return 0


def _latest(source: str, snapshot: str | None = None):
    return resolve_snapshot(config.raw_dir(source), snapshot)


def cmd_fetch_pubchem(args) -> int:
    snap_dir = _latest(drugage.SOURCE, args.snapshot)
    clean = clean_drugage(drugage.load_raw(snap_dir)[0], snap_dir.name)
    g = clean.groupby("compound_key")
    comps = [(k, name, None if pd.isna(cid) else int(cid)) for k, name, cid in zip(
        g.size().index, g["compound_name"].first(), g["drugage_pubchem_cid"].first(),
        strict=True)]
    out = pubchem.fetch(comps, config.raw_dir(pubchem.SOURCE), {"drugage": snap_dir.name})
    m = read_manifest(out)
    print(f"Saved PubChem snapshot {out}: {m['n_names']} name lookups, "
          f"{m['n_drugage_cids']} DrugAge CIDs, {m['n_cids']} CIDs, "
          f"{m['n_failed_requests']} failed requests")
    return 0


def cmd_fetch_chembl(args) -> int:
    pc_dir = _latest(pubchem.SOURCE, args.snapshot)
    ci = pubchem.parse(pc_dir)
    comps = [(r.compound_key, r.query_name, r.inchikey if isinstance(r.inchikey, str) else None)
             for r in ci.itertuples()]
    out = chembl.fetch(comps, config.raw_dir(chembl.SOURCE), {"pubchem": pc_dir.name})
    m = read_manifest(out)
    print(f"Saved ChEMBL snapshot {out}: {m['counts']}")
    return 0


def cmd_fetch_reactome(args) -> int:
    ch_dir = _latest(chembl.SOURCE, args.snapshot)
    accs = chembl.parse(ch_dir)["target_components"]["accession"].dropna().unique().tolist()
    out = reactome.fetch(accs, config.raw_dir(reactome.SOURCE), {"chembl": ch_dir.name})
    m = read_manifest(out)
    print(f"Saved Reactome snapshot {out}: {m['n_accessions']} proteins, "
          f"{m['n_failed_requests']} failed requests")
    return 0


def cmd_fetch_itp(args) -> int:
    out = itp.fetch(config.raw_dir(itp.SOURCE))
    m = read_manifest(out)
    print(f"Saved ITP snapshot {out}: {len(m['lifespan_files'])} lifespan files")
    for s in m["skipped_files"]:
        print(f"  skipped {s['name']}: {s['reason']}")
    return 0


def cmd_fetch_alliance(args) -> int:
    out = alliance.fetch(config.raw_dir(alliance.SOURCE))
    h = read_manifest(out)["file_header"]
    print(f"Saved Alliance orthology snapshot {out}: version "
          f"{h.get('Alliance Database Version')}, generated {h.get('Date file generated (UTC)')}, "
          f"filter {h.get('Orthology Filter')}")
    return 0


def cmd_fetch_hagr(args) -> int:
    out = hagr.fetch(config.raw_dir(hagr.SOURCE))
    m = read_manifest(out)
    print(f"Saved HAGR snapshot {out}")
    for k, d in m["datasets"].items():
        r = d["release"]
        print(f"  {k:14s} {r.get('database')} Build {r.get('build')} ({r.get('release_date')})"
              f"  {d['member']}")
    return 0


def cmd_fetch_pmc(args) -> int:
    from longevity_lab import curation, structures

    pmcids, pmids = curation.sources_to_fetch()
    papers = structures.sources_to_fetch()["papers"]
    pmcids = sorted(set(pmcids) | {p for p in papers if p.startswith("PMC")})
    pmids = sorted(set(pmids) | {int(p[4:]) for p in papers if p.startswith("PMID")})
    out = pmc.fetch(pmcids, config.raw_dir(pmc.SOURCE), abstract_pmids=pmids)
    m = read_manifest(out)
    print(f"Saved PMC snapshot {out}: {len(m['articles'])} full texts, "
          f"{len(m['abstracts'])} PubMed abstracts")
    for u in m["unavailable"]:
        print(f"  no full text for {u['pmcid']}: {u['reason']}")
    return 0


def cmd_fetch_structures(args) -> int:
    """PubChem parents / components of every multi-component record, InChIKey lookups for
    ChEMBL structures that differ from PubChem's, and what curation/structure_review.toml
    cites."""
    from longevity_lab import annotations, structures

    snap_dir = _latest(drugage.SOURCE, args.snapshot)
    clean = clean_drugage(drugage.load_raw(snap_dir)[0], snap_dir.name)
    ann = annotations.load(snap_dir.name, clean)
    ci = ann.tables["compound_identifiers"]
    if ci.empty:
        print("No PubChem snapshot (run fetch-pubchem first).", file=sys.stderr)
        return 1
    pc_id = next(s["snapshot_id"] for s in ann.snapshots if s["source"] == pubchem.SOURCE)
    multi = ci.loc[ci["multi_component"].fillna(False).astype(bool), "pubchem_cid"]
    cc = ann.tables["compound_chembl"]
    mols = ann.tables["chembl_molecules"].drop_duplicates("molecule_chembl_id")
    keys = mols[mols["molecule_chembl_id"].isin(
        cc.loc[cc["pubchem_structure_mismatch"].fillna(False).astype(bool),
               "molecule_chembl_id"])]["inchikey"].dropna()
    need = structures.sources_to_fetch()
    out = pubchem_structure.fetch(
        multi.dropna().astype(int).tolist(), config.raw_dir(pubchem_structure.SOURCE),
        {pubchem.SOURCE: pc_id}, extra_cids=need["cids"],
        names=sorted(set(need["names"]) | set(structures.names_to_check(ci))),
        inchikeys=sorted(set(keys) | set(need["inchikeys"])),
        descriptions=need["descriptions"])
    m = read_manifest(out)
    print(f"Saved {out}: {m['n_queried_cids']} multi-component CIDs, {m['n_names']} names, "
          f"{m['n_inchikeys']} InChIKeys, {m['n_descriptions']} descriptions, "
          f"{m['n_failed_requests']} failed requests")
    return 0


def cmd_structures(args) -> int:
    from longevity_lab import queries

    con = queries.connect()
    cs = con.execute("SELECT * FROM compound_structures").df()
    if cs.empty:
        print("No structure table (run fetch-pubchem, fetch-structures, build).",
              file=sys.stderr)
        return 1
    print(cs["structure_status"].value_counts().to_string())
    print("\nChEMBL check:\n" + cs["chembl_check"].value_counts().to_string())
    rv = con.execute("SELECT * FROM structure_reviews ORDER BY review_id").df()
    with pd.option_context("display.width", 200, "display.max_colwidth", 60):
        print("\nReviews:\n" + rv[["review_id", "compound_name", "conclusion", "decision",
                                    "analysis_cid", "n_verified", "n_failed", "reviewer"]]
              .to_string(index=False))
    return 0


def cmd_genes(args) -> int:
    from longevity_lab import queries

    con = queries.connect()
    if not queries.hagr_available(con):
        print("No GenAge / CellAge data (run fetch-hagr, build).", file=sys.stderr)
        return 1
    with pd.option_context("display.width", 200, "display.max_colwidth", 70):
        print("Human target genes of DrugAge compounds (curated ChEMBL mechanisms) that are "
              "listed in GenAge human / CellAge\n(association only - see ageing_genes.py):\n")
        print(queries.ageing_gene_summary(con).drop(columns="compounds").to_string(index=False))
        mo = queries.compound_model_ageing_genes(con, tested_only=True)
        print("\nCompound tested in a model organism whose human target has a predicted ortholog "
              "that is a GenAge gene there\n(prediction + association, not evidence of "
              "mechanism):\n")
        print(mo[["pubchem_title", "human_gene", "ortholog_species", "ortholog_symbol",
                  "longevity_influence", "algorithms_match", "out_of_algorithms",
                  "n_drugage_records_in_species"]].drop_duplicates().to_string(index=False))
        print("\nDrugAge species -> AnAge maximum longevity:\n")
        print(queries.drugage_species_longevity(con)[
            ["species_spellings", "n_records", "common_name", "max_longevity_yrs",
             "data_quality"]].to_string(index=False))
    return 0


def cmd_fetch_descriptors(args) -> int:
    """PubChem computed descriptors for every usable analysis structure (RDKit cross-check)."""
    from longevity_lab import annotations, structures

    snap_dir = _latest(drugage.SOURCE, args.snapshot)
    clean = clean_drugage(drugage.load_raw(snap_dir)[0], snap_dir.name)
    ann = annotations.load(snap_dir.name, clean)
    st = structures.load(ann.tables, ann.snapshots)
    ps_id = next((s["snapshot_id"] for s in st.snapshots
                  if s["source"] == pubchem_structure.SOURCE), None)
    if ps_id is None:
        print("No pubchem_structure snapshot (run fetch-structures first).", file=sys.stderr)
        return 1
    cs = st.tables["compound_structures"]
    cids = cs.loc[cs["structure_status"].isin(structures.USABLE), "analysis_cid"].dropna()
    out = pubchem_descriptors.fetch(cids.astype(int).tolist(),
                                    config.raw_dir(pubchem_descriptors.SOURCE),
                                    {pubchem_structure.SOURCE: ps_id})
    m = read_manifest(out)
    print(f"Saved {out}: {m['n_cids']} CIDs, {m['n_failed_requests']} failed requests")
    return 0


def _structure_tables(args):
    from longevity_lab import annotations, structures

    snap_dir = _latest(drugage.SOURCE, args.snapshot)
    clean = clean_drugage(drugage.load_raw(snap_dir)[0], snap_dir.name)
    ann = annotations.load(snap_dir.name, clean)
    return clean, ann, structures.load(ann.tables, ann.snapshots)


def cmd_fetch_bioactivity(args) -> int:
    """ChEMBL pChEMBL activities for every usable analysis structure (phase 6)."""
    from longevity_lab import bioactivity
    from longevity_lab.sources import chembl_activity

    _, _, st = _structure_tables(args)
    ps_id = next((s["snapshot_id"] for s in st.snapshots
                  if s["source"] == pubchem_structure.SOURCE), None)
    if ps_id is None:
        print("No pubchem_structure snapshot (run fetch-structures first).", file=sys.stderr)
        return 1
    keys, extra = bioactivity.fetch_inputs(st.tables)
    print(f"Querying ChEMBL for {len(keys)} InChIKeys + {len(extra)} review-accepted parents "
          "(this takes a while: ChEMBL is rate-limited politely)")
    out = chembl_activity.fetch(keys, extra, config.raw_dir(chembl_activity.SOURCE),
                                {pubchem_structure.SOURCE: ps_id})
    m = read_manifest(out)
    print(f"Saved {out}: {m['counts']}, {m['n_failed_requests']} failed requests")
    return 0


def cmd_fetch_chembl_structures(args) -> int:
    from longevity_lab.sources import chembl_bulk

    out = chembl_bulk.fetch(config.raw_dir(chembl_bulk.SOURCE))
    m = read_manifest(out)
    print(f"Saved {out}: {m['chemreps_file']} (SHA-256 verified against checksums.txt)")
    return 0


def cmd_analogues(args) -> int:
    """--run: search the ChEMBL release file for analogues (minutes); else show results."""
    from longevity_lab import analogues, queries
    from longevity_lab.sources import chembl_bulk

    if args.run:
        clean, _, st = _structure_tables(args)
        try:
            bulk = _latest(chembl_bulk.SOURCE)
        except FileNotFoundError:
            print("No ChEMBL structure file (run fetch-chembl-structures).", file=sys.stderr)
            return 1
        ps_id = next((s["snapshot_id"] for s in st.snapshots
                      if s["source"] == pubchem_structure.SOURCE), None)
        out = analogues.run(clean, st.tables["compound_structures"], bulk,
                            {pubchem_structure.SOURCE: ps_id, drugage.SOURCE: clean[
                                "snapshot_id"].iloc[0]}, names=not args.no_names)
        m = read_manifest(out)
        print(f"Saved {out}: {m['counts']}; names: {m['names']}")
        return 0
    con = queries.connect()
    q = queries.analogue_queries(con)
    if q.empty:
        print("No analogue search in the database (run `analogues --run`, then build).",
              file=sys.stderr)
        return 1
    if args.compound:
        print(queries.compound_analogues(con, args.compound, args.min_tanimoto)
              .to_string(index=False))
    else:
        print(q.to_string(index=False))
        print("\nCandidates (not in DrugAge; computed similarity = hypothesis, not evidence):")
        print(queries.analogue_candidates(con, args.min_tanimoto).head(30)
              .drop(columns="canonical_smiles").to_string(index=False))
    return 0


def cmd_bioactivity(args) -> int:
    from longevity_lab import queries

    con = queries.connect()
    cov = queries.activity_coverage(con)
    if cov.empty:
        print("No bioactivity data (run fetch-bioactivity, build).", file=sys.stderr)
        return 1
    print(cov.to_string(index=False))
    for r in con.execute("""SELECT check_id, message FROM validation_results
                            WHERE check_id LIKE 'bioactivity.%'""").fetchall():
        print(f"\n{r[0]}: {r[1]}")
    if args.compound:
        print(f"\nMeasured potency of {args.compound} (pChEMBL >= {args.min_pchembl}; "
              "in-vitro measurements, not mechanisms):")
        print(queries.compound_activity(con, args.compound, args.min_pchembl)
              .drop(columns=["parent_chembl_id"]).head(40).to_string(index=False))
    return 0


def cmd_chemistry(args) -> int:
    from longevity_lab import queries

    con = queries.connect()
    d = con.execute("SELECT * FROM compound_descriptors").df()
    if d.empty:
        print("No descriptors (run fetch-structures, build).", file=sys.stderr)
        return 1
    print(f"{len(d)} compounds with RDKit descriptors ({d['rdkit_version'].iloc[0]})")
    print(d[["mol_wt", "clogp", "tpsa", "hbd", "hba", "rotatable_bonds"]].describe()
          .round(2).to_string())
    for r in con.execute("""SELECT check_id, message FROM validation_results
                            WHERE check_id LIKE 'chemistry.%'""").fetchall():
        print(f"\n{r[0]}: {r[1]}")
    if args.compound:
        print(f"\nNearest neighbours of {args.compound} (computed similarity, not activity):")
        print(queries.similar_compounds(con, args.compound).to_string(index=False))
    return 0


def cmd_review(args) -> int:
    from longevity_lab import queries

    con = queries.connect()
    rv = queries.curation_reviews(con)
    if rv.empty:
        print("No manual reviews in the database (run `build`).", file=sys.stderr)
        return 1
    ev = queries.curation_evidence(con)
    for r in rv.itertuples():
        to = f" -> {r.resolve_cohort}:{r.resolve_group_code}" if pd.notna(r.resolve_cohort) \
            else ""
        print(f"{r.review_id} [{r.reviewer}] records {r.drugage_record_ids}: {r.conclusion}{to}")
        print(f"    {r.question}")
        for e in ev[ev["item_id"] == r.review_id].itertuples():
            text = e.quote if pd.notna(e.quote) else e.observed
            print(f"    - {e.source} ({e.quote_check}): {text}")
    bad = ev[ev["quote_check"] == "not_found"]
    print(f"\n{len(rv)} reviews; {int((ev['quote_check'] == 'verified').sum())}/{len(ev)} "
          f"evidence quotes verified verbatim; {len(bad)} not found")
    return 1 if len(bad) else 0


def cmd_reproduce(args) -> int:
    from longevity_lab import queries

    con = queries.connect()
    df = con.execute("SELECT * FROM itp_reproduction WHERE reference = ?",
                     [args.reference]).df()
    if df.empty:
        print("No reproduction results (run `fetch-itp` then `build`).", file=sys.stderr)
        return 1
    ref = reproduce.REFERENCES[args.reference]
    print(f"{ref.title}\nPMID {ref.pubmed_id}  {ref.source_url}\n")
    with pd.option_context("display.width", 140):
        print(df.drop(columns=["reference"]).round(2).to_string(index=False))
    print(f"\n{int(df['matches'].sum())}/{len(df)} published numbers reproduced within rounding")
    return 0


def cmd_crosscheck(args) -> int:
    from longevity_lab import crosscheck, queries

    df = queries.drugage_itp_crosscheck(queries.connect())
    if df.empty:
        print("No cross-check results (run `fetch-itp` then `build`).", file=sys.stderr)
        return 1
    for k, v in crosscheck.summary(df).items():
        print(f"{k:24s} {v}")
    cols = ["record_id", "compound_name", "gender", "cohort", "group_code", "drugage_avg_pct",
            "avg_best_value", "avg_best_definition", "avg_check", "match_status", "review_ids"]
    show = df[df["avg_check"].isin(["differs", "recorded_as_zero"])
              | ~df["match_status"].isin(crosscheck.MATCHED)
              | df["review_ids"].notna()]
    with pd.option_context("display.width", 200, "display.max_colwidth", 45):
        print("\nRecords needing attention:\n" + show[cols].round(1).to_string(index=False))
    return 0


def cmd_validate(args) -> int:
    snap_dir = resolve_snapshot(config.raw_dir(drugage.SOURCE), args.snapshot)
    raw, fmt = drugage.load_raw(snap_dir)
    doc = drugage.load_json_doc(snap_dir / drugage.JSON_NAME) if fmt == "json" else None
    results = validate_raw(raw, read_manifest(snap_dir), snap_dir, fmt=fmt, json_doc=doc)
    print(f"Snapshot {snap_dir.name} ({fmt})")
    print(format_report(results))
    return 1 if any(r.severity == "error" and not r.passed for r in results) else 0


def cmd_build(args) -> int:
    try:
        res = build(args.snapshot, force=args.force)
    except ValidationFailed as e:
        print(format_report(e.results))
        print(f"\n{e}", file=sys.stderr)
        return 1
    print(format_report(res.results))
    print(f"\nBuilt {res.db_path} with {res.n_records} DrugAge records "
          f"(drugage={res.drugage_snapshot}, pubmed={res.pubmed_snapshot})")
    return 0


def cmd_status(args) -> int:
    for source in (drugage.SOURCE, pubmed.SOURCE, pubchem.SOURCE, chembl.SOURCE,
                   reactome.SOURCE, itp.SOURCE, pmc.SOURCE, pubchem_structure.SOURCE,
                   hagr.SOURCE, alliance.SOURCE, pubchem_descriptors.SOURCE,
                   "chembl_activity", "chembl_bulk"):
        snaps = list_snapshots(config.raw_dir(source))
        latest = f", latest {snaps[-1].name}" if snaps else ""
        print(f"{source}: {len(snaps)} snapshot(s){latest}")
        if snaps and args.verbose:
            print(json.dumps(read_manifest(snaps[-1]), indent=2, ensure_ascii=False))
    db = config.db_path()
    print(f"database: {db} ({'present' if db.is_file() else 'missing'})")
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="longevity-lab")
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("fetch-drugage", help="download a new DrugAge snapshot").set_defaults(
        func=cmd_fetch_drugage)
    for name, func, help_ in [
        ("fetch-pubmed", cmd_fetch_pubmed, "fetch PubMed metadata for cited papers"),
        ("fetch-pubchem", cmd_fetch_pubchem, "map DrugAge compound names to PubChem"),
        ("fetch-chembl", cmd_fetch_chembl, "ChEMBL molecules/mechanisms/targets "
                                          "(--snapshot = PubChem snapshot)"),
        ("fetch-reactome", cmd_fetch_reactome, "Reactome pathways for ChEMBL targets "
                                              "(--snapshot = ChEMBL snapshot)"),
        ("validate", cmd_validate, "validate a raw DrugAge snapshot"),
        ("build", cmd_build, "validate, clean and build the DuckDB database"),
    ]:
        sp = sub.add_parser(name, help=help_)
        sp.add_argument("--snapshot", help="input snapshot id (default: latest)")
        sp.set_defaults(func=func)
        if name == "build":
            sp.add_argument("--force", action="store_true", help="build despite errors")
    sub.add_parser("fetch-itp", help="download ITP individual-mouse lifespan files (MPD)"
                   ).set_defaults(func=cmd_fetch_itp)
    sub.add_parser("fetch-hagr", help="GenAge, CellAge, AnAge (official HAGR dataset files)"
                   ).set_defaults(func=cmd_fetch_hagr)
    sub.add_parser("fetch-alliance", help="Alliance of Genome Resources orthology (human <-> "
                   "model organisms)").set_defaults(func=cmd_fetch_alliance)
    sub.add_parser("fetch-pmc", help="full texts / abstracts cited as evidence in curation/"
                   ).set_defaults(func=cmd_fetch_pmc)
    sub.add_parser("review", help="manual review entries and their quote checks"
                   ).set_defaults(func=cmd_review)
    fs = sub.add_parser("fetch-structures", help="PubChem parent compounds / components and "
                        "the records cited in curation/structure_review.toml")
    fs.add_argument("--snapshot", help="DrugAge snapshot id (default: latest)")
    fs.set_defaults(func=cmd_fetch_structures)
    sub.add_parser("structures", help="analysis structure per compound and structure reviews"
                   ).set_defaults(func=cmd_structures)
    fd = sub.add_parser("fetch-descriptors", help="PubChem computed descriptors for the "
                        "analysis structures (RDKit cross-check)")
    fd.add_argument("--snapshot", help="DrugAge snapshot id (default: latest)")
    fd.set_defaults(func=cmd_fetch_descriptors)
    fb = sub.add_parser("fetch-bioactivity", help="ChEMBL pChEMBL activities for the analysis "
                        "structures (phase 6)")
    fb.add_argument("--snapshot", help="DrugAge snapshot id (default: latest)")
    fb.set_defaults(func=cmd_fetch_bioactivity)
    sub.add_parser("fetch-chembl-structures", help="ChEMBL release structure file (chemreps) "
                   "for the analogue search").set_defaults(func=cmd_fetch_chembl_structures)
    an = sub.add_parser("analogues", help="ChEMBL structural analogues of compounds with "
                        "replicated lifespan extension")
    an.add_argument("compound", nargs="?")
    an.add_argument("--run", action="store_true", help="run the search (several minutes)")
    an.add_argument("--no-names", action="store_true", help="skip ChEMBL name lookup")
    an.add_argument("--min-tanimoto", type=float, default=0.7)
    an.add_argument("--snapshot", help="DrugAge snapshot id (default: latest)")
    an.set_defaults(func=cmd_analogues)
    ba = sub.add_parser("bioactivity", help="ChEMBL measured potency per compound and target")
    ba.add_argument("compound", nargs="?")
    ba.add_argument("--min-pchembl", type=float, default=0.0)
    ba.set_defaults(func=cmd_bioactivity)
    ch = sub.add_parser("chemistry", help="RDKit descriptors, PubChem agreement, neighbours")
    ch.add_argument("compound", nargs="?", help="DrugAge compound name: list nearest neighbours")
    ch.set_defaults(func=cmd_chemistry)
    sub.add_parser("genes", help="compound targets in GenAge / CellAge; species in AnAge"
                   ).set_defaults(func=cmd_genes)
    rp = sub.add_parser("reproduce", help="compare published numbers with recomputed ones")
    rp.add_argument("reference", nargs="?", default=reproduce.MILLER_2011.key,
                    choices=sorted(reproduce.REFERENCES))
    rp.set_defaults(func=cmd_reproduce)
    sub.add_parser("crosscheck", help="DrugAge ITP records vs raw ITP lifespan data"
                   ).set_defaults(func=cmd_crosscheck)
    st = sub.add_parser("status", help="show snapshots and database state")
    st.add_argument("-v", "--verbose", action="store_true")
    st.set_defaults(func=cmd_status)
    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
