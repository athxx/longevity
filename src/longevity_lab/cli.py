"""Command line interface: ``uv run longevity-lab <command>``."""

from __future__ import annotations

import argparse
import json
import sys

from longevity_lab import config
from longevity_lab.build import ValidationFailed, build
from longevity_lab.clean import load_raw_csv
from longevity_lab.provenance import list_snapshots, read_manifest, resolve_snapshot
from longevity_lab.sources import drugage, pubmed
from longevity_lab.validate import format_report, validate_raw


def cmd_fetch_drugage(args) -> int:
    snap = drugage.fetch(config.raw_dir(drugage.SOURCE))
    m = read_manifest(snap)
    print(f"Saved snapshot {snap}")
    print(f"  bundled release : {m['bundled_release']}")
    print(f"  site announces  : {m['site_announced_release']}")
    return 0


def cmd_fetch_pubmed(args) -> int:
    snap_dir = resolve_snapshot(config.raw_dir(drugage.SOURCE), args.snapshot)
    pmids = load_raw_csv(snap_dir / drugage.CSV_NAME)["pubmed_id"].tolist()
    out = pubmed.fetch(pmids, config.raw_dir(pubmed.SOURCE))
    print(f"Saved PubMed metadata snapshot {out} ({read_manifest(out)['requested_pmids']} IDs)")
    return 0


def cmd_validate(args) -> int:
    snap_dir = resolve_snapshot(config.raw_dir(drugage.SOURCE), args.snapshot)
    results = validate_raw(load_raw_csv(snap_dir / drugage.CSV_NAME), read_manifest(snap_dir),
                           snap_dir)
    print(f"Snapshot {snap_dir.name}")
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
    for source in (drugage.SOURCE, pubmed.SOURCE):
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
        ("validate", cmd_validate, "validate a raw DrugAge snapshot"),
        ("build", cmd_build, "validate, clean and build the DuckDB database"),
    ]:
        sp = sub.add_parser(name, help=help_)
        sp.add_argument("--snapshot", help="DrugAge snapshot id (default: latest)")
        sp.set_defaults(func=func)
        if name == "build":
            sp.add_argument("--force", action="store_true", help="build despite errors")
    st = sub.add_parser("status", help="show snapshots and database state")
    st.add_argument("-v", "--verbose", action="store_true")
    st.set_defaults(func=cmd_status)
    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
