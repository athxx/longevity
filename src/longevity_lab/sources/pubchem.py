"""PubChem: map DrugAge compound names to PubChem compound records (CID, InChIKey, formula).

Evidence level: when the DrugAge JSON feed supplies a PubChem CID for a compound, that CID is used
(``id_source = 'drugage'``: assigned by the database maintainers). Otherwise **automatic name
matching** (PubChem synonym lookup, ``id_source = 'name_lookup'``) is used; it is NOT curated, so
each mapping carries flags that tell the user how much to trust it:

* ``match_status``  - unique / multiple / not_found / error
* ``title_matches`` - PubChem's preferred title equals the DrugAge name (ignoring case/punctuation)
* ``multi_component`` - CovalentUnitCount > 1: a salt, hydrate or mixture (e.g. "Vitamin E" ->
  vitamin E calcium succinate). Needs review; ChEMBL later resolves salts to their parent.

Multiple CIDs are never auto-resolved: ``pubchem_cid`` stays NULL and all candidates are listed.
Docs: https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest  (limit: <= 5 requests/second)
"""

from __future__ import annotations

import json
import re
import unicodedata
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pandas as pd

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter, read_jsonl, write_jsonl
from longevity_lab.sources.http import Client

SOURCE = "pubchem"
BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
DOCS_URL = "https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest"
POLICY_URL = "https://pubchem.ncbi.nlm.nih.gov/docs/programmatic-access"
LICENSE = ("NCBI policy: information created by or for the US government is public domain; "
           "some depositor-contributed PubChem data may carry its own terms")
LICENSE_URL = "https://www.ncbi.nlm.nih.gov/home/about/policies/"
PROPERTIES = "Title,InChIKey,MolecularFormula,MolecularWeight,SMILES,CovalentUnitCount"
PROPERTY_BATCH = 100
CITATION = ("Kim S, et al. PubChem 2025 update. Nucleic Acids Res. 2025;53(D1):D1516-D1525. "
            "PMID 39558165")

NAMES_FILE = "name_lookup.jsonl"
GIVEN_FILE = "drugage_cids.jsonl"  # input record: CIDs supplied by DrugAge (not a response)
PROPS_FILE = "properties.jsonl"


def fetch(compounds: Iterable[tuple], dest_root: Path, derived_from: dict[str, str],
          client: Client | None = None) -> Path:
    """``compounds`` = (compound_key, compound_name[, drugage_cid]) tuples.

    When DrugAge supplies a PubChem CID for the compound it is used directly (no name lookup);
    otherwise the name is looked up. Properties are then fetched in batches for all CIDs."""
    client = client or Client(delay=0.25)
    comps = sorted({c[0]: (c[0], c[1], c[2] if len(c) > 2 else None) for c in compounds}
                   .values())
    with SnapshotWriter(dest_root) as snap:
        given = [{"compound_key": k, "query": n, "cid": int(cid)}
                 for k, n, cid in comps if cid is not None]
        write_jsonl(snap.dir / GIVEN_FILE, given)
        lookups = []
        for key, name, cid in comps:
            if cid is not None:
                continue
            rec = client.request("POST", f"{BASE}/compound/name/cids/JSON", data={"name": name})
            lookups.append({"compound_key": key, "query": name, **rec})
        write_jsonl(snap.dir / NAMES_FILE, lookups)

        cids = sorted({c for lk in lookups for c in _cids(lk)} | {g["cid"] for g in given})
        props = []
        for i in range(0, len(cids), PROPERTY_BATCH):
            batch = cids[i : i + PROPERTY_BATCH]
            props.append(client.request(
                "POST", f"{BASE}/compound/cid/property/{PROPERTIES}/JSON",
                data={"cid": ",".join(map(str, batch))}))
        write_jsonl(snap.dir / PROPS_FILE, props)

        return snap.finish({
            "source": SOURCE, "source_name": "PubChem PUG-REST",
            "download_url": BASE, "docs_url": DOCS_URL, "terms_url": POLICY_URL,
            "derived_from": derived_from,
            "method": "PubChem CID supplied by DrugAge when available; otherwise POST "
                      "compound/name/cids (synonym match) on the DrugAge compound name; then "
                      f"compound/cid/property/{PROPERTIES}",
            "n_names": len(lookups), "n_drugage_cids": len(given), "n_cids": len(cids),
            "n_failed_requests": sum(r["error"] is not None for r in lookups + props),
            "license": LICENSE, "license_url": LICENSE_URL,
            "citation": CITATION, "tool": f"longevity-lab {__version__}",
        })


def _cids(rec: dict[str, Any]) -> list[int]:
    if rec.get("status") != 200 or not rec.get("body"):
        return []
    return [int(c) for c in json.loads(rec["body"]).get("IdentifierList", {}).get("CID", [])]


def _norm(s: str | None) -> str:
    """Case / space / punctuation-insensitive, but primes (3' vs 3), Greek letters and optical
    signs ((+) vs (-)) are kept: they distinguish different compounds."""
    t = unicodedata.normalize("NFKC", s or "").casefold()
    t = re.sub(r"[′’ʹ`´']", "'", t).replace("″", "''")
    for a, b in (("(+/-)", "rac"), ("(±)", "rac"), ("(+)", "plus"), ("(-)", "minus"),
                 ("(−)", "minus")):
        t = t.replace(a, b)
    return re.sub(r"[^0-9a-z'α-ω]", "", t)


def parse(snapshot_dir: Path) -> pd.DataFrame:
    """One row per DrugAge compound_key."""
    props: dict[int, dict[str, Any]] = {}
    for rec in read_jsonl(snapshot_dir / PROPS_FILE):
        if rec.get("status") == 200:
            for p in json.loads(rec["body"])["PropertyTable"]["Properties"]:
                props[int(p["CID"])] = p
    rows = []
    given = snapshot_dir / GIVEN_FILE
    items = [{**g, "_given": True} for g in (read_jsonl(given) if given.is_file() else [])]
    for lk in items + read_jsonl(snapshot_dir / NAMES_FILE):
        cids = [lk["cid"]] if lk.get("_given") else _cids(lk)
        if lk.get("_given"):
            lk = {**lk, "status": 200, "error": None}
        if lk.get("error") or lk.get("status") not in (200, 404):
            status = "error"
        elif lk["status"] == 404 or not cids:
            status = "not_found"
        else:
            status = "unique" if len(cids) == 1 else "multiple"
        p = props.get(cids[0], {}) if status == "unique" else {}
        rows.append({
            "compound_key": lk["compound_key"], "query_name": lk["query"],
            "id_source": "drugage" if lk.get("_given") else "name_lookup",
            "match_status": status, "n_cids": len(cids),
            "all_cids": json.dumps(cids),
            "pubchem_cid": cids[0] if status == "unique" else None,
            "pubchem_title": p.get("Title"), "inchikey": p.get("InChIKey"),
            "molecular_formula": p.get("MolecularFormula"),
            "molecular_weight": float(p["MolecularWeight"]) if p.get("MolecularWeight") else None,
            "smiles": p.get("SMILES"),
            "covalent_unit_count": p.get("CovalentUnitCount"),
            "title_matches": (_norm(p.get("Title")) == _norm(lk["query"])) if p else None,
            "multi_component": (p["CovalentUnitCount"] > 1)
            if p.get("CovalentUnitCount") is not None else None,
            "pubchem_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cids[0]}"
            if status == "unique" else None,
        })
    df = pd.DataFrame(rows)
    for c in ("pubchem_cid", "n_cids", "covalent_unit_count"):
        df[c] = df[c].astype("Int64")
    for c in ("title_matches", "multi_component"):
        df[c] = df[c].astype("boolean")
    return df
