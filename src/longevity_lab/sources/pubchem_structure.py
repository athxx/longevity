"""PubChem parent compounds and components, for reviewing DrugAge name -> structure matches.

For a salt or hydrate (CovalentUnitCount > 1) PubChem records a **parent compound**: the
active organic moiety, e.g. CID 8980 diphenhydramine hydrochloride -> CID 3100 diphenhydramine.
It is published in the record's "Parent Compound" section, served by PUG-View
(``pug_view/data/compound/<cid>/JSON?heading=Parent Compound``; documentation
https://pubchem.ncbi.nlm.nih.gov/docs/pug-view). PUG-REST ``cids_type=component`` lists the
separate covalent units. 404 "No data found" from PUG-View means PubChem gives no parent (typical
for inorganic salts, metal complexes and mixtures) - recorded, not an error.

Saved verbatim (``status`` + body per request, like sources/pubchem.py):
* ``parents.jsonl``      - PUG-View Parent Compound section per queried CID
* ``components.jsonl``   - PUG-REST component CIDs per queried CID
* ``name_lookup.jsonl``  - extra name -> CID lookups requested by ``curation/structure_review``
* ``inchikey_lookup.jsonl`` - InChIKey -> CID for ChEMBL structures that differ from PubChem's
* ``descriptions.jsonl`` - PUG-View "Record Description" (text quoted as review evidence)
* ``properties.jsonl``   - properties of every CID seen (queried, parents, components, extra)
"""

from __future__ import annotations

import json
import re
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter, read_jsonl, write_jsonl
from longevity_lab.sources import pubchem
from longevity_lab.sources.http import Client

SOURCE = "pubchem_structure"
VIEW = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON"
VIEW_DOCS = "https://pubchem.ncbi.nlm.nih.gov/docs/pug-view"
PARENT_HEADING = "Parent Compound"
DESCRIPTION_HEADING = "Record Description"
_PARENT_RE = re.compile(r"^CID (\d+)\b")


def fetch(cids: Iterable[int], dest_root: Path, derived_from: dict[str, str],
          extra_cids: Iterable[int] = (), names: Iterable[str] = (),
          inchikeys: Iterable[str] = (), descriptions: Iterable[int] = (),
          client: Client | None = None) -> Path:
    """Parent + components for ``cids``; properties for those, their parents / components and
    ``extra_cids``; name lookups for ``names``; InChIKey lookups for ``inchikeys``."""
    client = client or Client(delay=0.25)
    cids = sorted({int(c) for c in cids})
    with SnapshotWriter(dest_root) as snap:
        parents, comps = [], []
        for cid in cids:
            parents.append({"cid": cid, **client.request(
                "GET", VIEW.format(cid=cid), params={"heading": PARENT_HEADING})})
            comps.append({"cid": cid, **client.request(
                "GET", f"{pubchem.BASE}/compound/cid/{cid}/cids/JSON",
                params={"cids_type": "component"})})
        lookups = [{"query": n, **client.request(
            "POST", f"{pubchem.BASE}/compound/name/cids/JSON", data={"name": n})}
            for n in sorted(set(names))]
        ik = [{"query": k, **client.request(
            "GET", f"{pubchem.BASE}/compound/inchikey/{k}/cids/JSON")}
            for k in sorted(set(inchikeys))]
        desc = [{"cid": c, **client.request("GET", VIEW.format(cid=c),
                                            params={"heading": DESCRIPTION_HEADING})}
                for c in sorted({int(c) for c in descriptions})]
        seen = set(cids) | {int(c) for c in extra_cids} | {d["cid"] for d in desc}
        seen |= {p for r in parents if (p := _parent(r)) is not None}
        seen |= {c for r in comps for c in _cid_list(r)}
        seen |= {c for r in lookups + ik for c in _cid_list(r)}
        ordered = sorted(seen)
        props = [client.request("POST", f"{pubchem.BASE}/compound/cid/property/"
                                f"{pubchem.PROPERTIES}/JSON",
                                data={"cid": ",".join(map(str, ordered[i:i + 100]))})
                 for i in range(0, len(ordered), 100)]
        for name, recs in (("parents.jsonl", parents), ("components.jsonl", comps),
                           ("name_lookup.jsonl", lookups), ("inchikey_lookup.jsonl", ik),
                           ("descriptions.jsonl", desc),
                           ("properties.jsonl", props)):
            write_jsonl(snap.dir / name, recs)
        failed = [r for r in parents if r["status"] not in (200, 404)]
        failed += [r for r in comps + lookups + ik + desc + props
                   if r["status"] not in (200, 404)]
        return snap.finish({
            "source": SOURCE, "source_name": "PubChem PUG-View (Parent Compound) + PUG-REST",
            "download_url": pubchem.BASE, "docs_url": VIEW_DOCS, "terms_url": pubchem.POLICY_URL,
            "derived_from": derived_from,
            "method": "PUG-View heading 'Parent Compound' and PUG-REST cids_type=component per "
                      "multi-component CID; name lookups listed in curation/structure_review."
                      f"toml; properties {pubchem.PROPERTIES}",
            "n_queried_cids": len(cids), "n_names": len(lookups), "n_inchikeys": len(ik),
            "n_descriptions": len(desc),
            "n_property_cids": len(seen),
            "n_failed_requests": len(failed),
            "license": pubchem.LICENSE, "license_url": pubchem.LICENSE_URL,
            "citation": pubchem.CITATION, "tool": f"longevity-lab {__version__}",
        })


def _cid_list(rec: dict[str, Any]) -> list[int]:
    if rec.get("status") != 200 or not rec.get("body"):
        return []
    return [int(c) for c in json.loads(rec["body"]).get("IdentifierList", {}).get("CID", [])]


def _strings(rec: dict[str, Any], heading: str) -> list[str]:
    """All StringWithMarkup strings under ``heading`` in a PUG-View response."""
    if rec.get("status") != 200 or not rec.get("body"):
        return []
    out: list[str] = []

    def walk(sec: dict) -> None:
        for s in sec.get("Section", []):
            if s.get("TOCHeading") == heading:
                for info in s.get("Information", []):
                    out.extend(sw.get("String", "") for sw in
                               (info.get("Value") or {}).get("StringWithMarkup", []))
            walk(s)

    walk(json.loads(rec["body"]).get("Record", {}))
    return out


def _parent(rec: dict[str, Any]) -> int | None:
    """Parent CID from a PUG-View 'Parent Compound' response ('CID 3100 (Diphenhydramine)');
    None when absent or not a single CID."""
    found = {int(m.group(1)) for s in _strings(rec, PARENT_HEADING)
             if (m := _PARENT_RE.match(s))}
    return found.pop() if len(found) == 1 else None


def parse(snapshot_dir: Path) -> dict[str, Any]:
    """{'parent': {cid: parent_cid | None}, 'components': {cid: [cids]},
    'names': {name: [cids]}, 'inchikeys': {key: [cids]}, 'descriptions': {cid: text},
    'properties': {cid: {...}}}"""
    def rows(name):
        p = snapshot_dir / name
        return read_jsonl(p) if p.is_file() else []

    props: dict[int, dict] = {}
    for rec in rows("properties.jsonl"):
        if rec.get("status") == 200:
            for p in json.loads(rec["body"])["PropertyTable"]["Properties"]:
                props[int(p["CID"])] = p
    return {"parent": {int(r["cid"]): _parent(r) for r in rows("parents.jsonl")},
            "components": {int(r["cid"]): _cid_list(r) for r in rows("components.jsonl")},
            "names": {r["query"]: _cid_list(r) for r in rows("name_lookup.jsonl")},
            "inchikeys": {r["query"]: _cid_list(r) for r in rows("inchikey_lookup.jsonl")},
            "descriptions": {int(r["cid"]): " ".join(_strings(r, DESCRIPTION_HEADING))
                             for r in rows("descriptions.jsonl")},
            "properties": props}
