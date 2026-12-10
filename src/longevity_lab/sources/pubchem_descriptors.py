"""PubChem computed descriptors for the analysis structures (phase 5 cross-check).

PUG-REST ``compound/cid/property/<list>/JSON`` (POST, 100 CIDs per request) for every
``analysis_cid`` in ``compound_structures``. These are PubChem's own computed values (XLogP3,
Cactvs TPSA / H-bond counts ...), used only to cross-check the RDKit descriptors; both are
**computed estimates**, not measurements. Licence / citation as for PubChem (see pubchem.py).
"""

from __future__ import annotations

import json
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter, read_jsonl, write_jsonl
from longevity_lab.sources import pubchem
from longevity_lab.sources.http import Client

SOURCE = "pubchem_descriptors"
PROPERTIES = ("MolecularFormula,MolecularWeight,ExactMass,XLogP,TPSA,HBondDonorCount,"
              "HBondAcceptorCount,RotatableBondCount,HeavyAtomCount,Charge")
FILE = "properties.jsonl"
BATCH = 100


def fetch(cids: Iterable[int], dest_root: Path, derived_from: dict[str, str],
          client: Client | None = None) -> Path:
    client = client or Client()
    ordered = sorted({int(c) for c in cids})
    with SnapshotWriter(dest_root) as snap:
        recs = [client.request("POST", f"{pubchem.BASE}/compound/cid/property/{PROPERTIES}/JSON",
                               data={"cid": ",".join(map(str, ordered[i:i + BATCH]))})
                for i in range(0, len(ordered), BATCH)]
        write_jsonl(snap.dir / FILE, recs)
        failed = [r for r in recs if r["status"] != 200]
        return snap.finish({
            "source": SOURCE, "source_name": "PubChem PUG-REST computed properties",
            "download_url": pubchem.BASE, "docs_url": pubchem.DOCS_URL,
            "terms_url": pubchem.POLICY_URL, "derived_from": derived_from,
            "properties": PROPERTIES, "n_cids": len(ordered), "n_failed_requests": len(failed),
            "license": pubchem.LICENSE, "license_url": pubchem.LICENSE_URL,
            "citation": pubchem.CITATION, "tool": f"longevity-lab {__version__}",
        })


def parse(snapshot_dir: Path) -> dict[int, dict[str, Any]]:
    out: dict[int, dict[str, Any]] = {}
    for r in read_jsonl(snapshot_dir / FILE):
        if r.get("status") == 200 and r.get("body"):
            for p in json.loads(r["body"]).get("PropertyTable", {}).get("Properties", []):
                out[int(p["CID"])] = p
    return out
