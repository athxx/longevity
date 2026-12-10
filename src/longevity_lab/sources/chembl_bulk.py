"""ChEMBL official release file: all compound structures (``chembl_<N>_chemreps.txt.gz``).

Downloaded from the ChEMBL FTP ``latest`` directory together with ``checksums.txt`` (official
SHA-256 list), ``LICENSE`` and ``REQUIRED.ATTRIBUTION``. Only these whitelisted files are fetched;
the chemreps file is verified against the official SHA-256 before the snapshot is completed.

Used for the analogue search (``analogues.py``): structures of every ChEMBL compound, with
ChEMBL IDs preserved and the release number recorded, as REQUIRED.ATTRIBUTION asks.
Columns (tab-separated): chembl_id, canonical_smiles, standard_inchi, standard_inchi_key.
"""

from __future__ import annotations

import gzip
import hashlib
import re
from collections.abc import Iterator
from pathlib import Path

from longevity_lab import __version__
from longevity_lab.provenance import SnapshotWriter
from longevity_lab.sources import chembl
from longevity_lab.sources.http import Client

SOURCE = "chembl_bulk"
FTP = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest"
CHEMREPS_RE = re.compile(r"^chembl_(\d+)_chemreps\.txt\.gz$")
EXTRA = ("LICENSE", "REQUIRED.ATTRIBUTION")
COLUMNS = ["chembl_id", "canonical_smiles", "standard_inchi", "standard_inchi_key"]
# verbatim from REQUIRED.ATTRIBUTION (ChEMBL 37 FTP, 2026-12-10): "the primary current citation"
CITATION = ("Mendez D, Gaulton A, Bento AP, Chambers J, De Veij M, Félix E, Magariños MP, "
            "Mosquera JF, Mutowo P, Nowotka M, Gordillo-Marañón M, Hunter F, Junco L, "
            "Mugumbate G, Rodriguez-Lopez M, Atkinson F, Bosc N, Radoux CJ, Segura-Cabrera A, "
            "Hersey A, Leach AR. ChEMBL: towards direct deposition of bioassay data. Nucleic "
            "Acids Res. 2019 47(D1):D930-D940. DOI: 10.1093/nar/gky1075")


class FetchError(RuntimeError):
    pass


def parse_checksums(text: str) -> dict[str, str]:
    out = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) == 2 and re.fullmatch(r"[0-9a-f]{64}", parts[0]):
            out[parts[1]] = parts[0]
    return out


def fetch(dest_root: Path, client: Client | None = None) -> Path:
    client = client or Client(delay=1.0, timeout=300)
    r = client.request("GET", f"{FTP}/checksums.txt")
    if r["status"] != 200:
        raise FetchError(f"checksums.txt: {r['status'] or r['error']}")
    sums = parse_checksums(r["body"])
    names = [n for n in sums if CHEMREPS_RE.match(n)]
    if len(names) != 1:  # never guess between several releases
        raise FetchError(f"expected exactly one chemreps file in checksums.txt, got {names}")
    name = names[0]
    release = CHEMREPS_RE.match(name).group(1)
    with SnapshotWriter(dest_root) as snap:
        (snap.dir / "checksums.txt").write_text(r["body"], encoding="utf-8")
        files = {}
        for fname in (name, *EXTRA):
            rec = client.request("GET", f"{FTP}/{fname}", binary=True)
            if rec["status"] != 200:
                raise FetchError(f"{fname}: {rec['status'] or rec['error']}")
            (snap.dir / fname).write_bytes(rec["body"])
            files[fname] = {"url": f"{FTP}/{fname}", "headers": rec["headers"],
                            "fetched_at_utc": rec["fetched_at_utc"]}
        got = hashlib.sha256((snap.dir / name).read_bytes()).hexdigest()
        if got != sums[name]:
            raise FetchError(f"{name}: SHA-256 {got} != official {sums[name]}")
        return snap.finish({
            "source": SOURCE, "source_name": f"ChEMBL {release} release files (FTP)",
            "download_url": FTP, "release": {"chembl_db_version": f"ChEMBL_{release}"},
            "chemreps_file": name, "official_sha256": sums[name], "sha256_verified": True,
            "downloads": files, "license": chembl.LICENSE, "license_url": chembl.LICENSE_URL,
            "citation": CITATION, "citation_note": "from REQUIRED.ATTRIBUTION; ChEMBL also asks "
            "that ChEMBL IDs are preserved and the release number displayed",
            "tool": f"longevity-lab {__version__}",
        })


def iter_chemreps(path: Path) -> Iterator[tuple[int, list[str]]]:
    """(line number, [chembl_id, smiles, inchi, inchikey]); checks the header."""
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header != COLUMNS:
            raise FetchError(f"chemreps header changed: {header}")
        for i, line in enumerate(fh, 2):
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 4:
                yield i, parts
