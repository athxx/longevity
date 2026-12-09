"""Provenance helpers: snapshot ids, checksums and manifests.

Every raw download lives in its own directory ``data/raw/<source>/<snapshot_id>/`` together with a
``manifest.json`` describing where it came from, when, and its SHA-256 checksums. Raw snapshots are
never modified after they are written.
"""

from __future__ import annotations

import hashlib
import json
import re
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

MANIFEST_NAME = "manifest.json"
SNAPSHOT_ID_RE = re.compile(r"^\d{8}T\d{6}Z$")


def utc_now() -> datetime:
    return datetime.now(UTC).replace(microsecond=0)


def snapshot_id_for(ts: datetime) -> str:
    return ts.strftime("%Y%m%dT%H%M%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def file_record(path: Path) -> dict[str, Any]:
    return {"name": path.name, "bytes": path.stat().st_size, "sha256": sha256_file(path)}


def write_manifest(snapshot_dir: Path, manifest: dict[str, Any]) -> Path:
    path = snapshot_dir / MANIFEST_NAME
    path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return path


def read_manifest(snapshot_dir: Path) -> dict[str, Any]:
    return json.loads((snapshot_dir / MANIFEST_NAME).read_text(encoding="utf-8"))


def list_snapshots(source_dir: Path) -> list[Path]:
    """Completed snapshots (have a manifest), oldest first."""
    if not source_dir.is_dir():
        return []
    return sorted(
        p
        for p in source_dir.iterdir()
        if p.is_dir() and SNAPSHOT_ID_RE.match(p.name) and (p / MANIFEST_NAME).is_file()
    )


def resolve_snapshot(source_dir: Path, snapshot_id: str | None = None) -> Path:
    snaps = list_snapshots(source_dir)
    if not snaps:
        raise FileNotFoundError(f"No snapshots found in {source_dir}. Run the fetch command first.")
    if snapshot_id is None:
        return snaps[-1]
    for s in snaps:
        if s.name == snapshot_id:
            return s
    raise FileNotFoundError(f"Snapshot {snapshot_id!r} not found in {source_dir}")


def verify_checksums(snapshot_dir: Path, manifest: dict[str, Any]) -> list[str]:
    """Return a list of problems (empty if every file matches its recorded checksum)."""
    problems = []
    for rec in manifest.get("files", []):
        p = snapshot_dir / rec["name"]
        if not p.is_file():
            problems.append(f"missing file {rec['name']}")
        elif sha256_file(p) != rec["sha256"]:
            problems.append(f"checksum mismatch for {rec['name']}")
    return problems


class SnapshotWriter:
    """Write a snapshot atomically: files go to ``.partial-<id>/`` and the directory is renamed
    to ``<id>/`` only after the manifest is written. On any error the partial dir is removed."""

    def __init__(self, dest_root: Path):
        self.started = utc_now()
        self.snapshot_id = snapshot_id_for(self.started)
        self.final_dir = dest_root / self.snapshot_id
        if self.final_dir.exists():
            raise FileExistsError(self.final_dir)
        self.dir = dest_root / f".partial-{self.snapshot_id}"

    def __enter__(self) -> SnapshotWriter:
        self.dir.mkdir(parents=True, exist_ok=False)
        return self

    def finish(self, manifest: dict[str, Any]) -> Path:
        files = sorted(p for p in self.dir.iterdir() if p.is_file() and p.name != MANIFEST_NAME)
        manifest = {"snapshot_id": self.snapshot_id,
                    "downloaded_at_utc": self.started.isoformat(),
                    **manifest,
                    "files": [file_record(p) for p in files]}
        write_manifest(self.dir, manifest)
        self.dir.rename(self.final_dir)
        return self.final_dir

    def __exit__(self, exc_type, exc, tb) -> None:
        if self.dir.exists():  # finish() not reached or failed
            import shutil

            shutil.rmtree(self.dir, ignore_errors=True)


def write_jsonl(path: Path, rows) -> int:
    n = 0
    with path.open("w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r, ensure_ascii=False) + "\n")
            n += 1
    return n


def read_jsonl(path: Path) -> list[dict[str, Any]]:
    with path.open(encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]
