"""Filesystem layout. All paths are resolved lazily so tests can override them via env vars."""

from __future__ import annotations

import os
from pathlib import Path


def project_root() -> Path:
    env = os.environ.get("LONGEVITY_LAB_HOME")
    if env:
        return Path(env).resolve()
    # src/longevity_lab/config.py -> repository root
    return Path(__file__).resolve().parents[2]


def data_dir() -> Path:
    return project_root() / "data"


def raw_dir(source: str) -> Path:
    """Immutable raw snapshots for one source, e.g. data/raw/drugage/<snapshot_id>/."""
    return data_dir() / "raw" / source


def db_path() -> Path:
    env = os.environ.get("LONGEVITY_LAB_DB")
    if env:
        return Path(env).resolve()
    return data_dir() / "processed" / "longevity_lab.duckdb"
