from __future__ import annotations

from pathlib import Path
import re
from typing import Any


def genome_slug(config: dict[str, Any]) -> str:
    raw = str((config.get("reference") or {}).get("name") or "genome").strip()
    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", raw)
    return slug or "genome"


def resolve_ref_path(config: dict[str, Any], value: str | None) -> Path | None:
    raw = (value or "").strip() if isinstance(value, str) else ""
    if not raw:
        return None
    p = Path(raw)
    if p.is_absolute():
        return p
    root = Path((config.get("_cleanflow") or {}).get("project_root") or Path.cwd())
    return (root / p).resolve()


def fasta_path(config: dict[str, Any]) -> str:
    p = resolve_ref_path(config, (config.get("reference") or {}).get("fasta"))
    return p.as_posix() if p is not None else ""


def primary_gtf_path(config: dict[str, Any]) -> str:
    p = resolve_ref_path(config, (config.get("reference") or {}).get("gtf"))
    return p.as_posix() if p is not None else ""


def catalog_gtf_path(config: dict[str, Any]) -> str:
    p = resolve_ref_path(config, (config.get("reference") or {}).get("catalog_gtf"))
    return p.as_posix() if p is not None else ""


def star_index_path(config: dict[str, Any]) -> str:
    p = resolve_ref_path(config, (config.get("reference") or {}).get("star_index"))
    return p.as_posix() if p is not None else ""


def minimap2_index_path(config: dict[str, Any]) -> str:
    p = resolve_ref_path(config, (config.get("reference") or {}).get("minimap2_index"))
    return p.as_posix() if p is not None else ""
