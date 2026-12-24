from __future__ import annotations

from pathlib import Path
import re
from typing import Any

INDEX_KEYS = {
    "star": "star",
    "minimap2": "minimap2",
}

STAR_INDEX_FILES = (
    "Genome",
    "SA",
    "SAindex",
    "chrLength.txt",
    "chrName.txt",
    "chrNameLength.txt",
    "chrStart.txt",
    "genomeParameters.txt",
)


def genome_name(config: dict[str, Any]) -> str:
    return str((config.get("reference") or {}).get("name") or "genome").strip() or "genome"


def genome_slug(config: dict[str, Any]) -> str:
    raw = genome_name(config)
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


def genome_fasta(config: dict[str, Any]) -> str:
    return fasta_path(config)


def primary_gtf_path(config: dict[str, Any]) -> str:
    p = resolve_ref_path(config, (config.get("reference") or {}).get("gtf"))
    return p.as_posix() if p is not None else ""


def genome_gtf(config: dict[str, Any]) -> str:
    return primary_gtf_path(config)


def catalog_gtf_path(config: dict[str, Any]) -> str:
    p = resolve_ref_path(config, (config.get("reference") or {}).get("catalog_gtf"))
    if p is not None:
        return p.as_posix()
    if str(config.get("route") or "").strip() == "prune_then_augment":
        return primary_gtf_path(config)
    return ""


def configured_index(config: dict[str, Any], aligner: str) -> str:
    """Resolve `reference.indexes.<aligner>` with fallback to legacy `reference.<aligner>_index`."""
    key = INDEX_KEYS.get(aligner)
    if not key:
        return ""
    ref = config.get("reference") or {}
    indexes = ref.get("indexes") if isinstance(ref.get("indexes"), dict) else {}
    raw = indexes.get(key)
    if raw is None or str(raw).strip() == "":
        raw = ref.get(f"{key}_index")
    p = resolve_ref_path(config, str(raw) if raw is not None else None)
    return p.as_posix().rstrip("/") if p is not None else ""


def index_is_configured(config: dict[str, Any], aligner: str) -> bool:
    return bool(configured_index(config, aligner))


def configured_index_is_ready(config: dict[str, Any], aligner: str) -> bool:
    """Return True when a configured index path already contains the expected built files."""
    configured = configured_index(config, aligner)
    if not configured:
        return False
    index_path = Path(configured)
    if aligner == "star":
        return all((index_path / name).exists() for name in STAR_INDEX_FILES)
    if aligner == "minimap2":
        return index_path.is_file()
    return index_path.exists()


def index_requires_build(config: dict[str, Any], aligner: str) -> bool:
    return not configured_index_is_ready(config, aligner)


def generated_index_dir(config: dict[str, Any], results_dir: str, aligner: str) -> str:
    return f"{results_dir}/reference/{aligner}/{genome_slug(config)}"


def aligner_index_prefix(config: dict[str, Any], results_dir: str, aligner: str) -> str:
    return configured_index(config, aligner) or generated_index_dir(
        config, results_dir, aligner
    )


def aligner_index_marker(config: dict[str, Any], results_dir: str, aligner: str) -> str:
    prefix = aligner_index_prefix(config, results_dir, aligner)
    if aligner == "star":
        return f"{prefix}/.annotcleaner_star_index.done"
    return f"{prefix}.annotcleaner_{aligner}_index.done"


def aligner_index_inputs(
    config: dict[str, Any], results_dir: str, aligner: str
) -> list[str]:
    if configured_index_is_ready(config, aligner):
        return []
    return [aligner_index_marker(config, results_dir, aligner)]


def minimap2_index_target(
    config: dict[str, Any], results_dir: str, preset_slug: str
) -> str:
    configured = configured_index(config, "minimap2")
    if configured:
        return configured
    return f"{generated_index_dir(config, results_dir, 'minimap2')}/{genome_slug(config)}.{preset_slug}.mmi"


def star_index_path(config: dict[str, Any]) -> str:
    return configured_index(config, "star")


def minimap2_index_path(config: dict[str, Any]) -> str:
    return configured_index(config, "minimap2")
