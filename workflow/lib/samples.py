from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Any


STRAND_ALIASES = {
    "reverse": "reverse",
    "antisense": "reverse",
    "rf": "reverse",
    "r": "reverse",
    "forward": "forward",
    "sense": "forward",
    "yes": "forward",
    "fr": "forward",
    "f": "forward",
    "unstranded": "unstranded",
    "no": "unstranded",
    "none": "unstranded",
    "u": "unstranded",
    "auto": "auto",
}


def normalize_strandedness(raw: str) -> str:
    key = (raw or "").strip().lower()
    return STRAND_ALIASES.get(key, key)


def _resolve_opt_path(raw: str, project_root: Path) -> str:
    val = (raw or "").strip()
    if not val:
        return ""
    p = Path(val)
    return (p if p.is_absolute() else (project_root / p).resolve()).as_posix()


def load_samples(
    samples_file: str | Path, project_root: str | Path
) -> tuple[list[dict[str, str]], list[str]]:
    """Load TSV sample manifest, strip comment lines, and normalize optional paths."""
    root = Path(project_root).resolve()
    sp = Path(samples_file)
    if not sp.is_absolute():
        sp = (root / sp).resolve()
    if not sp.exists():
        raise FileNotFoundError(f"Samples file does not exist: {sp}")

    with sp.open("r", encoding="utf-8", newline="") as handle:
        content = "".join(
            line for line in handle if not line.lstrip().startswith("#")
        )
    reader = csv.DictReader(io.StringIO(content), delimiter="\t")
    fields = list(reader.fieldnames or [])
    rows: list[dict[str, str]] = []
    for raw_row in reader:
        cleaned = {k: (v or "").strip() for k, v in raw_row.items() if k is not None}
        if not any(cleaned.values()):
            continue
        cleaned["raw_strandedness"] = cleaned.get("strandedness", "")
        cleaned["strandedness"] = normalize_strandedness(cleaned.get("strandedness", "auto"))
        for path_col in ("bam", "fastq_1", "fastq_2", "sj_tab"):
            cleaned[f"resolved_{path_col}"] = _resolve_opt_path(
                cleaned.get(path_col, ""), root
            )
        rows.append(cleaned)
    return rows, fields


def samples_by_role(rows: list[dict[str, str]], role: str) -> list[dict[str, str]]:
    return [r for r in rows if r.get("assay_role") == role]


def short_rna_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return samples_by_role(rows, "short_rna")


def long_rna_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return samples_by_role(rows, "long_rna")


def end_5p_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return samples_by_role(rows, "end_5p")


def end_3p_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return samples_by_role(rows, "end_3p")


def sample_map(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    return {r["sample_id"]: r for r in rows if r.get("sample_id")}


SHORT_ALIGN_ROLES = {"short_rna", "end_5p", "end_3p"}


def sample_has_bam(row: dict[str, str]) -> bool:
    return bool(row.get("resolved_bam", "").strip())


def sample_needs_alignment(row: dict[str, str]) -> bool:
    """True when no pre-aligned BAM is supplied and FASTQ input is present."""
    return (not sample_has_bam(row)) and bool(row.get("resolved_fastq_1", "").strip())


def sample_is_paired_fastq(row: dict[str, str]) -> bool:
    return bool(row.get("resolved_fastq_1", "").strip()) and bool(
        row.get("resolved_fastq_2", "").strip()
    )


def prealigned_bam_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [r for r in rows if sample_has_bam(r)]


def short_align_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        r
        for r in rows
        if sample_needs_alignment(r) and r.get("assay_role") in SHORT_ALIGN_ROLES
    ]


def long_align_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        r
        for r in rows
        if sample_needs_alignment(r) and r.get("assay_role") == "long_rna"
    ]


def plan_stringtie_units(
    config: dict[str, Any], rows: list[dict[str, str]]
) -> list[dict[str, str]]:
    """Compute per-unit StringTie assembly descriptors from `modules.assembly.mode` and `samples.tsv`.

    Each descriptor has keys:
      unit_id, kind ('short' | 'long' | 'mixed'), sr_sample, lr_sample, strandedness, stage_pass ('primary' | 'lr_preguide')
    """
    asm = (config.get("modules") or {}).get("assembly") or {}
    if not asm.get("enabled", False):
        return []
    mode = str(asm.get("mode", "auto")).strip().lower()
    sr_list = short_rna_samples(rows)
    lr_list = long_rna_samples(rows)

    if mode == "short_only":
        return [
            {
                "unit_id": r["sample_id"],
                "kind": "short",
                "sr_sample": r["sample_id"],
                "lr_sample": "",
                "strandedness": r["strandedness"],
                "stage_pass": "primary",
            }
            for r in sr_list
        ]

    if mode == "long_only":
        return [
            {
                "unit_id": r["sample_id"],
                "kind": "long",
                "sr_sample": "",
                "lr_sample": r["sample_id"],
                "strandedness": r["strandedness"],
                "stage_pass": "primary",
            }
            for r in lr_list
        ]

    if mode == "two_stage_lr_then_sr":
        units: list[dict[str, str]] = [
            {
                "unit_id": f"lrpre_{r['sample_id']}",
                "kind": "long",
                "sr_sample": "",
                "lr_sample": r["sample_id"],
                "strandedness": r["strandedness"],
                "stage_pass": "lr_preguide",
            }
            for r in lr_list
        ]
        units.extend(
            {
                "unit_id": r["sample_id"],
                "kind": "short",
                "sr_sample": r["sample_id"],
                "lr_sample": "",
                "strandedness": r["strandedness"],
                "stage_pass": "primary",
            }
            for r in sr_list
        )
        return units

    # mode in {"auto", "mixed"}
    if not lr_list:
        return [
            {
                "unit_id": r["sample_id"],
                "kind": "short",
                "sr_sample": r["sample_id"],
                "lr_sample": "",
                "strandedness": r["strandedness"],
                "stage_pass": "primary",
            }
            for r in sr_list
        ]
    if not sr_list:
        return [
            {
                "unit_id": r["sample_id"],
                "kind": "long",
                "sr_sample": "",
                "lr_sample": r["sample_id"],
                "strandedness": r["strandedness"],
                "stage_pass": "primary",
            }
            for r in lr_list
        ]

    # Pair short_rna and long_rna sharing a non-empty pair_group
    lr_by_group: dict[str, list[dict[str, str]]] = {}
    unpaired_lr: list[dict[str, str]] = []
    for lr in lr_list:
        pg = lr.get("pair_group", "").strip()
        if pg:
            lr_by_group.setdefault(pg, []).append(lr)
        else:
            unpaired_lr.append(lr)

    used_lr_ids: set[str] = set()
    units = []
    for sr in sr_list:
        pg = sr.get("pair_group", "").strip()
        matched_lrs = lr_by_group.get(pg, []) if pg else []
        if matched_lrs:
            lr = matched_lrs[0]
            used_lr_ids.add(lr["sample_id"])
            units.append(
                {
                    "unit_id": f"mix_{sr['sample_id']}__{lr['sample_id']}",
                    "kind": "mixed",
                    "sr_sample": sr["sample_id"],
                    "lr_sample": lr["sample_id"],
                    "strandedness": sr["strandedness"],
                    "stage_pass": "primary",
                }
            )
        else:
            units.append(
                {
                    "unit_id": sr["sample_id"],
                    "kind": "short",
                    "sr_sample": sr["sample_id"],
                    "lr_sample": "",
                    "strandedness": sr["strandedness"],
                    "stage_pass": "primary",
                }
            )

    for lr in lr_list:
        if lr["sample_id"] not in used_lr_ids:
            units.append(
                {
                    "unit_id": lr["sample_id"],
                    "kind": "long",
                    "sr_sample": "",
                    "lr_sample": lr["sample_id"],
                    "strandedness": lr["strandedness"],
                    "stage_pass": "primary",
                }
            )
    return units
