from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
import csv
import io
from pathlib import Path
import shlex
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
    """Load TSV sample manifest, strip comment lines, and normalize optional paths & units."""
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
        cleaned.setdefault("unit_id", "")
        if not cleaned["unit_id"]:
            cleaned["unit_id"] = "unit1"
        cleaned.setdefault("bam", "")
        cleaned.setdefault("layout", "")
        cleaned.setdefault("fastq_1", "")
        cleaned.setdefault("fastq_2", "")
        cleaned.setdefault("sra_id", "")
        cleaned.setdefault("sra_layout", "")
        cleaned.setdefault("sj_tab", "")
        cleaned.setdefault("pair_group", "")
        cleaned.setdefault("long_read_preset", "")
        cleaned["raw_sra_layout"] = cleaned.get("sra_layout", "")
        cleaned["sra_layout"] = cleaned.get("sra_layout", "").strip().lower()
        cleaned["raw_layout"] = cleaned.get("layout", "")
        cleaned["layout"] = cleaned.get("layout", "").strip().lower()
        cleaned["raw_strandedness"] = cleaned.get("strandedness", "")
        cleaned["strandedness"] = normalize_strandedness(
            cleaned.get("strandedness", "auto")
        )
        for path_col in ("bam", "fastq_1", "fastq_2", "sj_tab"):
            cleaned[f"resolved_{path_col}"] = _resolve_opt_path(
                cleaned.get(path_col, ""), root
            )
        rows.append(cleaned)
    return rows, fields


def unit_key(row: dict[str, str]) -> str:
    return f"{row['sample_id']}__{row.get('unit_id') or 'unit1'}"


def unit_ids(rows: list[dict[str, str]]) -> list[str]:
    return [unit_key(row) for row in rows]


def units_by_sample(rows: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        sid = row.get("sample_id", "").strip()
        if sid:
            grouped[sid].append(row)
    return dict(grouped)


def sample_by_unit(rows: list[dict[str, str]], unit: str) -> dict[str, str]:
    for row in rows:
        if unit_key(row) == unit:
            return row
    raise KeyError(f"Unknown sample unit: {unit}")


def unique_sample_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Return one canonical row per biological `sample_id` in manifest order."""
    seen: set[str] = set()
    out: list[dict[str, str]] = []
    for row in rows:
        sid = row.get("sample_id", "").strip()
        if not sid or sid in seen:
            continue
        seen.add(sid)
        out.append(row)
    return out


def sample_ids(rows: list[dict[str, str]]) -> list[str]:
    return [r["sample_id"] for r in unique_sample_rows(rows)]


def sample_metadata(rows: list[dict[str, str]], sample: str, key: str) -> str:
    values = {row.get(key, "") for row in units_by_sample(rows)[sample]}
    if len(values) != 1:
        raise ValueError(f"Sample {sample} has inconsistent {key}: {sorted(values)}")
    return values.pop()


def samples_by_role(rows: list[dict[str, str]], role: str) -> list[dict[str, str]]:
    return [r for r in unique_sample_rows(rows) if r.get("assay_role") == role]


def short_rna_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return samples_by_role(rows, "short_rna")


def long_rna_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return samples_by_role(rows, "long_rna")


def end_5p_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return samples_by_role(rows, "end_5p")


def end_3p_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return samples_by_role(rows, "end_3p")


def sample_map(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    return {r["sample_id"]: r for r in unique_sample_rows(rows)}


SHORT_ALIGN_ROLES = {"short_rna", "end_5p", "end_3p"}


def sample_has_bam(row: dict[str, str]) -> bool:
    return bool(row.get("resolved_bam", "").strip())


def row_has_fastq(row: dict[str, str]) -> bool:
    return (not sample_has_bam(row)) and bool(row.get("resolved_fastq_1", "").strip())


def row_has_sra(row: dict[str, str]) -> bool:
    return (
        (not sample_has_bam(row))
        and (not bool(row.get("resolved_fastq_1", "").strip()))
        and bool(row.get("sra_id", "").strip())
    )


def has_sra_samples(rows: list[dict[str, str]]) -> bool:
    return any(row_has_sra(row) for row in rows)


def sra_units(rows: list[dict[str, str]]) -> list[str]:
    return [unit_key(row) for row in rows if row_has_sra(row)]


def sra_fastq_path(row: dict[str, str], results_dir: str, read: str) -> str:
    suffix = "R1" if read == "R1" else "R2"
    return f"{results_dir}/fastq/sra/{unit_key(row)}_{suffix}.fastq.gz"


def sample_needs_alignment(row: dict[str, str]) -> bool:
    """True when no pre-aligned BAM is supplied and FASTQ or SRA input is present."""
    return row_has_fastq(row) or row_has_sra(row)


def row_is_paired(row: dict[str, str]) -> bool:
    if row.get("resolved_fastq_1", "").strip():
        return bool(row.get("resolved_fastq_2", "").strip())
    if sample_has_bam(row):
        return row.get("layout", "").strip().lower() == "paired"
    return row.get("sra_layout", "").strip().lower() == "paired"


def sample_has_quant_reads(rows: list[dict[str, str]], sample: str) -> bool:
    """True when every unit of `sample` supplies `fastq_1` or `sra_id` (even if `bam` is also provided)."""
    u_rows = units_by_sample(rows).get(sample, [])
    return bool(u_rows) and all(
        bool(r.get("resolved_fastq_1", "").strip()) or bool(r.get("sra_id", "").strip())
        for r in u_rows
    )


def sample_is_paired_fastq(row: dict[str, str]) -> bool:
    """Backward-compatible helper returning whether a FASTQ/SRA row is paired-end."""
    return sample_needs_alignment(row) and row_is_paired(row)


def unit_layout(rows: list[dict[str, str]], unit: str) -> str:
    return "paired" if row_is_paired(sample_by_unit(rows, unit)) else "single"


def sample_layout(rows: list[dict[str, str]], sample: str) -> str:
    layouts = {
        "paired" if row_is_paired(row) else "single"
        for row in units_by_sample(rows)[sample]
    }
    if len(layouts) != 1:
        raise ValueError(f"Sample {sample} mixes paired-end and single-end units")
    return layouts.pop()


def pre_trimming_fastq_for_read(
    rows: list[dict[str, str]], unit: str, read: str, results_dir: str
) -> str:
    row = sample_by_unit(rows, unit)
    has_sra = bool(row.get("sra_id", "").strip()) and not bool(row.get("resolved_fastq_1", "").strip())
    if read == "R1":
        if row.get("resolved_fastq_1"):
            return row["resolved_fastq_1"]
        if has_sra:
            return sra_fastq_path(row, results_dir, "R1")
        raise ValueError(f"Sample unit {unit} has neither fastq_1 nor sra_id for R1")
    if read == "R2":
        if row.get("resolved_fastq_2"):
            return row["resolved_fastq_2"]
        if has_sra and row.get("sra_layout", "").strip().lower() == "paired":
            return sra_fastq_path(row, results_dir, "R2")
        raise ValueError(f"Sample unit {unit} does not have an R2 FASTQ")
    raise ValueError(f"Unsupported read selector: {read}")


def optional_pre_trimming_fastq_for_read(
    rows: list[dict[str, str]], unit: str, read: str, results_dir: str
) -> list[str]:
    row = sample_by_unit(rows, unit)
    has_sra = bool(row.get("sra_id", "").strip()) and not bool(row.get("resolved_fastq_1", "").strip())
    if read == "R1":
        if row.get("resolved_fastq_1") or has_sra:
            return [pre_trimming_fastq_for_read(rows, unit, "R1", results_dir)]
        return []
    if read == "R2":
        if row.get("resolved_fastq_2") or (has_sra and row.get("sra_layout", "").strip().lower() == "paired"):
            return [pre_trimming_fastq_for_read(rows, unit, "R2", results_dir)]
        return []
    raise ValueError(f"Unsupported read selector: {read}")


def alignment_fastq_1(
    rows: list[dict[str, str]],
    sample: str,
    results_dir: str,
    use_trimmed: bool,
) -> list[str]:
    unit_rows = units_by_sample(rows)[sample]
    if use_trimmed:
        return [
            f"{results_dir}/fastq/trimmed/{unit_key(row)}_R1.fastq.gz"
            for row in unit_rows
        ]
    return [
        pre_trimming_fastq_for_read(rows, unit_key(row), "R1", results_dir)
        for row in unit_rows
    ]


def alignment_fastq_2(
    rows: list[dict[str, str]],
    sample: str,
    results_dir: str,
    use_trimmed: bool,
) -> list[str]:
    unit_rows = units_by_sample(rows)[sample]
    if not any(row_is_paired(row) for row in unit_rows):
        return []
    if use_trimmed:
        return [
            f"{results_dir}/fastq/trimmed/{unit_key(row)}_R2.fastq.gz"
            for row in unit_rows
            if row_is_paired(row)
        ]
    return [
        pre_trimming_fastq_for_read(rows, unit_key(row), "R2", results_dir)
        for row in unit_rows
        if row_is_paired(row)
    ]


def as_csv(values: Any) -> str:
    if isinstance(values, str):
        return values
    return ",".join(str(value) for value in values)


def as_space(values: Any) -> str:
    if isinstance(values, str):
        return shlex.quote(values) if values else ""
    return " ".join(shlex.quote(str(value)) for value in values)


def star_reads_arg(r1: Any, r2: Any) -> str:
    r1_csv = as_csv(r1)
    r2_csv = as_csv(r2)
    if r1_csv and r2_csv:
        return f"{shlex.quote(r1_csv)} {shlex.quote(r2_csv)}"
    if r2_csv:
        return shlex.quote(r2_csv)
    return shlex.quote(r1_csv)


def kallisto_paired_reads_arg(r1: Sequence[str] | Any, r2: Sequence[str] | Any) -> str:
    r1_list = [r1] if isinstance(r1, str) else list(r1)
    r2_list = [r2] if isinstance(r2, str) else list(r2)
    pairs: list[str] = []
    for a, b in zip(r1_list, r2_list):
        pairs.extend([shlex.quote(str(a)), shlex.quote(str(b))])
    return " ".join(pairs)


def prealigned_bam_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [r for r in unique_sample_rows(rows) if sample_has_bam(r)]


def short_align_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        r
        for r in unique_sample_rows(rows)
        if sample_needs_alignment(r) and r.get("assay_role") in SHORT_ALIGN_ROLES
    ]


def long_align_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        r
        for r in unique_sample_rows(rows)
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
    for lr in lr_list:
        pg = lr.get("pair_group", "").strip()
        if pg:
            lr_by_group.setdefault(pg, []).append(lr)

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
