#!/usr/bin/env python3
"""Self-contained local configuration helper for AnnotationCleaner v2.

Materializes, activates, adds tools to, explains, and validates editable configuration
files from config/_catalog/. Works identically in both full git checkouts and
Snakedeploy deployments where only config/ is present locally.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from collections.abc import Mapping
from copy import deepcopy
import csv
import gzip
import io
from pathlib import Path
import re
import struct
import sys
from typing import Any

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None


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

SHORT_ALIGN_ROLES = {"short_rna", "end_5p", "end_3p"}

MULTI_STAGE_TOOL_SECTIONS: dict[str, set[str]] = {
    "cutadapt": {"demultiplex", "trim"},
    "isoseq": {"ccs", "skera", "lima", "refine"},
    "kallisto": {"index", "quant"},
    "minimap2": {"index", "align"},
    "samtools": {"sort", "collate", "filter"},
    "sra_tools": {"fasterq_dump"},
    "star": {"index", "align"},
    "stringtie": {"short_read", "long_read", "mixed", "merge"},
    "td2": {"longorfs", "predict"},
}

ADAPTER_TOOL_KEYS = {
    "fastp": {"detect_adapter_for_pe", "adapter_sequence", "adapter_sequence_r2"},
    "cutadapt": {"adapter_r1", "adapter_r2", "front_r1", "front_r2"},
}

ALLOWED_ROUTES = {
    "prune_reference",
    "augment_reference",
    "prune_then_augment",
    "trim_reference",
}
ALLOWED_ROLES = {"short_rna", "long_rna", "end_5p", "end_3p"}
ALLOWED_STRANDS = {"reverse", "forward", "unstranded", "auto"}
ALLOWED_QUANT_ENGINES = {"salmon_bam", "salmon_fastq", "kallisto"}
ALLOWED_UNEXPRESSED_POLICIES = {"keep_canonical", "keep_all", "drop"}
ALLOWED_TERMINAL_TRIM_ENDS = {"auto", "3p_only", "both"}
ALLOWED_ASSEMBLY_MODES = {
    "auto",
    "short_only",
    "long_only",
    "mixed",
    "two_stage_lr_then_sr",
}
ALLOWED_MERGER_ENGINES = {"native", "stringtie"}
ALLOWED_SHORT_ALIGNERS = {"star"}
ALLOWED_LONG_ALIGNERS = {"minimap2"}
ALLOWED_LR_PRESETS = {"auto", "splice", "splice:hq", "ont_drna"}
ALLOWED_SPLICE_GUIDE_SOURCES = {"auto", "catalog_gtf", "reference_gtf"}
ALLOWED_LR_CHEMISTRIES = {"auto", "ont_drna", "isoseq", "ont_cdna"}
ALLOWED_TRIMMING_TOOLS = {"fastp", "cutadapt"}
ALLOWED_ADAPTER_MODES = {"auto", "sequences", "explicit", "none"}
ALLOWED_CDS_ENGINES = {"native", "orfanage", "td2", "orfanage_then_td2"}
ALLOWED_PACBIO_STAGES = {
    "auto",
    "subreads",
    "hifi",
    "kinnex_mas8",
    "kinnex_mas16",
    "flnc",
}
EXPLICIT_PACBIO_STAGES = ALLOWED_PACBIO_STAGES - {"auto"}


def _inspect_bam_n_ref(bam_path: str | Path) -> dict[str, Any]:
    """Pure-stdlib BGZF BAM header inspector returning `{'is_bam': bool, 'n_ref': int}`."""
    p = Path(bam_path)
    if not p.is_file():
        return {"is_bam": False, "n_ref": 0}
    try:
        with p.open("rb") as raw_fh:
            if raw_fh.read(2) != b"\x1f\x8b":
                return {"is_bam": False, "n_ref": 0}
        with gzip.open(p, "rb") as fh:
            if fh.read(4) != b"BAM\x01":
                return {"is_bam": False, "n_ref": 0}
            l_text_b = fh.read(4)
            if len(l_text_b) < 4:
                return {"is_bam": False, "n_ref": 0}
            l_text = struct.unpack("<I", l_text_b)[0]
            fh.read(l_text)
            n_ref_b = fh.read(4)
            if len(n_ref_b) < 4:
                return {"is_bam": False, "n_ref": 0}
            return {"is_bam": True, "n_ref": int(struct.unpack("<I", n_ref_b)[0])}
    except Exception:
        return {"is_bam": False, "n_ref": 0}


def require_yaml() -> None:
    if yaml is None:
        raise SystemExit(
            "PyYAML is required. Install it in the active environment (e.g. conda install pyyaml)."
        )


def script_paths(config_root_override: Path | None = None) -> tuple[Path, Path, Path]:
    if config_root_override is not None:
        config_root = config_root_override.resolve()
    else:
        config_root = Path(__file__).resolve().parents[1]
    return config_root.parent, config_root, config_root / "_catalog"


def load_yaml(path: str | Path) -> dict[str, Any]:
    require_yaml()
    yaml_path = Path(path)
    if not yaml_path.exists():
        raise FileNotFoundError(f"YAML file does not exist: {yaml_path}")
    with yaml_path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    if not isinstance(data, dict):
        raise ValueError(f"YAML file must contain a mapping at top level: {yaml_path}")
    return data


def deep_merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    merged = deepcopy(base)
    for key, value in override.items():
        if key in merged and isinstance(merged[key], dict) and isinstance(value, dict):
            merged[key] = deep_merge(merged[key], value)
        else:
            merged[key] = deepcopy(value)
    return merged


def resolve_project_path(path: str | Path, project_root: str | Path) -> Path:
    candidate = Path(path)
    if candidate.is_absolute():
        return candidate
    return (Path(project_root) / candidate).resolve()


def display_path(path: Path, project_root: Path) -> str:
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.resolve().as_posix()


def _project_root_from_configfile(configfile: str | Path) -> Path:
    configfile_path = Path(configfile)
    if not configfile_path.is_absolute():
        configfile_path = Path.cwd() / configfile_path
    configfile_path = configfile_path.resolve()
    if configfile_path.parent.name == "config":
        return configfile_path.parent.parent
    if (
        configfile_path.parent.name == "runs"
        and configfile_path.parent.parent.name == "config"
    ):
        return configfile_path.parent.parent.parent
    return Path.cwd().resolve()


def _config_root_from_run_config(run_config_path: Path) -> Path:
    if run_config_path.parent.name == "runs":
        return run_config_path.parent.parent
    return run_config_path.parent


def resolve_config(configfile: str | Path) -> dict[str, Any]:
    """Self-contained v2 run/pointer/reference/tools config resolver."""
    project_root = _project_root_from_configfile(configfile)
    config_path = resolve_project_path(configfile, project_root)
    pointer_config = load_yaml(config_path)

    run_config_value = pointer_config.get("run_config")
    if run_config_value:
        run_config_path = resolve_project_path(str(run_config_value), project_root)
        run_config = load_yaml(run_config_path)
        cli_overrides = {k: v for k, v in pointer_config.items() if k != "run_config"}
        if cli_overrides:
            run_config = deep_merge(run_config, cli_overrides)
        config_root = config_path.parent
    elif pointer_config.get("schema_version") == 2 and pointer_config.get("route"):
        run_config_path = config_path
        run_config = deepcopy(pointer_config)
        config_root = _config_root_from_run_config(config_path)
    else:
        raise ValueError(
            f"{display_path(config_path, project_root)} must define a non-empty run_config "
            "(initialize one with: python config/bin/cleanflow.py init-run ...)"
        )

    if run_config.get("schema_version") != 2:
        raise ValueError(
            f"Run config must use schema_version: 2: {display_path(run_config_path, project_root)}"
        )

    reference_value = run_config.get("reference")
    if not isinstance(reference_value, str) or not reference_value:
        raise ValueError("Run config must define reference as a YAML file path")
    reference_path = resolve_project_path(reference_value, project_root)
    ref_doc = load_yaml(reference_path)
    reference = ref_doc.get("reference")
    if not isinstance(reference, dict):
        raise ValueError(
            f"Reference file must contain a top-level 'reference' mapping: {reference_path}"
        )

    tools_dir = config_root / "tools"
    tools: dict[str, dict[str, Any]] = {}
    tool_files: dict[str, str] = {}
    if tools_dir.exists():
        for tool_path in sorted(tools_dir.glob("*.yaml")):
            profile = load_yaml(tool_path)
            tool_name = str(profile.get("tool") or tool_path.stem)
            if tool_name in tools:
                raise ValueError(f"Duplicate tool profile for '{tool_name}'")
            tools[tool_name] = profile
            tool_files[tool_name] = display_path(tool_path.resolve(), project_root)

    resolved = deepcopy(run_config)
    resolved["reference"] = reference
    resolved["tools"] = tools
    resolved["_cleanflow"] = {
        "project_root": project_root.as_posix(),
        "config_root": display_path(config_root.resolve(), project_root),
        "configfile": display_path(config_path, project_root),
        "run_config": display_path(run_config_path, project_root),
        "reference_file": display_path(reference_path, project_root),
        "tool_files": dict(sorted(tool_files.items())),
    }
    return resolved


def _mod(config: Mapping[str, Any], name: str) -> dict[str, Any]:
    val = (config.get("modules") or {}).get(name, {})
    return val if isinstance(val, dict) else {}


def module_enabled(config: Mapping[str, Any], name: str) -> bool:
    return bool(_mod(config, name).get("enabled", False))


def _module_tri_state(
    config: Mapping[str, Any], name: str, default: str = "false"
) -> str:
    mod = (config.get("modules") or {}).get(name)
    if not isinstance(mod, Mapping) or "enabled" not in mod:
        return default
    val = mod.get("enabled")
    if isinstance(val, bool):
        return "true" if val else "false"
    if val is None:
        return "false"
    s = str(val).strip().lower()
    if s in {"true", "yes", "1", "on"}:
        return "true"
    if s in {"false", "no", "0", "off", ""}:
        return "false"
    if s == "auto":
        return "auto"
    return s


def _jcc_evaluation_active(config: Mapping[str, Any], has_short_rna: bool) -> bool:
    st = _module_tri_state(config, "jcc_evaluation", default="false")
    return st == "true" or (st == "auto" and has_short_rna)


def _quantification_active(config: Mapping[str, Any], has_short_rna: bool) -> bool:
    if _jcc_evaluation_active(config, has_short_rna):
        return True
    st = _module_tri_state(config, "quantification", default="false")
    return st == "true" or (st == "auto" and has_short_rna)


def _resolve_ref_path(config: Mapping[str, Any], value: str | None) -> Path | None:
    raw = (value or "").strip() if isinstance(value, str) else ""
    if not raw:
        return None
    p = Path(raw)
    if p.is_absolute():
        return p
    root = Path((config.get("_cleanflow") or {}).get("project_root") or Path.cwd())
    return (root / p).resolve()


def _configured_index(config: Mapping[str, Any], aligner: str) -> str:
    ref = config.get("reference") or {}
    indexes = ref.get("indexes") if isinstance(ref.get("indexes"), dict) else {}
    raw = indexes.get(aligner)
    if raw is None or str(raw).strip() == "":
        raw = ref.get(f"{aligner}_index")
    p = _resolve_ref_path(config, str(raw) if raw is not None else None)
    return p.as_posix().rstrip("/") if p is not None else ""


def _effective_trimming_config(config: Mapping[str, Any]) -> dict[str, Any]:
    modules = config.get("modules") or {}
    if isinstance(modules.get("trimming"), Mapping):
        trim_cfg = dict(modules["trimming"])
        adapters = (
            dict(trim_cfg.get("adapters") or {})
            if isinstance(trim_cfg.get("adapters"), Mapping)
            else {}
        )
        if str(adapters.get("mode", "")).strip().lower() == "explicit":
            adapters["mode"] = "sequences"
        trim_cfg.setdefault("enabled", True)
        trim_cfg.setdefault("tool", "fastp")
        if adapters:
            trim_cfg["adapters"] = adapters
        return trim_cfg

    aln = _mod(config, "alignment")
    adapters = (
        dict(aln.get("adapters") or {})
        if isinstance(aln.get("adapters"), Mapping)
        else {"mode": "auto"}
    )
    if str(adapters.get("mode", "")).strip().lower() == "explicit":
        adapters["mode"] = "sequences"
    return {
        "enabled": bool(aln.get("trim_short_reads", True)),
        "tool": "fastp",
        "adapters": adapters,
    }


def _normalize_strandedness(raw: str) -> str:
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
        for col in (
            "bam",
            "pacbio_bam",
            "pacbio_stage",
            "layout",
            "fastq_1",
            "fastq_2",
            "sra_id",
            "sra_layout",
            "sj_tab",
            "pair_group",
            "long_read_preset",
        ):
            cleaned.setdefault(col, "")
        cleaned["raw_pacbio_stage"] = cleaned.get("pacbio_stage", "")
        cleaned["pacbio_stage"] = cleaned.get("pacbio_stage", "").strip().lower()
        cleaned["raw_sra_layout"] = cleaned.get("sra_layout", "")
        cleaned["sra_layout"] = cleaned.get("sra_layout", "").strip().lower()
        cleaned["raw_layout"] = cleaned.get("layout", "")
        cleaned["layout"] = cleaned.get("layout", "").strip().lower()
        cleaned["raw_strandedness"] = cleaned.get("strandedness", "")
        cleaned["strandedness"] = _normalize_strandedness(
            cleaned.get("strandedness", "auto")
        )
        for path_col in ("bam", "pacbio_bam", "fastq_1", "fastq_2", "sj_tab"):
            cleaned[f"resolved_{path_col}"] = _resolve_opt_path(
                cleaned.get(path_col, ""), root
            )
        uses_pb = bool(cleaned["resolved_pacbio_bam"]) or (
            bool(cleaned.get("sra_id", "").strip())
            and bool(cleaned["pacbio_stage"])
            and not bool(cleaned["resolved_bam"])
            and not bool(cleaned["resolved_fastq_1"])
        )
        cleaned["uses_isoseq_preprocess"] = "1" if uses_pb else ""
        if uses_pb and cleaned["strandedness"] in {"", "auto"}:
            cleaned["strandedness"] = "forward"
        rows.append(cleaned)
    return rows, fields


def _unit_key(row: dict[str, str]) -> str:
    return f"{row['sample_id']}__{row.get('unit_id') or 'unit1'}"


def _units_by_sample(rows: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        sid = row.get("sample_id", "").strip()
        if sid:
            grouped[sid].append(row)
    return dict(grouped)


def _unique_sample_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    seen: set[str] = set()
    out: list[dict[str, str]] = []
    for row in rows:
        sid = row.get("sample_id", "").strip()
        if not sid or sid in seen:
            continue
        seen.add(sid)
        out.append(row)
    return out


def _sample_ids(rows: list[dict[str, str]]) -> list[str]:
    return [r["sample_id"] for r in _unique_sample_rows(rows)]


def _sample_metadata(rows: list[dict[str, str]], sample: str, key: str) -> str:
    values = {row.get(key, "") for row in _units_by_sample(rows)[sample]}
    if len(values) != 1:
        raise ValueError(f"Sample {sample} has inconsistent {key}: {sorted(values)}")
    return values.pop()


def _sample_has_bam(row: dict[str, str]) -> bool:
    return bool(row.get("resolved_bam", "").strip())


def _row_has_pacbio_bam(row: dict[str, str]) -> bool:
    return (not _sample_has_bam(row)) and bool(row.get("resolved_pacbio_bam", "").strip())


def _row_has_pacbio_sra(row: dict[str, str]) -> bool:
    return (
        (not _sample_has_bam(row))
        and (not _row_has_pacbio_bam(row))
        and (not bool(row.get("resolved_fastq_1", "").strip()))
        and bool(row.get("sra_id", "").strip())
        and bool(row.get("pacbio_stage", "").strip())
    )


def _row_needs_isoseq_preprocess(row: dict[str, str]) -> bool:
    return _row_has_pacbio_bam(row) or _row_has_pacbio_sra(row)


def _has_isoseq_preprocess_samples(rows: list[dict[str, str]]) -> bool:
    return any(_row_needs_isoseq_preprocess(r) for r in rows)


def _isoseq_preprocess_units(rows: list[dict[str, str]]) -> list[str]:
    return [_unit_key(r) for r in rows if _row_needs_isoseq_preprocess(r)]


def _row_has_fastq(row: dict[str, str]) -> bool:
    return (
        (not _sample_has_bam(row))
        and (not _row_has_pacbio_bam(row))
        and bool(row.get("resolved_fastq_1", "").strip())
    )


def _row_has_sra(row: dict[str, str]) -> bool:
    return (
        (not _sample_has_bam(row))
        and (not _row_has_pacbio_bam(row))
        and (not bool(row.get("resolved_fastq_1", "").strip()))
        and bool(row.get("sra_id", "").strip())
        and (not bool(row.get("pacbio_stage", "").strip()))
    )


def _has_sra_samples(rows: list[dict[str, str]]) -> bool:
    return any(_row_has_sra(row) for row in rows)


def _sra_units(rows: list[dict[str, str]]) -> list[str]:
    return [_unit_key(row) for row in rows if _row_has_sra(row)]


def _sample_needs_alignment(row: dict[str, str]) -> bool:
    return _row_has_fastq(row) or _row_has_sra(row) or _row_needs_isoseq_preprocess(row)


def _row_is_paired(row: dict[str, str]) -> bool:
    if row.get("resolved_fastq_1", "").strip():
        return bool(row.get("resolved_fastq_2", "").strip())
    if _sample_has_bam(row):
        return row.get("layout", "").strip().lower() == "paired"
    return row.get("sra_layout", "").strip().lower() == "paired"


def _sample_layout(rows: list[dict[str, str]], sample: str) -> str:
    layouts = {
        "paired" if _row_is_paired(row) else "single"
        for row in _units_by_sample(rows)[sample]
    }
    if len(layouts) != 1:
        raise ValueError(f"Sample {sample} mixes paired-end and single-end units")
    return layouts.pop()


def _sample_has_quant_reads(rows: list[dict[str, str]], sample: str) -> bool:
    u_rows = _units_by_sample(rows).get(sample, [])
    return bool(u_rows) and all(
        bool(r.get("resolved_fastq_1", "").strip()) or bool(r.get("sra_id", "").strip())
        for r in u_rows
    )


def _short_rna_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [r for r in _unique_sample_rows(rows) if r.get("assay_role") == "short_rna"]


def _long_rna_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [r for r in _unique_sample_rows(rows) if r.get("assay_role") == "long_rna"]


def _prealigned_bam_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [r for r in _unique_sample_rows(rows) if _sample_has_bam(r)]


def _short_align_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        r
        for r in _unique_sample_rows(rows)
        if _sample_needs_alignment(r) and r.get("assay_role") in SHORT_ALIGN_ROLES
    ]


def _long_align_samples(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        r
        for r in _unique_sample_rows(rows)
        if _sample_needs_alignment(r) and r.get("assay_role") == "long_rna"
    ]


def plan_stringtie_units(
    config: Mapping[str, Any], rows: list[dict[str, str]]
) -> list[dict[str, str]]:
    asm = _mod(config, "assembly")
    if not asm.get("enabled", False):
        return []
    mode = str(asm.get("mode", "auto")).strip().lower()
    sr_list = _short_rna_samples(rows)
    lr_list = _long_rna_samples(rows)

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


def required_tools(config: Mapping[str, Any], samples: list[dict[str, str]]) -> list[str]:
    tools = {"samtools"}
    trim_cfg = _effective_trimming_config(config)
    trim_on = bool(trim_cfg.get("enabled", True))
    t_tool = str(trim_cfg.get("tool") or "fastp").strip().lower()
    sr_rows = _short_rna_samples(samples)
    q_active = _quantification_active(config, bool(sr_rows))

    if _has_sra_samples(samples):
        tools.add("sra_tools")
    if _short_align_samples(samples):
        tools.add("star")
        if trim_on and t_tool:
            tools.add(t_tool)
    elif (
        q_active
        and str(_mod(config, "quantification").get("engine", "salmon_bam")).lower()
        in {"salmon_fastq", "kallisto"}
        and trim_on
        and any(_sample_needs_alignment(r) for r in sr_rows)
    ):
        if t_tool:
            tools.add(t_tool)
    if _long_align_samples(samples):
        tools.add("minimap2")
    if _has_isoseq_preprocess_samples(samples):
        tools.add("isoseq")
    if module_enabled(config, "assembly") or config.get("route") in {
        "augment_reference",
        "prune_then_augment",
    }:
        tools.add("stringtie")
    if q_active:
        eng = str(_mod(config, "quantification").get("engine", "salmon_bam")).lower()
        if eng in {"salmon_bam", "salmon_fastq"}:
            tools.add("salmon")
        elif eng == "kallisto":
            tools.add("kallisto")
    cds_mod = _mod(config, "cds_calling")
    if config.get("route") != "trim_reference" and bool(cds_mod.get("enabled", True)):
        cds_eng = str(cds_mod.get("engine", "native") or "native").strip().lower()
        if cds_eng in {"orfanage", "orfanage_then_td2"}:
            tools.add("orfanage")
        if cds_eng in {"td2", "orfanage_then_td2"}:
            tools.add("td2")
    return sorted(tools)


def _validate_tool_extras(config: Mapping[str, Any], errors: list[str]) -> None:
    active_tools = config.get("tools") or {}
    for tool_name, profile in sorted(active_tools.items()):
        if tool_name not in MULTI_STAGE_TOOL_SECTIONS or not isinstance(profile, dict):
            continue
        allowed = MULTI_STAGE_TOOL_SECTIONS[tool_name]
        extra = profile.get("extra")
        if extra in (None, ""):
            continue
        if not isinstance(extra, dict):
            if str(extra).strip():
                errors.append(
                    f"tools/{tool_name}.yaml extra must be a stage mapping "
                    f"({', '.join(sorted(allowed))}), not a nonempty scalar"
                )
            continue
        unknown = sorted(set(extra).difference(allowed))
        if unknown:
            errors.append(
                f"tools/{tool_name}.yaml extra has unknown stage(s): "
                + ", ".join(unknown)
                + f" (allowed: {', '.join(sorted(allowed))})"
            )


def _validate_trimming_and_adapters(
    config: Mapping[str, Any],
    samples: list[dict[str, str]],
    errors: list[str],
    warnings: list[str],
) -> None:
    has_explicit_trimming = isinstance((config.get("modules") or {}).get("trimming"), dict)
    trimming = _effective_trimming_config(config)
    if not bool(trimming.get("enabled", True)):
        return

    short_fq_units = [
        r
        for r in samples
        if _sample_needs_alignment(r) and r.get("assay_role") in SHORT_ALIGN_ROLES
    ]
    if not short_fq_units and not has_explicit_trimming:
        return

    tool = str(trimming.get("tool") or "").strip().lower()
    if tool not in ALLOWED_TRIMMING_TOOLS:
        errors.append(
            f"Unsupported modules.trimming.tool: '{tool}' (expected one of {sorted(ALLOWED_TRIMMING_TOOLS)})"
        )
        return

    tool_params = (((config.get("tools") or {}).get(tool) or {}).get("params") or {})
    if not isinstance(tool_params, dict):
        tool_params = {}
    mod_params = trimming.get("params") if isinstance(trimming.get("params"), dict) else {}
    effective_params = {**tool_params, **mod_params}
    poly_a = bool(effective_params.get("poly_a", False))
    if poly_a and tool != "cutadapt":
        errors.append(
            "modules.trimming.params.poly_a is supported only when modules.trimming.tool is cutadapt"
        )

    adapters = trimming.get("adapters") if isinstance(trimming.get("adapters"), dict) else {}
    raw_mode = str(adapters.get("mode", "auto") or "auto").strip().lower()
    if raw_mode not in ALLOWED_ADAPTER_MODES:
        errors.append("modules.trimming.adapters.mode must be auto, sequences, or none")
    else:
        mode = "sequences" if raw_mode == "explicit" else raw_mode
        if mode == "auto" and tool != "fastp":
            errors.append(
                "Adapter auto-detection is supported only when modules.trimming.tool is fastp"
            )
        elif mode == "sequences" and short_fq_units:
            needs_r2 = any(_row_is_paired(r) for r in short_fq_units)
            if not str(adapters.get("read1") or "").strip():
                errors.append(
                    "Adapter mode sequences requires modules.trimming.adapters.read1"
                )
            if needs_r2 and not str(adapters.get("read2") or "").strip():
                errors.append(
                    "Paired-end adapter mode sequences requires modules.trimming.adapters.read2"
                )
        elif mode == "none" and not poly_a and short_fq_units:
            warnings.append(
                "Trimming is enabled without adapter removal (adapters.mode: none)"
            )

    conflicts = sorted(ADAPTER_TOOL_KEYS.get(tool, set()).intersection(tool_params))
    if conflicts:
        errors.append(
            f"Adapter settings belong in modules.trimming.adapters; remove from tools/{tool}.yaml: "
            + ", ".join(conflicts)
        )


def validate_resolved_config(
    config: Mapping[str, Any],
    samples: list[dict[str, str]],
    sample_fields: list[str] | None = None,
) -> tuple[list[str], list[str]]:
    """Self-contained contextual validation across run, reference, tool, and sample files."""
    errors: list[str] = []
    warnings: list[str] = []

    if config.get("schema_version") != 2:
        errors.append("Run config must set schema_version: 2")

    route = str(config.get("route") or "").strip()
    if route not in ALLOWED_ROUTES:
        errors.append(
            f"Unsupported route '{route}' (expected one of {sorted(ALLOWED_ROUTES)})"
        )
        return errors, warnings

    if not config.get("results_dir"):
        errors.append("Run config must define results_dir")

    req_cols = {"sample_id", "condition", "assay_role", "strandedness"}
    if sample_fields is not None:
        field_set = set(sample_fields)
        if not req_cols.issubset(field_set):
            missing_cols = sorted(req_cols - field_set)
            errors.append(
                f"Samples TSV is missing required column(s): {', '.join(missing_cols)}"
            )
        if not ({"bam", "pacbio_bam", "fastq_1", "sra_id"} & field_set):
            errors.append(
                "Samples TSV must include at least one input column ('bam', 'pacbio_bam', 'fastq_1', and/or 'sra_id')"
            )

    if not samples:
        errors.append("Samples TSV must contain at least one sample row")

    has_unit_col = sample_fields is None or ("unit_id" in set(sample_fields))
    seen_units: set[str] = set()
    seen_ids_without_unit_col: set[str] = set()

    for idx, row in enumerate(samples, 1):
        sid = row.get("sample_id", "").strip()
        if not sid:
            errors.append(f"Row {idx} in samples TSV has an empty sample_id")
            continue

        ukey = _unit_key(row)
        if not has_unit_col:
            if sid in seen_ids_without_unit_col:
                errors.append(
                    f"Duplicate sample_id '{sid}' in samples TSV (add a 'unit_id' column to group multi-lane/multi-run units)"
                )
            seen_ids_without_unit_col.add(sid)
        elif ukey in seen_units:
            errors.append(f"Duplicate sample/unit combination '{ukey}' in samples TSV")
        seen_units.add(ukey)

        if not row.get("condition", "").strip():
            errors.append(f"Sample '{sid}' must specify a non-empty condition")

        role = row.get("assay_role", "").strip()
        if role not in ALLOWED_ROLES:
            errors.append(
                f"Sample '{sid}' has invalid assay_role '{role}' "
                f"(expected one of {sorted(ALLOWED_ROLES)})"
            )

        strand = row.get("strandedness", "").strip()
        if strand not in ALLOWED_STRANDS:
            errors.append(
                f"Sample '{sid}' has invalid strandedness '{row.get('raw_strandedness', strand)}' "
                "(expected reverse, forward, unstranded, or auto)"
            )

        bam_p = row.get("resolved_bam", "")
        pb_bam_p = row.get("resolved_pacbio_bam", "")
        raw_pb_stage = row.get("raw_pacbio_stage", "").strip()
        pb_stage = row.get("pacbio_stage", "").strip()
        fq1_p = row.get("resolved_fastq_1", "")
        fq2_p = row.get("resolved_fastq_2", "")
        sra = row.get("sra_id", "").strip()
        raw_sra_layout = row.get("raw_sra_layout", "").strip()
        sra_layout = row.get("sra_layout", "").strip()
        raw_layout = row.get("raw_layout", "").strip()
        bam_layout = row.get("layout", "").strip()

        if raw_sra_layout and sra_layout not in {"single", "paired"}:
            errors.append(
                f"Sample '{sid}' has invalid sra_layout '{raw_sra_layout}' (expected single or paired)"
            )
        if raw_layout and bam_layout not in {"single", "paired"}:
            errors.append(
                f"Sample '{sid}' has invalid layout '{raw_layout}' (expected single or paired)"
            )
        if raw_pb_stage and pb_stage not in ALLOWED_PACBIO_STAGES:
            errors.append(
                f"Sample '{sid}' has invalid pacbio_stage '{raw_pb_stage}' "
                f"(expected one of {sorted(ALLOWED_PACBIO_STAGES)})"
            )

        if not bam_p and not pb_bam_p and not fq1_p and not sra:
            errors.append(
                f"Sample '{sid}' must provide a 'bam' path, a 'pacbio_bam' path, a 'fastq_1' path, or an 'sra_id'"
            )

        if pb_bam_p:
            if role != "long_rna":
                errors.append(
                    f"Sample '{sid}' sets pacbio_bam, which is valid only for assay_role='long_rna' (got '{role}')"
                )
            if bam_p or fq1_p or fq2_p or sra:
                errors.append(
                    f"Sample '{sid}' cannot combine 'pacbio_bam' with 'bam', 'fastq_1', 'fastq_2', or 'sra_id' on the same row"
                )
            if not Path(pb_bam_p).exists():
                warnings.append(
                    f"PacBio BAM path for sample '{sid}' does not exist yet: {row.get('pacbio_bam')}"
                )
            else:
                pb_info = _inspect_bam_n_ref(pb_bam_p)
                if pb_info.get("is_bam") and int(pb_info.get("n_ref", 0)) > 0:
                    errors.append(
                        f"Sample '{sid}' supplied an aligned genome BAM ({pb_info['n_ref']} @SQ reference contigs) "
                        f"in column 'pacbio_bam': {row.get('pacbio_bam')}. Move pre-aligned genome BAMs to column 'bam'."
                    )

        if raw_pb_stage and not pb_bam_p:
            if role != "long_rna":
                errors.append(
                    f"Sample '{sid}' sets pacbio_stage='{raw_pb_stage}', which is valid only for assay_role='long_rna'"
                )
            if bam_p:
                errors.append(
                    f"Sample '{sid}' cannot combine 'pacbio_stage' with pre-aligned genome 'bam' (use 'pacbio_bam' for unaligned PacBio BAMs)"
                )
            elif fq1_p:
                errors.append(
                    f"Sample '{sid}' cannot combine 'pacbio_stage' with 'fastq_1'; PacBio ccs/lima/isoseq refine require BAM metadata/tags "
                    "(use 'pacbio_bam' for unaligned PacBio BAMs, or leave 'pacbio_stage' blank to align pre-refined FASTQs directly)"
                )
            elif sra and pb_stage == "auto":
                errors.append(
                    f"Sample '{sid}' sets sra_id='{sra}' with pacbio_stage='auto'; specify an explicit pacbio_stage "
                    f"({sorted(EXPLICIT_PACBIO_STAGES)}) so Snakemake can plan the static DAG before download"
                )

        if bam_p:
            if not Path(bam_p).exists():
                warnings.append(
                    f"BAM path for sample '{sid}' does not exist yet: {row.get('bam')}"
                )
            else:
                b_info = _inspect_bam_n_ref(bam_p)
                if b_info.get("is_bam") and int(b_info.get("n_ref", 0)) == 0:
                    errors.append(
                        f"Sample '{sid}' supplied an unaligned BAM (0 @SQ reference contigs) in column 'bam': {row.get('bam')}. "
                        "Pre-aligned genome BAMs belong in 'bam'; move unaligned PacBio movie BAMs (subreads/HiFi/FLNC) to column 'pacbio_bam'."
                    )
        if _row_has_fastq(row):
            if not Path(fq1_p).exists():
                warnings.append(
                    f"FASTQ R1 path for sample '{sid}' does not exist yet: {row.get('fastq_1')}"
                )
            if fq2_p:
                if role == "long_rna":
                    errors.append(
                        f"Long-read sample '{sid}' ('long_rna') cannot specify paired-end fastq_2"
                    )
                elif not Path(fq2_p).exists():
                    warnings.append(
                        f"FASTQ R2 path for sample '{sid}' does not exist yet: {row.get('fastq_2')}"
                    )
        elif _row_has_sra(row) or _row_has_pacbio_sra(row):
            if role == "long_rna" and sra_layout == "paired":
                errors.append(
                    f"Long-read SRA sample '{sid}' ('long_rna') cannot use sra_layout='paired'"
                )

        lr_preset = row.get("long_read_preset", "").strip().lower()
        if lr_preset and lr_preset not in ALLOWED_LR_PRESETS:
            errors.append(
                f"Sample '{sid}' has invalid long_read_preset '{row.get('long_read_preset')}' "
                f"(expected one of {sorted(ALLOWED_LR_PRESETS)})"
            )

    by_sample = _units_by_sample(samples)
    for sid in _sample_ids(samples):
        u_rows = by_sample[sid]
        if len(u_rows) > 1:
            for meta_key in ("condition", "assay_role", "strandedness", "pair_group"):
                try:
                    _sample_metadata(samples, sid, meta_key)
                except ValueError as exc:
                    errors.append(str(exc))
            if any(_sample_has_bam(r) for r in u_rows):
                errors.append(
                    f"Multi-unit sample '{sid}' cannot supply pre-aligned 'bam' rows across multiple units; "
                    "use one BAM row per sample_id or align multi-unit FASTQ/SRA inputs"
                )
            else:
                try:
                    _sample_layout(samples, sid)
                except ValueError as exc:
                    errors.append(str(exc))

    sr_rows = _short_rna_samples(samples)
    lr_rows = _long_rna_samples(samples)
    has_sr = bool(sr_rows)

    q_state = _module_tri_state(config, "quantification", default="false")
    j_state = _module_tri_state(config, "jcc_evaluation", default="false")
    if q_state not in {"true", "false", "auto"}:
        errors.append(
            f"modules.quantification.enabled must be auto, true, or false (got '{_mod(config, 'quantification').get('enabled')}')"
        )
    if j_state not in {"true", "false", "auto"}:
        errors.append(
            f"modules.jcc_evaluation.enabled must be auto, true, or false (got '{_mod(config, 'jcc_evaluation').get('enabled')}')"
        )

    if (q_state == "true" or j_state == "true") and not sr_rows:
        errors.append(
            "At least one 'short_rna' sample is required when quantification or jcc_evaluation is enabled"
        )
    if _jcc_evaluation_active(config, has_sr) and q_state == "false":
        errors.append(
            "modules.jcc_evaluation requires modules.quantification.enabled to be true or auto"
        )

    if _quantification_active(config, has_sr):
        q_eng = str(_mod(config, "quantification").get("engine", "salmon_bam")).lower()
        if q_eng not in ALLOWED_QUANT_ENGINES:
            errors.append(
                f"quantification.engine must be one of {sorted(ALLOWED_QUANT_ENGINES)}, got '{q_eng}'"
            )
        elif q_eng in {"salmon_fastq", "kallisto"}:
            for sr in sr_rows:
                if not _sample_has_quant_reads(samples, sr["sample_id"]):
                    errors.append(
                        f"short_rna sample '{sr['sample_id']}' requires fastq_1 or sra_id when quantification.engine is '{q_eng}'"
                    )

    if route in {"prune_reference", "prune_then_augment"} and not module_enabled(
        config, "pruning"
    ):
        errors.append(f"Route '{route}' requires modules.pruning.enabled: true")

    if route == "trim_reference":
        tt_state = _module_tri_state(config, "terminal_trimming", default="true")
        if tt_state != "true":
            errors.append(
                "Route 'trim_reference' requires modules.terminal_trimming.enabled: true"
            )
        if module_enabled(config, "assembly"):
            errors.append(
                "Route 'trim_reference' preserves fixed reference transcripts 1-to-1 and cannot enable modules.assembly"
            )
        if samples and not sr_rows and not lr_rows and not module_enabled(config, "end_calling"):
            errors.append(
                "Route 'trim_reference' with only end_5p/end_3p samples requires modules.end_calling.enabled: true"
            )

    tt_cfg = _mod(config, "terminal_trimming")
    if tt_cfg and bool(tt_cfg.get("enabled", True)):
        tt_ends = str(tt_cfg.get("ends", "auto") or "auto").strip().lower()
        if tt_ends not in ALLOWED_TERMINAL_TRIM_ENDS:
            errors.append(
                f"terminal_trimming.ends must be one of {sorted(ALLOWED_TERMINAL_TRIM_ENDS)}, got '{tt_ends}'"
            )
        if "allow_extension" in tt_cfg and not isinstance(
            tt_cfg.get("allow_extension"), bool
        ):
            errors.append("terminal_trimming.allow_extension must be true or false")
        try:
            if int(tt_cfg.get("min_trim_bp", 75)) < 1:
                errors.append("terminal_trimming.min_trim_bp must be >= 1")
        except (TypeError, ValueError):
            errors.append("terminal_trimming.min_trim_bp must be an integer >= 1")
        for depth_key, def_d in (
            ("min_proximal_sr_depth", 20.0),
            ("min_proximal_lr_depth", 10.0),
        ):
            try:
                if float(tt_cfg.get(depth_key, def_d)) <= 0.0:
                    errors.append(f"terminal_trimming.{depth_key} must be > 0")
            except (TypeError, ValueError):
                errors.append(f"terminal_trimming.{depth_key} must be a positive number")
        try:
            u_val = float(tt_cfg.get("min_distal_peak_usage", 0.15))
            if not (0.0 < u_val <= 1.0):
                errors.append(
                    "terminal_trimming.min_distal_peak_usage must be in (0.0, 1.0]"
                )
        except (TypeError, ValueError):
            errors.append(
                "terminal_trimming.min_distal_peak_usage must be a float in (0.0, 1.0]"
            )

    if module_enabled(config, "pruning"):
        unexp = str(
            _mod(config, "pruning").get("unexpressed_genes", "keep_canonical")
        ).lower()
        if unexp not in ALLOWED_UNEXPRESSED_POLICIES:
            errors.append(
                f"pruning.unexpressed_genes must be one of {sorted(ALLOWED_UNEXPRESSED_POLICIES)}, got '{unexp}'"
            )

    if route in {"augment_reference", "prune_then_augment"}:
        if not module_enabled(config, "assembly"):
            errors.append(
                f"Route '{route}' requires modules.assembly.enabled: true"
            )
        else:
            asm = _mod(config, "assembly")
            mode = str(asm.get("mode", "auto")).lower()
            if mode not in ALLOWED_ASSEMBLY_MODES:
                errors.append(
                    f"assembly.mode must be one of {sorted(ALLOWED_ASSEMBLY_MODES)}, got '{mode}'"
                )
            elif mode == "long_only" and not lr_rows:
                errors.append("assembly.mode: long_only requires at least one 'long_rna' sample")
            elif mode == "two_stage_lr_then_sr" and (not lr_rows or not sr_rows):
                errors.append(
                    "assembly.mode: two_stage_lr_then_sr requires both 'long_rna' and 'short_rna' samples"
                )
            units = plan_stringtie_units(config, samples)
            if not units:
                errors.append("No eligible StringTie assembly units could be planned from samples TSV")

            merger = asm.get("merger") if isinstance(asm.get("merger"), dict) else {}
            m_eng = str(merger.get("engine", "native")).lower()
            if m_eng not in ALLOWED_MERGER_ENGINES:
                errors.append(
                    f"assembly.merger.engine must be one of {sorted(ALLOWED_MERGER_ENGINES)}, got '{m_eng}'"
                )

    jcc_cfg = _mod(config, "jcc_evaluation")
    if "score_pruned_stage" in jcc_cfg and not isinstance(
        jcc_cfg.get("score_pruned_stage"), bool
    ):
        errors.append("jcc_evaluation.score_pruned_stage must be true or false")

    aln_cfg = _mod(config, "alignment")
    if aln_cfg:
        s_aln = str(aln_cfg.get("short_aligner", "star")).lower()
        if s_aln not in ALLOWED_SHORT_ALIGNERS:
            errors.append(
                f"alignment.short_aligner must be one of {sorted(ALLOWED_SHORT_ALIGNERS)}, got '{s_aln}'"
            )
        l_aln = str(aln_cfg.get("long_aligner", "minimap2")).lower()
        if l_aln not in ALLOWED_LONG_ALIGNERS:
            errors.append(
                f"alignment.long_aligner must be one of {sorted(ALLOWED_LONG_ALIGNERS)}, got '{l_aln}'"
            )
        lr_p = str(aln_cfg.get("long_read_preset", "auto")).lower()
        if lr_p not in ALLOWED_LR_PRESETS:
            errors.append(
                f"alignment.long_read_preset must be one of {sorted(ALLOWED_LR_PRESETS)}, got '{lr_p}'"
            )
        sg_src = str(aln_cfg.get("splice_guide_source", "auto") or "auto").strip().lower()
        if sg_src not in ALLOWED_SPLICE_GUIDE_SOURCES:
            errors.append(
                f"alignment.splice_guide_source must be one of {sorted(ALLOWED_SPLICE_GUIDE_SOURCES)}, got '{sg_src}'"
            )
        elif (
            sg_src == "catalog_gtf"
            and bool(aln_cfg.get("use_splice_guide", True))
            and not (config.get("reference") or {}).get("catalog_gtf")
        ):
            errors.append(
                "alignment.splice_guide_source is 'catalog_gtf', but reference.catalog_gtf is not set"
            )

    _validate_tool_extras(config, errors)
    _validate_trimming_and_adapters(config, samples, errors, warnings)

    pb_units = [r for r in samples if _row_needs_isoseq_preprocess(r)]
    raw_iso_mod = (config.get("modules") or {}).get("isoseq_preprocess")
    iso_cfg = dict(raw_iso_mod) if isinstance(raw_iso_mod, Mapping) else {}
    raw_iso_en = iso_cfg.get("enabled", "auto")
    if not isinstance(raw_iso_en, bool) and str(raw_iso_en).strip().lower() not in {
        "auto",
        "true",
        "false",
        "yes",
        "no",
        "1",
        "0",
    }:
        errors.append(
            f"modules.isoseq_preprocess.enabled must be auto, true, or false (got '{raw_iso_en}')"
        )
    iso_disabled = (
        isinstance(raw_iso_mod, Mapping)
        and "enabled" in raw_iso_mod
        and (
            (isinstance(raw_iso_en, bool) and not raw_iso_en)
            or str(raw_iso_en).strip().lower() in {"false", "no", "0", "off"}
        )
    )
    if pb_units and iso_disabled:
        errors.append(
            "One or more samples require PacBio preprocessing ('pacbio_bam' or 'sra_id' + 'pacbio_stage'), "
            "but modules.isoseq_preprocess.enabled is set to false"
        )
    try:
        if int(iso_cfg.get("ccs_chunks", 8)) < 1:
            errors.append("modules.isoseq_preprocess.ccs_chunks must be >= 1")
    except (TypeError, ValueError):
        errors.append("modules.isoseq_preprocess.ccs_chunks must be an integer >= 1")
    try:
        rq_val = float(iso_cfg.get("ccs_min_rq", 0.99))
        if not (0.0 < rq_val <= 1.0):
            errors.append("modules.isoseq_preprocess.ccs_min_rq must be in (0.0, 1.0]")
    except (TypeError, ValueError):
        errors.append("modules.isoseq_preprocess.ccs_min_rq must be a float in (0.0, 1.0]")

    for fasta_key, presets in (
        ("primers_fasta", {"auto", "standard", "isoseq_standard", "isoseq_v2"}),
        ("kinnex_adapters_fasta", {"auto", "mas8", "mas16"}),
    ):
        raw_fa = str(iso_cfg.get(fasta_key, "auto") or "auto").strip()
        if raw_fa.lower() not in presets:
            fa_p = _resolve_ref_path(config, raw_fa)
            if fa_p is not None and not fa_p.exists():
                warnings.append(
                    f"Custom modules.isoseq_preprocess.{fasta_key} path does not exist yet: {raw_fa}"
                )

    if pb_units and sys.platform == "darwin":
        warnings.append(
            "PacBio preprocessing tools (pbccs, pbskera, lima, isoseq) on Bioconda are compiled for linux-64; "
            "macOS runs require Linux container execution (Docker/Apptainer) or a Linux host."
        )

    end_cfg = _mod(config, "end_calling")
    if end_cfg:
        lr_chem = str(end_cfg.get("long_read_chemistry", "auto") or "auto").strip().lower()
        if lr_chem not in ALLOWED_LR_CHEMISTRIES:
            errors.append(
                f"end_calling.long_read_chemistry must be one of {sorted(ALLOWED_LR_CHEMISTRIES)}, got '{lr_chem}'"
            )

    cds_cfg = _mod(config, "cds_calling")
    if cds_cfg and bool(cds_cfg.get("enabled", True)):
        c_eng = str(cds_cfg.get("engine", "native") or "native").strip().lower()
        if c_eng not in ALLOWED_CDS_ENGINES:
            errors.append(
                f"cds_calling.engine must be one of {sorted(ALLOWED_CDS_ENGINES)}, got '{c_eng}'"
            )

    ref = config.get("reference") or {}
    if not ref.get("fasta"):
        errors.append("reference.fasta is required")
    elif not (_resolve_ref_path(config, str(ref["fasta"])) or Path("")).exists():
        warnings.append(f"Reference FASTA path does not exist yet: {ref['fasta']}")

    if not ref.get("gtf"):
        errors.append("reference.gtf is required")
    elif not (_resolve_ref_path(config, str(ref["gtf"])) or Path("")).exists():
        warnings.append(f"Reference GTF path does not exist yet: {ref['gtf']}")

    if ref.get("catalog_gtf"):
        cat_p = _resolve_ref_path(config, str(ref["catalog_gtf"]))
        if cat_p is not None and not cat_p.exists():
            warnings.append(
                f"Optional catalog_gtf path does not exist yet: {ref['catalog_gtf']}"
            )

    if ref.get("star_index") and not (ref.get("indexes") or {}).get("star"):
        si_p = _configured_index(config, "star")
        if si_p and not Path(si_p).exists():
            warnings.append(
                f"Configured star_index directory does not exist yet (will be built if needed): {ref['star_index']}"
            )
    if ref.get("minimap2_index") and not (ref.get("indexes") or {}).get("minimap2"):
        mi_p = _configured_index(config, "minimap2")
        if mi_p and not Path(mi_p).exists():
            warnings.append(
                f"Configured minimap2_index file does not exist yet (will be built if needed): {ref['minimap2_index']}"
            )

    active_tools = config.get("tools") or {}
    missing_tools = [t for t in required_tools(config, samples) if t not in active_tools]
    if missing_tools:
        errors.append(
            "Missing tool configurations: "
            + ", ".join(missing_tools)
            + ". Add each with: python config/bin/cleanflow.py add-tool <tool>"
        )

    return errors, warnings


def catalog_manifest(catalog_root: Path | None = None) -> dict[str, Any]:
    cat = catalog_root or script_paths()[2]
    return load_yaml(cat / "manifest.yaml")


def route_entry(route: str, catalog_root: Path | None = None) -> dict[str, Any]:
    routes = catalog_manifest(catalog_root).get("routes", {})
    if route not in routes:
        raise ValueError(
            f"Unknown route '{route}'. Run: python config/bin/cleanflow.py list routes"
        )
    return routes[route]


def recipe_entry(
    route: str, recipe: str, catalog_root: Path | None = None
) -> dict[str, Any]:
    recipes = route_entry(route, catalog_root).get("recipes", {})
    if recipe not in recipes:
        raise ValueError(
            f"Unknown recipe '{recipe}' for route '{route}'. Run: "
            f"python config/bin/cleanflow.py list recipes --route {route}"
        )
    return recipes[recipe]


def render_template(text: str, replacements: dict[str, str]) -> str:
    for key, value in replacements.items():
        text = text.replace("{{" + key + "}}", value)
    return text


def materialize(
    source: Path,
    destination: Path,
    replacements: dict[str, str],
    overwrite: bool,
    skip_existing: bool,
) -> str:
    existed = destination.exists()
    if existed and not overwrite:
        if skip_existing:
            return f"skip   {destination}"
        raise FileExistsError(
            f"Refusing to overwrite existing file: {destination}. "
            "Use --skip-existing to keep it or --overwrite to replace it."
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        render_template(source.read_text(encoding="utf-8"), replacements),
        encoding="utf-8",
    )
    return f"{'update' if existed else 'create'} {destination}"


def write_active_pointer(config_root: Path, run_name: str) -> Path:
    pointer = config_root / "config.yaml"
    pointer.write_text(
        "# Active AnnotationCleaner run pointer.\n"
        "# Switch runs with: python config/bin/cleanflow.py activate-run <run-name>\n"
        f"run_config: config/runs/{run_name}.yaml\n",
        encoding="utf-8",
    )
    return pointer


def command_list(args: argparse.Namespace) -> int:
    if args.kind == "routes":
        for name, data in catalog_manifest().get("routes", {}).items():
            print(f"{name}\t{data.get('description', '')}")
        return 0
    if not args.route:
        raise ValueError("--route is required when listing recipes")
    for name, data in route_entry(args.route).get("recipes", {}).items():
        print(f"{name}\t{data.get('description', '')}")
    return 0


def command_init_run(args: argparse.Namespace) -> int:
    _, default_config_root, catalog_root = script_paths()
    config_root = (
        Path(args.config_dir).resolve() if args.config_dir else default_config_root
    )
    project_root = config_root.parent

    r_entry = route_entry(args.route, catalog_root)
    rec = recipe_entry(args.route, args.recipe, catalog_root)
    replacements = {
        "RUN_NAME": args.run_name,
        "GENOME": args.genome,
        "ROUTE": args.route,
        "RECIPE": args.recipe,
    }

    ref_source = catalog_root / "references" / f"{args.genome}.yaml"
    if not ref_source.exists():
        ref_source = catalog_root / "references" / "hg38.yaml"

    jobs: list[tuple[Path, Path, bool]] = [
        (
            catalog_root / rec["run_template"],
            config_root / "runs" / f"{args.run_name}.yaml",
            False,
        ),
        (
            catalog_root / rec["sample_template"],
            config_root / "samples" / f"{args.run_name}.tsv",
            False,
        ),
        (
            ref_source,
            config_root / "references" / f"{args.genome}.yaml",
            True,
        ),
    ]
    for tool_name in r_entry.get("toolbox", []):
        jobs.append(
            (
                catalog_root / "tools" / f"{tool_name}.yaml",
                config_root / "tools" / f"{tool_name}.yaml",
                True,
            )
        )

    missing_sources = [src for src, _, _ in jobs if not src.exists()]
    if missing_sources:
        raise FileNotFoundError(
            "Catalog files are missing: " + ", ".join(map(str, missing_sources))
        )
    conflicts = [
        dst for _, dst, is_shared in jobs if dst.exists() and not is_shared
    ]
    if conflicts and not (args.overwrite or args.skip_existing):
        raise FileExistsError(
            "Initialization would overwrite existing files:\n  "
            + "\n  ".join(display_path(p, project_root) for p in conflicts)
            + "\nUse --skip-existing to preserve them or --overwrite to replace them."
        )

    for src, dst, is_shared in jobs:
        status = materialize(
            src,
            dst,
            replacements,
            overwrite=args.overwrite,
            skip_existing=(args.skip_existing or is_shared),
        )
        print(f"{status[:6]} {display_path(dst, project_root)}")

    if not args.no_activate:
        ptr = write_active_pointer(config_root, args.run_name)
        print(f"active {display_path(ptr, project_root)} -> config/runs/{args.run_name}.yaml")

    print("\nEdit these files in order:")
    print(
        f"  1. config/samples/{args.run_name}.tsv - replace example samples and BAM, FASTQ, or SRA inputs"
    )
    print(
        f"  2. config/references/{args.genome}.yaml - set FASTA, reference GTF, optional catalog_gtf, and any ready index"
    )
    print(
        f"  3. config/runs/{args.run_name}.yaml - review modules, route settings, and resources"
    )
    print(
        "  4. Files in config/tools/ - adjust advanced tool behavior only when needed"
    )
    print("\nThen run:")
    print("  python config/bin/cleanflow.py explain")
    print("  python config/bin/cleanflow.py validate")
    print("  snakemake --configfile config/config.yaml --use-conda --cores 16")
    return 0


def command_add_tool(args: argparse.Namespace) -> int:
    _, default_config_root, catalog_root = script_paths()
    config_root = (
        Path(args.config_dir).resolve() if args.config_dir else default_config_root
    )
    project_root = config_root.parent
    source = catalog_root / "tools" / f"{args.tool}.yaml"
    if not source.exists():
        available = ", ".join(
            p.stem for p in sorted((catalog_root / "tools").glob("*.yaml"))
        )
        raise ValueError(f"Unknown catalog tool '{args.tool}'. Available: {available}")
    destination = config_root / "tools" / source.name
    status = materialize(
        source,
        destination,
        {},
        overwrite=args.overwrite,
        skip_existing=args.skip_existing,
    )
    print(f"{status[:6]} {display_path(destination, project_root)}")
    print(
        f"Review {display_path(destination, project_root)} before running the workflow."
    )
    return 0


def command_activate_run(args: argparse.Namespace) -> int:
    _, default_config_root, _ = script_paths()
    config_root = (
        Path(args.config_dir).resolve() if args.config_dir else default_config_root
    )
    project_root = config_root.parent
    run_file = config_root / "runs" / f"{args.run_name}.yaml"
    if not run_file.exists():
        raise FileNotFoundError(f"Run config does not exist: {run_file}")
    ptr = write_active_pointer(config_root, args.run_name)
    print(f"Activated {display_path(run_file, project_root)} in {display_path(ptr, project_root)}")
    return 0


def command_explain(args: argparse.Namespace) -> int:
    require_yaml()
    resolved = resolve_config(args.configfile)
    meta = resolved["_cleanflow"]
    project_root = Path(meta["project_root"])
    rows, _ = load_samples(resolved["samples"], project_root)

    if args.topic == "tool":
        if not args.name:
            raise ValueError("Specify a tool name: cleanflow.py explain tool <name>")
        tool_rel = meta["tool_files"].get(args.name)
        if not tool_rel:
            raise ValueError(
                f"Tool '{args.name}' is not present in {meta['config_root']}/tools/. "
                f"Add it with: python config/bin/cleanflow.py add-tool {args.name}"
            )
        tool_path = project_root / tool_rel
        print(f"# Tool file: {tool_rel}")
        print(tool_path.read_text(encoding="utf-8").rstrip())
        return 0

    if args.topic == "trimming" and "trimming" not in (resolved.get("modules") or {}):
        print(f"# Effective trimming settings (derived from {meta['run_config']}):")
        print(
            yaml.safe_dump(
                {"trimming": _effective_trimming_config(resolved)}, sort_keys=False
            ).rstrip()
        )
        return 0

    if args.topic == "isoseq_preprocess" and "isoseq_preprocess" not in (resolved.get("modules") or {}):
        default_iso = {
            "enabled": "auto",
            "ccs_chunks": 8,
            "ccs_min_rq": 0.99,
            "primers_fasta": "auto",
            "kinnex_adapters_fasta": "auto",
            "require_polya": True,
            "min_polya_length": 20,
        }
        print(f"# Effective isoseq_preprocess settings (derived from {meta['run_config']}):")
        print(yaml.safe_dump({"isoseq_preprocess": default_iso}, sort_keys=False).rstrip())
        return 0

    if args.topic and args.topic in (resolved.get("modules") or {}):
        print(f"# Module '{args.topic}' (defined in {meta['run_config']}):")
        print(
            yaml.safe_dump(
                {args.topic: resolved["modules"][args.topic]}, sort_keys=False
            ).rstrip()
        )
        return 0

    if args.topic == "reference":
        print(f"# Reference (defined in {meta['reference_file']}):")
        print(yaml.safe_dump({"reference": resolved["reference"]}, sort_keys=False).rstrip())
        return 0

    if args.topic:
        raise ValueError(
            f"Unknown explain topic '{args.topic}'. Expected a module name, 'reference', or 'tool <name>'."
        )

    has_sr_explain = bool(_short_rna_samples(rows))
    used_tools = required_tools(resolved, rows)
    inactive_tools = sorted(set(meta["tool_files"]) - set(used_tools))
    enabled_mods = [
        m
        for m in (resolved.get("modules") or {})
        if (m == "alignment")
        or (
            m == "isoseq_preprocess"
            and (
                str(_mod(resolved, m).get("enabled", "auto")).lower() == "true"
                or (
                    str(_mod(resolved, m).get("enabled", "auto")).lower() == "auto"
                    and _has_isoseq_preprocess_samples(rows)
                )
            )
        )
        or (m == "quantification" and _quantification_active(resolved, has_sr_explain))
        or (m == "jcc_evaluation" and _jcc_evaluation_active(resolved, has_sr_explain))
        or (
            m not in {"isoseq_preprocess", "quantification", "jcc_evaluation"}
            and module_enabled(resolved, m)
        )
    ]
    if "isoseq_preprocess" not in enabled_mods and _has_isoseq_preprocess_samples(rows):
        enabled_mods.insert(0, "isoseq_preprocess")
    n_samples = len(_sample_ids(rows))
    n_bam = len(_prealigned_bam_samples(rows))
    n_sr_fq = len(_short_align_samples(rows))
    n_lr_fq = len(_long_align_samples(rows))
    n_sra = len(_sra_units(rows))
    n_pb = len(_isoseq_preprocess_units(rows))
    fq_label = "FASTQ/SRA" if n_sra else "FASTQ"
    sra_note = f", {n_sra} SRA unit(s)" if n_sra else ""
    pb_note = f", {n_pb} PacBio preprocess unit(s)" if n_pb else ""

    print(f"Active pointer : {meta['configfile']}")
    print(f"Run config     : {meta['run_config']}")
    print(f"Route          : {resolved.get('route')}")
    print(
        f"Samples TSV    : {resolved.get('samples')} "
        f"({n_samples} samples / {len(rows)} unit rows: {n_bam} BAM, {n_sr_fq} short-read {fq_label}, {n_lr_fq} long-read {fq_label}{sra_note}{pb_note})"
    )
    print(f"Reference YAML : {meta['reference_file']}")
    print(f"Results dir    : {resolved.get('results_dir')}")
    print(f"Enabled modules: {', '.join(enabled_mods) if enabled_mods else '(none)'}")
    print(f"Active tools   : {', '.join(used_tools)}")
    if inactive_tools:
        print(f"Inactive tools : {', '.join(inactive_tools)}")
    if module_enabled(resolved, "assembly"):
        units = plan_stringtie_units(resolved, rows)
        summary = ", ".join(f"{u['unit_id']}({u['kind']})" for u in units)
        print(f"Assembly units : {summary}")
    return 0


def command_validate(args: argparse.Namespace) -> int:
    resolved = resolve_config(args.configfile)
    project_root = Path(resolved["_cleanflow"]["project_root"])
    rows, fields = load_samples(resolved["samples"], project_root)
    errors, warnings = validate_resolved_config(resolved, rows, sample_fields=fields)

    for w in warnings:
        print(f"WARNING: {w}")
    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1
    print(
        f"OK: Validated {resolved['_cleanflow']['run_config']} "
        f"(route={resolved['route']}, samples={len(rows)})"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cleanflow.py",
        description="Initialize, activate, explain, and validate AnnotationCleaner v2 configurations.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_list = sub.add_parser("list", help="List available cleaning routes or recipes.")
    p_list.add_argument("kind", choices=["routes", "recipes"])
    p_list.add_argument("--route", default=None, help="Route name when listing recipes.")

    p_init = sub.add_parser("init-run", help="Materialize editable files for a new run.")
    p_init.add_argument(
        "--route",
        required=True,
        help="Cleaning route (prune_reference, augment_reference, prune_then_augment, or trim_reference).",
    )
    p_init.add_argument("--recipe", required=True, help="Recipe name within the route.")
    p_init.add_argument("--genome", required=True, help="Reference genome slug (e.g. hg38).")
    p_init.add_argument("--run-name", required=True, help="Unique name for this run.")
    p_init.add_argument("--config-dir", default=None, help="Optional alternate config root directory.")
    init_mode = p_init.add_mutually_exclusive_group()
    init_mode.add_argument("--overwrite", action="store_true", help="Overwrite existing files.")
    init_mode.add_argument("--skip-existing", action="store_true", help="Keep existing run/sample files.")
    p_init.add_argument("--no-activate", action="store_true", help="Do not update config/config.yaml.")

    p_tool = sub.add_parser("add-tool", help="Materialize one catalog tool profile into config/tools/.")
    p_tool.add_argument("tool", help="Catalog tool profile name (e.g. sra_tools, cutadapt, orfanage).")
    p_tool.add_argument("--config-dir", default=None, help="Optional alternate config root directory.")
    tool_mode = p_tool.add_mutually_exclusive_group()
    tool_mode.add_argument("--overwrite", action="store_true", help="Overwrite an existing tool profile.")
    tool_mode.add_argument("--skip-existing", action="store_true", help="Keep an existing tool profile unchanged.")

    p_act = sub.add_parser("activate-run", help="Point config/config.yaml to an existing run.")
    p_act.add_argument("run_name", help="Run name under config/runs/<run_name>.yaml.")
    p_act.add_argument("--config-dir", default=None, help="Optional alternate config root directory.")

    p_exp = sub.add_parser("explain", help="Explain the active run, a module, or a tool profile.")
    p_exp.add_argument("topic", nargs="?", default=None, help="Optional module name, 'reference', or 'tool'.")
    p_exp.add_argument("name", nargs="?", default=None, help="Tool name when topic is 'tool'.")
    p_exp.add_argument("--configfile", default="config/config.yaml", help="Path to active pointer or run YAML.")

    p_val = sub.add_parser("validate", help="Validate the active configuration and sample sheet.")
    p_val.add_argument("--configfile", default="config/config.yaml", help="Path to active pointer or run YAML.")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "list":
        return command_list(args)
    if args.command == "init-run":
        return command_init_run(args)
    if args.command == "add-tool":
        return command_add_tool(args)
    if args.command == "activate-run":
        return command_activate_run(args)
    if args.command == "explain":
        return command_explain(args)
    if args.command == "validate":
        return command_validate(args)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
