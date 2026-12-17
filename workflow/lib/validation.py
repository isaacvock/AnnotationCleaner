from __future__ import annotations

from pathlib import Path
from typing import Any

from refs import resolve_ref_path
from samples import long_rna_samples, plan_stringtie_units, short_rna_samples

ALLOWED_ROUTES = {"prune_reference", "augment_reference"}
ALLOWED_ROLES = {"short_rna", "long_rna", "end_5p", "end_3p"}
ALLOWED_STRANDS = {"reverse", "forward", "unstranded", "auto"}
ALLOWED_QUANT_ENGINES = {"salmon_bam", "salmon_fastq", "kallisto"}
ALLOWED_UNEXPRESSED_POLICIES = {"keep_canonical", "keep_all", "drop"}
ALLOWED_ASSEMBLY_MODES = {
    "auto",
    "short_only",
    "long_only",
    "mixed",
    "two_stage_lr_then_sr",
}
ALLOWED_MERGER_ENGINES = {"native", "stringtie"}


def _mod(config: dict[str, Any], name: str) -> dict[str, Any]:
    val = (config.get("modules") or {}).get(name, {})
    return val if isinstance(val, dict) else {}


def _enabled(config: dict[str, Any], name: str) -> bool:
    return bool(_mod(config, name).get("enabled", False))


def required_tools(config: dict[str, Any], samples: list[dict[str, str]]) -> list[str]:
    tools = {"samtools"}
    if _enabled(config, "assembly") or config.get("route") == "augment_reference":
        tools.add("stringtie")
    if _enabled(config, "quantification"):
        eng = str(_mod(config, "quantification").get("engine", "salmon_bam")).lower()
        if eng in {"salmon_bam", "salmon_fastq"}:
            tools.add("salmon")
        elif eng == "kallisto":
            tools.add("kallisto")
    return sorted(tools)


def validate_resolved_config(
    config: dict[str, Any],
    samples: list[dict[str, str]],
    sample_fields: list[str] | None = None,
) -> tuple[list[str], list[str]]:
    """Contextual validation across run, reference, tool, and sample manifest files."""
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

    req_cols = {"sample_id", "condition", "assay_role", "bam", "strandedness"}
    if sample_fields is not None and not req_cols.issubset(set(sample_fields)):
        missing_cols = sorted(req_cols - set(sample_fields))
        errors.append(
            f"Samples TSV is missing required column(s): {', '.join(missing_cols)}"
        )

    if not samples:
        errors.append("Samples TSV must contain at least one sample row")

    seen_ids: set[str] = set()
    for idx, row in enumerate(samples, 1):
        sid = row.get("sample_id", "").strip()
        if not sid:
            errors.append(f"Row {idx} in samples TSV has an empty sample_id")
            continue
        if sid in seen_ids:
            errors.append(f"Duplicate sample_id '{sid}' in samples TSV")
        seen_ids.add(sid)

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
        if not bam_p:
            errors.append(f"Sample '{sid}' must provide a bam path")
        elif not Path(bam_p).exists():
            warnings.append(f"BAM path for sample '{sid}' does not exist yet: {row.get('bam')}")

    sr_rows = short_rna_samples(samples)
    lr_rows = long_rna_samples(samples)

    if _enabled(config, "quantification") or _enabled(config, "jcc_evaluation"):
        if not sr_rows:
            errors.append(
                "At least one 'short_rna' sample is required when quantification or jcc_evaluation is enabled"
            )

    if _enabled(config, "quantification"):
        q_eng = str(_mod(config, "quantification").get("engine", "salmon_bam")).lower()
        if q_eng not in ALLOWED_QUANT_ENGINES:
            errors.append(
                f"quantification.engine must be one of {sorted(ALLOWED_QUANT_ENGINES)}, got '{q_eng}'"
            )
        elif q_eng in {"salmon_fastq", "kallisto"}:
            for sr in sr_rows:
                if not sr.get("resolved_fastq_1"):
                    errors.append(
                        f"short_rna sample '{sr['sample_id']}' requires fastq_1 when quantification.engine is '{q_eng}'"
                    )

    if route == "prune_reference" and not _enabled(config, "pruning"):
        errors.append("Route 'prune_reference' requires modules.pruning.enabled: true")

    if _enabled(config, "pruning"):
        unexp = str(
            _mod(config, "pruning").get("unexpressed_genes", "keep_canonical")
        ).lower()
        if unexp not in ALLOWED_UNEXPRESSED_POLICIES:
            errors.append(
                f"pruning.unexpressed_genes must be one of {sorted(ALLOWED_UNEXPRESSED_POLICIES)}, got '{unexp}'"
            )

    if route == "augment_reference":
        if not _enabled(config, "assembly"):
            errors.append(
                "Route 'augment_reference' requires modules.assembly.enabled: true"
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

    # Reference checks
    ref = config.get("reference") or {}
    if not ref.get("fasta"):
        errors.append("reference.fasta is required")
    elif not (resolve_ref_path(config, str(ref["fasta"])) or Path("")).exists():
        warnings.append(f"Reference FASTA path does not exist yet: {ref['fasta']}")

    if not ref.get("gtf"):
        errors.append("reference.gtf is required")
    elif not (resolve_ref_path(config, str(ref["gtf"])) or Path("")).exists():
        warnings.append(f"Reference GTF path does not exist yet: {ref['gtf']}")

    if ref.get("catalog_gtf"):
        cat_p = resolve_ref_path(config, str(ref["catalog_gtf"]))
        if cat_p is not None and not cat_p.exists():
            warnings.append(
                f"Optional catalog_gtf path does not exist yet: {ref['catalog_gtf']}"
            )

    # Tool profile checks
    active_tools = config.get("tools") or {}
    missing_tools = [t for t in required_tools(config, samples) if t not in active_tools]
    if missing_tools:
        errors.append(
            "Missing tool configuration file(s) in config/tools/: "
            + ", ".join(f"{t}.yaml" for t in missing_tools)
        )

    return errors, warnings
