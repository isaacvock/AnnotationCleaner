from __future__ import annotations

from pathlib import Path
import sys
from typing import Any

from params import (
    MULTI_STAGE_TOOL_SECTIONS,
    effective_trimming_config,
    isoseq_preprocess_explicitly_disabled,
    isoseq_preprocess_module_config,
    jcc_evaluation_active,
    module_tri_state,
    quantification_active,
    trimming_enabled,
    trimming_tool,
)
from refs import configured_index, resolve_ref_path
from samples import (
    ALLOWED_PACBIO_STAGES,
    EXPLICIT_PACBIO_STAGES,
    SHORT_ALIGN_ROLES,
    has_isoseq_preprocess_samples,
    has_sra_samples,
    inspect_bam_file,
    long_align_samples,
    long_rna_samples,
    plan_stringtie_units,
    row_has_fastq,
    row_has_pacbio_bam,
    row_has_pacbio_sra,
    row_has_sra,
    row_is_paired,
    row_needs_isoseq_preprocess,
    sample_has_bam,
    sample_has_quant_reads,
    sample_ids,
    sample_layout,
    sample_metadata,
    sample_needs_alignment,
    short_align_samples,
    short_rna_samples,
    unit_key,
    units_by_sample,
)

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

ADAPTER_TOOL_KEYS = {
    "fastp": {"detect_adapter_for_pe", "adapter_sequence", "adapter_sequence_r2"},
    "cutadapt": {"adapter_r1", "adapter_r2", "front_r1", "front_r2"},
}


def _mod(config: dict[str, Any], name: str) -> dict[str, Any]:
    val = (config.get("modules") or {}).get(name, {})
    return val if isinstance(val, dict) else {}


def _enabled(config: dict[str, Any], name: str) -> bool:
    return bool(_mod(config, name).get("enabled", False))


def required_tools(config: dict[str, Any], samples: list[dict[str, str]]) -> list[str]:
    tools = {"samtools"}
    sr_rows = short_rna_samples(samples)
    q_active = quantification_active(config, bool(sr_rows))
    if has_sra_samples(samples):
        tools.add("sra_tools")
    if short_align_samples(samples):
        tools.add("star")
        if trimming_enabled(config):
            t_tool = trimming_tool(config)
            if t_tool:
                tools.add(t_tool)
    elif (
        q_active
        and str(_mod(config, "quantification").get("engine", "salmon_bam")).lower()
        in {"salmon_fastq", "kallisto"}
        and trimming_enabled(config)
        and any(sample_needs_alignment(r) for r in sr_rows)
    ):
        t_tool = trimming_tool(config)
        if t_tool:
            tools.add(t_tool)
    if long_align_samples(samples):
        tools.add("minimap2")
    if has_isoseq_preprocess_samples(samples):
        tools.add("isoseq")
    if _enabled(config, "assembly") or config.get("route") in {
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


def _validate_tool_extras(config: dict[str, Any], errors: list[str]) -> None:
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
    config: dict[str, Any],
    samples: list[dict[str, str]],
    errors: list[str],
    warnings: list[str],
) -> None:
    has_explicit_trimming = isinstance((config.get("modules") or {}).get("trimming"), dict)
    trimming = effective_trimming_config(config)
    if not bool(trimming.get("enabled", True)):
        return

    short_fq_units = [
        r
        for r in samples
        if sample_needs_alignment(r) and r.get("assay_role") in SHORT_ALIGN_ROLES
    ]
    if not short_fq_units and not has_explicit_trimming:
        return

    tool = str(trimming.get("tool") or "").strip().lower()
    if tool not in ALLOWED_TRIMMING_TOOLS:
        errors.append(
            f"Unsupported modules.trimming.tool: '{tool}' (expected one of {sorted(ALLOWED_TRIMMING_TOOLS)})"
        )
        return

    tool_params = (
        ((config.get("tools") or {}).get(tool) or {}).get("params") or {}
    )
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
        errors.append(
            "modules.trimming.adapters.mode must be auto, sequences, or none"
        )
    else:
        mode = "sequences" if raw_mode == "explicit" else raw_mode
        if mode == "auto" and tool != "fastp":
            errors.append(
                "Adapter auto-detection is supported only when modules.trimming.tool is fastp"
            )
        elif mode == "sequences" and short_fq_units:
            needs_r1 = True
            needs_r2 = any(row_is_paired(r) for r in short_fq_units)
            if needs_r1 and not str(adapters.get("read1") or "").strip():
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

        ukey = unit_key(row)
        if not has_unit_col:
            if sid in seen_ids_without_unit_col:
                errors.append(
                    f"Duplicate sample_id '{sid}' in samples TSV (add a 'unit_id' column to group multi-lane/multi-run units)"
                )
            seen_ids_without_unit_col.add(sid)
        elif ukey in seen_units:
            errors.append(
                f"Duplicate sample/unit combination '{ukey}' in samples TSV"
            )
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
                pb_info = inspect_bam_file(pb_bam_p)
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
                b_info = inspect_bam_file(bam_p)
                if b_info.get("is_bam") and int(b_info.get("n_ref", 0)) == 0:
                    errors.append(
                        f"Sample '{sid}' supplied an unaligned BAM (0 @SQ reference contigs) in column 'bam': {row.get('bam')}. "
                        "Pre-aligned genome BAMs belong in 'bam'; move unaligned PacBio movie BAMs (subreads/HiFi/FLNC) to column 'pacbio_bam'."
                    )
        if row_has_fastq(row):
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
        elif row_has_sra(row) or row_has_pacbio_sra(row):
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

    # Validate multi-unit consistency per sample_id
    by_sample = units_by_sample(samples)
    for sid in sample_ids(samples):
        u_rows = by_sample[sid]
        if len(u_rows) > 1:
            for meta_key in ("condition", "assay_role", "strandedness", "pair_group"):
                try:
                    sample_metadata(samples, sid, meta_key)
                except ValueError as exc:
                    errors.append(str(exc))
            has_bams = [sample_has_bam(r) for r in u_rows]
            if any(has_bams):
                errors.append(
                    f"Multi-unit sample '{sid}' cannot supply pre-aligned 'bam' rows across multiple units; "
                    "use one BAM row per sample_id or align multi-unit FASTQ/SRA inputs"
                )
            else:
                try:
                    sample_layout(samples, sid)
                except ValueError as exc:
                    errors.append(str(exc))

    sr_rows = short_rna_samples(samples)
    lr_rows = long_rna_samples(samples)
    has_sr = bool(sr_rows)

    q_state = module_tri_state(config, "quantification", default="false")
    j_state = module_tri_state(config, "jcc_evaluation", default="false")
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
    if jcc_evaluation_active(config, has_sr) and q_state == "false":
        errors.append(
            "modules.jcc_evaluation requires modules.quantification.enabled to be true or auto"
        )

    if quantification_active(config, has_sr):
        q_eng = str(_mod(config, "quantification").get("engine", "salmon_bam")).lower()
        if q_eng not in ALLOWED_QUANT_ENGINES:
            errors.append(
                f"quantification.engine must be one of {sorted(ALLOWED_QUANT_ENGINES)}, got '{q_eng}'"
            )
        elif q_eng in {"salmon_fastq", "kallisto"}:
            for sr in sr_rows:
                if not sample_has_quant_reads(samples, sr["sample_id"]):
                    errors.append(
                        f"short_rna sample '{sr['sample_id']}' requires fastq_1 or sra_id when quantification.engine is '{q_eng}'"
                    )

    if route in {"prune_reference", "prune_then_augment"} and not _enabled(
        config, "pruning"
    ):
        errors.append(f"Route '{route}' requires modules.pruning.enabled: true")

    if route == "trim_reference":
        tt_state = module_tri_state(config, "terminal_trimming", default="true")
        if tt_state != "true":
            errors.append(
                "Route 'trim_reference' requires modules.terminal_trimming.enabled: true"
            )
        if _enabled(config, "assembly"):
            errors.append(
                "Route 'trim_reference' preserves fixed reference transcripts 1-to-1 and cannot enable modules.assembly"
            )
        if samples and not sr_rows and not lr_rows and not _enabled(config, "end_calling"):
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

    if _enabled(config, "pruning"):
        unexp = str(
            _mod(config, "pruning").get("unexpressed_genes", "keep_canonical")
        ).lower()
        if unexp not in ALLOWED_UNEXPRESSED_POLICIES:
            errors.append(
                f"pruning.unexpressed_genes must be one of {sorted(ALLOWED_UNEXPRESSED_POLICIES)}, got '{unexp}'"
            )

    if route in {"augment_reference", "prune_then_augment"}:
        if not _enabled(config, "assembly"):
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

    # Alignment, trimming/adapters, and multi-stage tool extra checks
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

    # PacBio Iso-Seq / Kinnex preprocessing checks
    pb_units = [r for r in samples if row_needs_isoseq_preprocess(r)]
    iso_cfg = isoseq_preprocess_module_config(config)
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
    if pb_units and isoseq_preprocess_explicitly_disabled(config):
        errors.append(
            "One or more samples require PacBio preprocessing ('pacbio_bam' or 'sra_id' + 'pacbio_stage'), "
            "but modules.isoseq_preprocess.enabled is set to false"
        )
    try:
        chunks_val = int(iso_cfg.get("ccs_chunks", 8))
        if chunks_val < 1:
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
            fa_p = resolve_ref_path(config, raw_fa)
            if fa_p is not None and not fa_p.exists():
                warnings.append(
                    f"Custom modules.isoseq_preprocess.{fasta_key} path does not exist yet: {raw_fa}"
                )

    if pb_units and sys.platform == "darwin":
        warnings.append(
            "PacBio preprocessing tools (pbccs, pbskera, lima, isoseq) on Bioconda are compiled for linux-64; "
            "macOS runs require Linux container execution (Docker/Apptainer) or a Linux host."
        )

    # End-calling & CDS-calling module checks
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

    # Note: following SnakeVerse convention, reference.indexes.{star,minimap2} may either point
    # to an existing pre-built index OR a destination path where the workflow should build it.
    if ref.get("star_index") and not (ref.get("indexes") or {}).get("star"):
        si_p = configured_index(config, "star")
        if si_p and not Path(si_p).exists():
            warnings.append(
                f"Configured star_index directory does not exist yet (will be built if needed): {ref['star_index']}"
            )
    if ref.get("minimap2_index") and not (ref.get("indexes") or {}).get("minimap2"):
        mi_p = configured_index(config, "minimap2")
        if mi_p and not Path(mi_p).exists():
            warnings.append(
                f"Configured minimap2_index file does not exist yet (will be built if needed): {ref['minimap2_index']}"
            )

    # Tool profile checks
    active_tools = config.get("tools") or {}
    missing_tools = [t for t in required_tools(config, samples) if t not in active_tools]
    if missing_tools:
        errors.append(
            "Missing tool configurations: "
            + ", ".join(missing_tools)
            + ". Add each with: python config/bin/cleanflow.py add-tool <tool>"
        )

    return errors, warnings
