from __future__ import annotations

from collections.abc import Mapping
import shlex
from typing import Any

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


def _dash(name: str) -> str:
    return name.replace("_", "-")


def _append_flag(parts: list[str], flag: str, value: Any) -> None:
    if value is None or value == "":
        return
    if isinstance(value, bool):
        if value:
            parts.append(flag)
        return
    if isinstance(value, (list, tuple)):
        parts.append(flag)
        parts.extend(shlex.quote(str(item)) for item in value)
        return
    parts.extend([flag, shlex.quote(str(value))])


def render_generic_params(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    for key, value in params.items():
        _append_flag(parts, f"--{_dash(key)}", value)
    return " ".join(parts)


def render_cutadapt(params: Mapping[str, Any]) -> str:
    flag_map = {
        "adapter_r1": "-a",
        "adapter_r2": "-A",
        "front_r1": "-g",
        "front_r2": "-G",
        "cut_r1": "-u",
        "cut_r2": "-U",
        "quality_cutoff": "-q",
        "minimum_length": "-m",
        "minimum_overlap": "-O",
        "error_rate": "-e",
        "times": "-n",
        "nextseq_trim": "--nextseq-trim",
        "poly_a": "--poly-a",
        "match_read_wildcards": "--match-read-wildcards",
    }
    parts: list[str] = []
    for key, value in params.items():
        flag = flag_map.get(key, f"--{_dash(key)}")
        if key in {"adapter_r1", "adapter_r2", "front_r1", "front_r2"} and isinstance(
            value, (list, tuple)
        ):
            for item in value:
                _append_flag(parts, flag, item)
        else:
            _append_flag(parts, flag, value)
    return " ".join(parts)


def render_fastp(params: Mapping[str, Any]) -> str:
    flag_map = {
        "qualified_quality_phred": "--qualified_quality_phred",
        "unqualified_percent_limit": "--unqualified_percent_limit",
        "length_required": "--length_required",
        "cut_front": "--cut_front",
        "cut_tail": "--cut_tail",
        "cut_right": "--cut_right",
        "detect_adapter_for_pe": "--detect_adapter_for_pe",
        "disable_adapter_trimming": "--disable_adapter_trimming",
        "adapter_sequence": "--adapter_sequence",
        "adapter_sequence_r2": "--adapter_sequence_r2",
    }
    parts: list[str] = []
    for key, value in params.items():
        flag = flag_map.get(key, f"--{_dash(key)}")
        _append_flag(parts, flag, value)
    return " ".join(parts)


def render_star(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    for key, value in params.items():
        if value is None or value == "":
            continue
        flag = f"--{key}"
        if isinstance(value, bool):
            if value:
                parts.append(flag)
            continue
        if isinstance(value, (list, tuple)):
            parts.append(flag)
            parts.extend(shlex.quote(str(item)) for item in value)
            continue
        if isinstance(value, str) and " " in value:
            parts.append(flag)
            parts.extend(shlex.quote(piece) for piece in value.split())
            continue
        parts.extend([flag, shlex.quote(str(value))])
    return " ".join(parts)


def render_samtools_sort(params: Mapping[str, Any]) -> str:
    parts: list[str] = []
    mem = params.get("memory_per_thread") or params.get("sort_mem_per_thread")
    if mem:
        _append_flag(parts, "-m", mem)
    return " ".join(parts)


def render_salmon(params: Mapping[str, Any]) -> str:
    flag_map = {
        "library_type": "-l",
        "seq_bias": "--seqBias",
        "gc_bias": "--gcBias",
        "pos_bias": "--posBias",
        "use_em": "--useEM",
        "validate_mappings": "--validateMappings",
        "num_bootstraps": "--numBootstraps",
        "num_gibbs_samples": "--numGibbsSamples",
        "gene_map": "--geneMap",
    }
    parts: list[str] = []
    for key, value in params.items():
        if key in {"num_bootstraps", "num_gibbs_samples"} and value in (None, "", 0, "0"):
            continue
        flag = flag_map.get(key, f"--{_dash(key)}")
        _append_flag(parts, flag, value)
    return " ".join(parts)


RENDERERS = {
    "cutadapt": render_cutadapt,
    "fastp": render_fastp,
    "star": render_star,
    "salmon": render_salmon,
}


def resource_value(
    config: Mapping[str, Any], rule_name: str, key: str, default: int
) -> int:
    block = (config.get("resources") or {}).get(rule_name) or {}
    val = block.get(key, default)
    try:
        return int(val)
    except (TypeError, ValueError):
        return int(default)


def tool_profile(config: Mapping[str, Any], name: str) -> dict[str, Any]:
    prof = (config.get("tools") or {}).get(name) or {}
    return prof if isinstance(prof, dict) else {}


def tool_extra(
    config: Mapping[str, Any], tool_name: str, section: str | None = None
) -> str:
    """Return verbatim CLI arguments, optionally scoped to one tool command stage."""
    extra = tool_profile(config, tool_name).get("extra", "")
    if isinstance(extra, Mapping):
        if section is None:
            return str(extra.get("default") or "").strip()
        return str(extra.get(section) or "").strip()
    text = str(extra or "").strip()
    if tool_name in MULTI_STAGE_TOOL_SECTIONS and text:
        raise ValueError(
            f"Tool '{tool_name}' has multiple stages and requires a stage mapping for "
            f"tools/{tool_name}.yaml extra ({sorted(MULTI_STAGE_TOOL_SECTIONS[tool_name])})"
        )
    if tool_name == "salmon" and section == "index":
        return ""
    return text


def module_tool_extra(
    config: Mapping[str, Any], module: str, tool: str, section: str | None = None
) -> str:
    """Combine base tool extras with optional module-local extras."""
    base = tool_extra(config, tool, section)
    mod_cfg = ((config.get("modules") or {}).get(module) or {})
    module_extra: Any = mod_cfg.get("extra", "") if isinstance(mod_cfg, Mapping) else ""
    if isinstance(module_extra, Mapping):
        module_extra = module_extra.get(section or "default", "")
    return " ".join(part for part in (base, str(module_extra or "").strip()) if part)


def render_tool_params(
    config: Mapping[str, Any],
    tool: str,
    section: str | None = None,
    overrides: Mapping[str, Any] | None = None,
    module: str | None = None,
    drop_keys: tuple[str, ...] = (),
) -> str:
    profile = tool_profile(config, tool)
    params: Mapping[str, Any] = profile.get("params") if isinstance(profile.get("params"), Mapping) else {}
    if section:
        if isinstance(params.get(section), Mapping):
            params = params.get(section) or {}
        elif section == "align":
            params = {
                key: value
                for key, value in params.items()
                if key not in {"align", "index", "sort", "filter", "collate"}
            }
        else:
            params = {}
    merged = dict(params)
    if module:
        mod_cfg = (config.get("modules") or {}).get(module)
        module_params: Mapping[str, Any] = (
            (mod_cfg.get("params") or {})
            if isinstance(mod_cfg, Mapping) and isinstance(mod_cfg.get("params"), Mapping)
            else {}
        )
        if section and isinstance(module_params.get(section), Mapping):
            module_params = module_params.get(section) or {}
        merged.update(module_params)
    if overrides:
        merged.update({k: v for k, v in overrides.items() if v is not None})
    for key in drop_keys:
        merged.pop(key, None)
    if tool == "samtools" and section == "sort":
        return render_samtools_sort(merged)
    renderer = RENDERERS.get(tool, render_generic_params)
    return renderer(merged)


def alignment_module_config(config: Mapping[str, Any]) -> dict[str, Any]:
    aln = (config.get("modules") or {}).get("alignment") or {}
    return aln if isinstance(aln, dict) else {}


def effective_trimming_config(config: Mapping[str, Any]) -> dict[str, Any]:
    """Return `modules.trimming`, falling back cleanly to legacy `modules.alignment.trim_short_reads`."""
    modules = config.get("modules") or {}
    if isinstance(modules.get("trimming"), Mapping):
        trim_cfg = dict(modules["trimming"])
        adapters = dict(trim_cfg.get("adapters") or {}) if isinstance(trim_cfg.get("adapters"), Mapping) else {}
        if str(adapters.get("mode", "")).strip().lower() == "explicit":
            adapters["mode"] = "sequences"
        trim_cfg.setdefault("enabled", True)
        trim_cfg.setdefault("tool", "fastp")
        if adapters:
            trim_cfg["adapters"] = adapters
        return trim_cfg

    aln = alignment_module_config(config)
    adapters = dict(aln.get("adapters") or {}) if isinstance(aln.get("adapters"), Mapping) else {"mode": "auto"}
    if str(adapters.get("mode", "")).strip().lower() == "explicit":
        adapters["mode"] = "sequences"
    return {
        "enabled": bool(aln.get("trim_short_reads", True)),
        "tool": "fastp",
        "adapters": adapters,
    }


def trimming_enabled(config: Mapping[str, Any]) -> bool:
    return bool(effective_trimming_config(config).get("enabled", True))


def trimming_tool(config: Mapping[str, Any]) -> str:
    return str(effective_trimming_config(config).get("tool") or "fastp").strip().lower()


def alignment_trim_enabled(config: Mapping[str, Any]) -> bool:
    """Backward-compatible alias for `trimming_enabled(config)`."""
    return trimming_enabled(config)


def alignment_splice_guide_enabled(config: Mapping[str, Any]) -> bool:
    return bool(alignment_module_config(config).get("use_splice_guide", True))


def alignment_splice_guide_source(config: Mapping[str, Any]) -> str:
    return (
        str(alignment_module_config(config).get("splice_guide_source", "auto") or "auto")
        .strip()
        .lower()
    )


def trimming_adapter_params(
    config: Mapping[str, Any],
    tool: str,
    layout_or_paired: str | bool,
) -> dict[str, Any]:
    """Render the run-owned adapter policy into tool-specific parameters."""
    layout = (
        ("paired" if layout_or_paired else "single")
        if isinstance(layout_or_paired, bool)
        else str(layout_or_paired)
    )
    paired = layout == "paired"
    trimming = effective_trimming_config(config)
    adapters = trimming.get("adapters") if isinstance(trimming.get("adapters"), Mapping) else {}
    mode = str(adapters.get("mode", "auto") or "auto").strip().lower()
    if mode == "explicit":
        mode = "sequences"

    if mode == "none":
        return {"disable_adapter_trimming": True} if tool == "fastp" else {}
    if mode == "auto":
        return {"detect_adapter_for_pe": True} if tool == "fastp" and paired else {}
    if mode != "sequences":
        return {}

    read1 = adapters.get("read1")
    read2 = adapters.get("read2")
    if tool == "fastp":
        return {
            "adapter_sequence": read1 if read1 not in (None, "") else None,
            "adapter_sequence_r2": (read2 if paired and read2 not in (None, "") else None),
        }
    if tool == "cutadapt":
        return {
            "adapter_r1": read1 if read1 not in (None, "") else None,
            "adapter_r2": (read2 if paired and read2 not in (None, "") else None),
        }
    return {}


def render_fastp_args(config: Mapping[str, Any], is_paired: bool) -> str:
    layout = "paired" if is_paired else "single"
    rendered = render_tool_params(
        config,
        "fastp",
        overrides=trimming_adapter_params(config, "fastp", layout),
        module="trimming",
        drop_keys=(() if is_paired else ("detect_adapter_for_pe", "adapter_sequence_r2")),
    )
    extra = module_tool_extra(config, "trimming", "fastp")
    return " ".join(part for part in (rendered, extra) if part)


def samtools_sort_mem(config: Mapping[str, Any]) -> str:
    prof = tool_profile(config, "samtools")
    params = prof.get("params") if isinstance(prof.get("params"), Mapping) else {}
    sort_sec = params.get("sort") if isinstance(params.get("sort"), Mapping) else {}
    mem = sort_sec.get("memory_per_thread") or params.get("sort_mem_per_thread") or "2G"
    return str(mem).strip()


def stringtie_binary(config: Mapping[str, Any]) -> str:
    custom = str(tool_profile(config, "stringtie").get("binary") or "").strip()
    return custom if custom else "stringtie"


def stringtie_strand_flag(strandedness: str) -> str:
    if strandedness == "reverse":
        return "--rf"
    if strandedness == "forward":
        return "--fr"
    return ""


def render_stringtie_assembly_args(
    config: Mapping[str, Any], kind: str, strandedness: str
) -> str:
    """Render StringTie CLI flags for `kind` in {'short', 'long', 'mixed'}."""
    prof = tool_profile(config, "stringtie")
    params_root = prof.get("params") if isinstance(prof.get("params"), dict) else {}
    sec_key = (
        "short_read"
        if kind == "short"
        else ("long_read" if kind == "long" else "mixed")
    )
    sec = params_root.get(sec_key) if isinstance(params_root.get(sec_key), dict) else {}

    args: list[str] = []
    if kind == "long":
        args.append("-L")
    elif kind == "mixed":
        args.append("--mix")

    if kind in ("short", "mixed"):
        st_flag = stringtie_strand_flag(strandedness)
        if st_flag:
            args.append(st_flag)

    if sec.get("min_isoform_frac") is not None:
        args.extend(["-f", str(sec["min_isoform_frac"])])
    if sec.get("min_bundle_cov") is not None:
        args.extend(["-c", str(sec["min_bundle_cov"])])
    if sec.get("min_tx_len") is not None:
        args.extend(["-m", str(sec["min_tx_len"])])
    if kind == "short":
        if sec.get("min_anchor_len") is not None:
            args.extend(["-a", str(sec["min_anchor_len"])])
        if sec.get("min_junc_cov") is not None:
            args.extend(["-j", str(sec["min_junc_cov"])])
    if kind == "long" and sec.get("splice_error_window") is not None:
        args.extend(["-E", str(sec["splice_error_window"])])

    extra = tool_extra(config, "stringtie", section=sec_key)
    if extra:
        args.append(extra)
    return " ".join(args)


def salmon_libtype_arg(config: Mapping[str, Any], sample_row: dict[str, str]) -> str:
    """Resolve `-l <LIBTYPE>` for Salmon (`A` / `auto` asks Salmon to infer orientation)."""
    prof = tool_profile(config, "salmon")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}
    configured = str(params.get("library_type", "A") or "A").strip()
    if configured.lower() in {"auto", "a"}:
        return "A"
    return configured


def render_salmon_quant_flags(config: Mapping[str, Any], is_genome_bam: bool) -> str:
    prof = tool_profile(config, "salmon")
    params = dict(prof.get("params") if isinstance(prof.get("params"), dict) else {})
    params.pop("library_type", None)
    params.setdefault("seq_bias", True)
    params.setdefault("gc_bias", True)
    params.setdefault("pos_bias", True)
    params.setdefault("use_em", False)

    flags: list[str] = ["--quiet"]
    rendered = render_salmon(params)
    if rendered:
        flags.append(rendered)
    extra = module_tool_extra(config, "quantification", "salmon", section="quant")
    if extra:
        flags.append(extra)
    return " ".join(flags)


def configured_star_sa_nbases(config: Mapping[str, Any]) -> str:
    prof = tool_profile(config, "star")
    idx_p = (
        ((prof.get("params") or {}).get("index") or {})
        if isinstance(prof.get("params"), Mapping)
        else {}
    )
    mod_p = (
        ((alignment_module_config(config).get("params") or {}).get("index") or {})
        if isinstance(alignment_module_config(config).get("params"), Mapping)
        else {}
    )
    raw = mod_p.get("genomeSAindexNbases", idx_p.get("genomeSAindexNbases"))
    if raw is None or str(raw).strip() == "":
        return ""
    return str(int(raw))


def render_star_index_args(config: Mapping[str, Any], has_gtf: bool = True) -> str:
    drop = ("genomeSAindexNbases",) if has_gtf else ("genomeSAindexNbases", "sjdbOverhang")
    rendered = render_tool_params(
        config,
        "star",
        section="index",
        module="alignment",
        drop_keys=drop,
    )
    extra = module_tool_extra(config, "alignment", "star", section="index")
    return " ".join(part for part in (rendered, extra) if part)


def render_star_alignment(
    config: Mapping[str, Any], compressed_inputs: bool = True
) -> str:
    """Render STAR alignment flags combining `tools/star.yaml` with `modules.alignment.params`."""
    defaults: dict[str, Any] = {
        "readFilesCommand": "zcat",
        "outSAMtype": "BAM SortedByCoordinate",
        "twopassMode": "Basic",
        "outFilterMultimapNmax": 20,
        "outFilterMismatchNoverReadLmax": 0.04,
        "alignSJoverhangMin": 8,
        "alignSJDBoverhangMin": 1,
        "alignEndsType": "Local",
        "outSAMattributes": "NH HI AS NM MD",
        "outSAMstrandField": "intronMotif",
    }
    profile_params = tool_profile(config, "star").get("params") or {}
    if isinstance(profile_params, Mapping) and isinstance(profile_params.get("align"), Mapping):
        params = {**defaults, **dict(profile_params.get("align") or {})}
    elif isinstance(profile_params, Mapping):
        params = {
            **defaults,
            **{k: v for k, v in profile_params.items() if k not in {"align", "index"}},
        }
    else:
        params = dict(defaults)

    mod_params = alignment_module_config(config).get("params") or {}
    if isinstance(mod_params, Mapping):
        if isinstance(mod_params.get("align"), Mapping):
            params.update(mod_params.get("align") or {})
        else:
            params.update({k: v for k, v in mod_params.items() if k not in {"align", "index"}})

    if not compressed_inputs:
        params.pop("readFilesCommand", None)
    if str(params.get("outSAMstrandField", "") or "").strip().lower() == "none":
        params.pop("outSAMstrandField", None)
    return render_star(params)


def render_star_align_args(config: Mapping[str, Any], is_gzipped: bool) -> str:
    rendered = render_star_alignment(config, compressed_inputs=is_gzipped)
    extra = module_tool_extra(config, "alignment", "star", section="align")
    return " ".join(part for part in (rendered, extra) if part)


def effective_minimap2_preset(config: Mapping[str, Any], sample_row: dict[str, str]) -> str:
    row_p = str(sample_row.get("long_read_preset", "") or "").strip().lower()
    if row_p and row_p != "auto":
        return row_p
    mod_p = str(alignment_module_config(config).get("long_read_preset", "auto") or "auto").strip().lower()
    if mod_p and mod_p != "auto":
        return mod_p
    if bool(sample_row.get("uses_isoseq_preprocess")):
        return "splice:hq"
    prof = tool_profile(config, "minimap2")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}
    tool_p = str(params.get("preset", "splice") or "splice").strip().lower()
    return tool_p if tool_p != "auto" else "splice"


def minimap2_preset_slug(preset: str) -> str:
    return preset.strip().lower().replace(":", "_")


def render_minimap2_index_args(config: Mapping[str, Any], preset_slug: str) -> str:
    if preset_slug == "ont_drna":
        args = ["-x", "splice", "-k14"]
    elif preset_slug == "splice_hq":
        args = ["-x", "splice:hq"]
    else:
        args = ["-x", "splice"]
    extra = module_tool_extra(config, "alignment", "minimap2", section="index")
    if extra:
        args.append(extra)
    return " ".join(args)


def render_minimap2_align_args(config: Mapping[str, Any], sample_row: dict[str, str]) -> str:
    preset = effective_minimap2_preset(config, sample_row)
    strand = sample_row.get("strandedness", "auto")
    prof = tool_profile(config, "minimap2")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}

    if preset == "ont_drna":
        args = ["-ax", "splice", "-uf", "-k14"]
    elif preset == "splice:hq":
        args = ["-ax", "splice:hq"]
        if strand == "forward":
            args.append("-uf")
    else:
        args = ["-ax", "splice"]
        if strand == "forward":
            args.append("-uf")

    args.append("--MD")
    if bool(sample_row.get("uses_isoseq_preprocess")):
        # Copy pt:i:<polyAlen> FASTQ header comments emitted by isoseq_preprocess into aligned SAM/BAM records
        args.append("-y")
    if not bool(params.get("secondary", False)):
        args.append("--secondary=no")
    max_intron = str(params.get("max_intron_len", "200k") or "").strip()
    if max_intron:
        args.extend(["-G", max_intron])
    minibatch = str(params.get("minibatch_size", "1G") or "").strip()
    if minibatch:
        args.extend(["-K", minibatch])
    if alignment_splice_guide_enabled(config) and params.get("junc_bonus") is not None:
        args.extend(["--junc-bonus", str(int(params["junc_bonus"]))])

    extra = module_tool_extra(config, "alignment", "minimap2", section="align")
    if extra:
        args.append(extra)
    return " ".join(args)


def cds_calling_module_config(config: Mapping[str, Any]) -> dict[str, Any]:
    cds_cfg = (config.get("modules") or {}).get("cds_calling")
    return cds_cfg if isinstance(cds_cfg, dict) else {}


def cds_calling_enabled(config: Mapping[str, Any]) -> bool:
    cds_cfg = cds_calling_module_config(config)
    return bool(cds_cfg.get("enabled", True))


def cds_calling_engine(config: Mapping[str, Any]) -> str:
    if not cds_calling_enabled(config):
        return "native"
    return str(cds_calling_module_config(config).get("engine", "native") or "native").strip().lower()


def orfanage_binary(config: Mapping[str, Any]) -> str:
    custom = str(tool_profile(config, "orfanage").get("binary") or "").strip()
    return custom if custom else "orfanage"


def render_orfanage_args(config: Mapping[str, Any]) -> str:
    """Render `--option` flags for `orfanage` (all double-dash flags before positional templates)."""
    cds_cfg = cds_calling_module_config(config)
    prof = tool_profile(config, "orfanage")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}

    minlen = int(params.get("minlen", cds_cfg.get("min_orf_nt", 90)) or 90)
    mode = str(params.get("mode", "BEST") or "BEST").strip()
    non_aug = bool(params.get("non_aug", cds_cfg.get("allow_non_aug", False)))
    use_id = bool(params.get("use_id", False))

    args: list[str] = ["--keep_all_cds", "--minlen", str(max(3, minlen))]
    if mode:
        args.extend(["--mode", mode])
    if non_aug:
        args.append("--non_aug")
    if use_id:
        args.append("--use_id")
    extra = tool_extra(config, "orfanage")
    if extra:
        args.append(extra)
    return " ".join(args)


def td2_longorfs_binary(config: Mapping[str, Any]) -> str:
    custom = str(tool_profile(config, "td2").get("longorfs_binary") or "").strip()
    return custom if custom else "TD2.LongOrfs"


def td2_predict_binary(config: Mapping[str, Any]) -> str:
    custom = str(tool_profile(config, "td2").get("predict_binary") or "").strip()
    return custom if custom else "TD2.Predict"


def render_td2_longorfs_args(config: Mapping[str, Any]) -> str:
    cds_cfg = cds_calling_module_config(config)
    prof = tool_profile(config, "td2")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}

    def_min_aa = max(30, int(cds_cfg.get("min_ab_initio_orf_nt", 150)) // 3)
    def_abs_aa = max(30, int(cds_cfg.get("min_orf_nt", 90)) // 3)
    min_aa = int(params.get("min_aa_len", def_min_aa) or def_min_aa)
    abs_aa = int(params.get("abs_min_aa_len", def_abs_aa) or def_abs_aa)

    args: list[str] = ["-S", "-m", str(max(10, min_aa)), "-M", str(max(10, min(min_aa, abs_aa)))]
    extra = tool_extra(config, "td2", section="longorfs")
    if extra:
        args.append(extra)
    return " ".join(args)


def render_td2_predict_args(config: Mapping[str, Any]) -> str:
    cds_cfg = cds_calling_module_config(config)
    prof = tool_profile(config, "td2")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}

    cutoff = float(params.get("psauron_cutoff", 0.50))
    allow_partial = bool(cds_cfg.get("allow_partial_orfs", not bool(params.get("complete_orfs_only", True))))
    args: list[str] = ["-P", str(cutoff)]
    if not allow_partial:
        args.append("--complete-orfs-only")
    extra = tool_extra(config, "td2", section="predict")
    if extra:
        args.append(extra)
    return " ".join(args)


def isoseq_preprocess_module_config(config: Mapping[str, Any]) -> dict[str, Any]:
    raw = (config.get("modules") or {}).get("isoseq_preprocess")
    cfg = dict(raw) if isinstance(raw, Mapping) else {}
    cfg.setdefault("enabled", "auto")
    cfg.setdefault("ccs_chunks", 8)
    cfg.setdefault("ccs_min_rq", 0.99)
    cfg.setdefault("primers_fasta", "auto")
    cfg.setdefault("kinnex_adapters_fasta", "auto")
    cfg.setdefault("require_polya", True)
    cfg.setdefault("min_polya_length", 20)
    return cfg


def isoseq_preprocess_explicitly_disabled(config: Mapping[str, Any]) -> bool:
    raw = (config.get("modules") or {}).get("isoseq_preprocess")
    if not isinstance(raw, Mapping) or "enabled" not in raw:
        return False
    val = raw.get("enabled")
    if isinstance(val, bool):
        return not val
    return str(val).strip().lower() in {"false", "no", "0", "off"}


def isoseq_ccs_chunks(config: Mapping[str, Any]) -> int:
    mod = isoseq_preprocess_module_config(config)
    try:
        return max(1, int(mod.get("ccs_chunks", 8)))
    except (TypeError, ValueError):
        return 8


def render_pbccs_args(config: Mapping[str, Any]) -> str:
    mod = isoseq_preprocess_module_config(config)
    prof = tool_profile(config, "isoseq")
    params = prof.get("params") if isinstance(prof.get("params"), Mapping) else {}
    ccs_p = params.get("ccs") if isinstance(params.get("ccs"), Mapping) else {}

    min_rq = mod.get("ccs_min_rq", ccs_p.get("min_rq", 0.99))
    min_passes = ccs_p.get("min_passes", 3)
    args: list[str] = []
    if min_rq is not None and str(min_rq).strip() != "":
        args.extend(["--min-rq", str(float(min_rq))])
    if min_passes is not None and str(min_passes).strip() != "":
        args.extend(["--min-passes", str(int(min_passes))])
    extra = module_tool_extra(config, "isoseq_preprocess", "isoseq", section="ccs")
    if extra:
        args.append(extra)
    return " ".join(args)


def render_skera_args(config: Mapping[str, Any]) -> str:
    extra = module_tool_extra(config, "isoseq_preprocess", "isoseq", section="skera")
    return extra.strip()


def render_lima_isoseq_args(config: Mapping[str, Any]) -> str:
    prof = tool_profile(config, "isoseq")
    params = prof.get("params") if isinstance(prof.get("params"), Mapping) else {}
    lima_p = params.get("lima") if isinstance(params.get("lima"), Mapping) else {}
    args: list[str] = ["--isoseq"]
    if bool(lima_p.get("peek_guess", True)):
        args.append("--peek-guess")
    extra = module_tool_extra(config, "isoseq_preprocess", "isoseq", section="lima")
    if extra:
        args.append(extra)
    return " ".join(args)


def render_isoseq_refine_args(config: Mapping[str, Any]) -> str:
    mod = isoseq_preprocess_module_config(config)
    prof = tool_profile(config, "isoseq")
    params = prof.get("params") if isinstance(prof.get("params"), Mapping) else {}
    ref_p = params.get("refine") if isinstance(params.get("refine"), Mapping) else {}

    req_polya = mod.get("require_polya")
    if req_polya is None:
        req_polya = ref_p.get("require_polya", True)
    min_polya = mod.get("min_polya_length")
    if min_polya is None:
        min_polya = ref_p.get("min_polya_length", 20)

    args: list[str] = []
    if bool(req_polya):
        args.append("--require-polya")
    if min_polya is not None and str(min_polya).strip() != "":
        args.extend(["--min-polya-length", str(max(0, int(min_polya)))])
    extra = module_tool_extra(config, "isoseq_preprocess", "isoseq", section="refine")
    if extra:
        args.append(extra)
    return " ".join(args)


def module_tri_state(config: Mapping[str, Any], name: str, default: str = "false") -> str:
    """Normalize a module's `enabled` setting to `'true'`, `'false'`, `'auto'`, or raw invalid lowercase string."""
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


def jcc_evaluation_active(config: Mapping[str, Any], has_short_rna: bool) -> bool:
    st = module_tri_state(config, "jcc_evaluation", default="false")
    return st == "true" or (st == "auto" and has_short_rna)


def quantification_active(config: Mapping[str, Any], has_short_rna: bool) -> bool:
    if jcc_evaluation_active(config, has_short_rna):
        return True
    st = module_tri_state(config, "quantification", default="false")
    return st == "true" or (st == "auto" and has_short_rna)
