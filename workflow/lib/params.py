from __future__ import annotations

from typing import Any


def resource_value(
    config: dict[str, Any], rule_name: str, key: str, default: int
) -> int:
    block = (config.get("resources") or {}).get(rule_name) or {}
    val = block.get(key, default)
    try:
        return int(val)
    except (TypeError, ValueError):
        return int(default)


def tool_profile(config: dict[str, Any], name: str) -> dict[str, Any]:
    prof = (config.get("tools") or {}).get(name) or {}
    return prof if isinstance(prof, dict) else {}


def tool_extra(
    config: dict[str, Any], tool_name: str, section: str | None = None
) -> str:
    extra = tool_profile(config, tool_name).get("extra", "")
    if isinstance(extra, dict):
        return str(extra.get(section or "", "") or "").strip()
    return str(extra or "").strip()


def stringtie_binary(config: dict[str, Any]) -> str:
    custom = str(tool_profile(config, "stringtie").get("binary") or "").strip()
    return custom if custom else "stringtie"


def stringtie_strand_flag(strandedness: str) -> str:
    if strandedness == "reverse":
        return "--rf"
    if strandedness == "forward":
        return "--fr"
    return ""


def render_stringtie_assembly_args(
    config: dict[str, Any], kind: str, strandedness: str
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


def salmon_libtype_arg(config: dict[str, Any], sample_row: dict[str, str]) -> str:
    """Resolve `-l <LIBTYPE>` for Salmon."""
    prof = tool_profile(config, "salmon")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}
    configured = str(params.get("library_type", "auto") or "auto").strip()
    if configured.lower() != "auto":
        return configured
    # Always pass A when paired/single layout isn't known upfront on BAMs;
    # for explicit FASTQ runs we can map reverse/forward/unstranded cleanly, while A works for both.
    return "A"


def render_salmon_quant_flags(config: dict[str, Any], is_genome_bam: bool) -> str:
    prof = tool_profile(config, "salmon")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}
    flags: list[str] = ["--quiet"]
    if bool(params.get("seq_bias", True)):
        flags.append("--seqBias")
    if bool(params.get("gc_bias", True)):
        flags.append("--gcBias")
    if bool(params.get("pos_bias", True)):
        flags.append("--posBias")
    if bool(params.get("use_em", False)):
        flags.append("--useEM")
    extra = tool_extra(config, "salmon", section="quant")
    if extra:
        flags.append(extra)
    return " ".join(flags)


def alignment_module_config(config: dict[str, Any]) -> dict[str, Any]:
    aln = (config.get("modules") or {}).get("alignment") or {}
    return aln if isinstance(aln, dict) else {}


def alignment_trim_enabled(config: dict[str, Any]) -> bool:
    return bool(alignment_module_config(config).get("trim_short_reads", True))


def alignment_splice_guide_enabled(config: dict[str, Any]) -> bool:
    return bool(alignment_module_config(config).get("use_splice_guide", True))


def render_fastp_args(config: dict[str, Any], is_paired: bool) -> str:
    prof = tool_profile(config, "fastp")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}
    adapters = alignment_module_config(config).get("adapters")
    adapters = adapters if isinstance(adapters, dict) else {}

    args: list[str] = []
    if params.get("qualified_quality_phred") is not None:
        args.extend(["--qualified_quality_phred", str(params["qualified_quality_phred"])])
    if params.get("length_required") is not None:
        args.extend(["--length_required", str(params["length_required"])])
    if params.get("unqualified_percent_limit") is not None:
        args.extend(["--unqualified_percent_limit", str(params["unqualified_percent_limit"])])
    if bool(params.get("cut_front", False)):
        args.append("--cut_front")
    if bool(params.get("cut_tail", False)):
        args.append("--cut_tail")
    if bool(params.get("cut_right", False)):
        args.append("--cut_right")

    mode = str(adapters.get("mode", "auto") or "auto").strip().lower()
    a_r1 = str(adapters.get("read1", "") or "").strip()
    a_r2 = str(adapters.get("read2", "") or "").strip()
    if mode == "none":
        args.append("--disable_adapter_trimming")
    elif mode == "explicit":
        if a_r1:
            args.extend(["--adapter_sequence", a_r1])
        if is_paired and a_r2:
            args.extend(["--adapter_sequence_r2", a_r2])
    else:
        if is_paired:
            args.append("--detect_adapter_for_pe")

    extra = tool_extra(config, "fastp")
    if extra:
        args.append(extra)
    return " ".join(args)


def configured_star_sa_nbases(config: dict[str, Any]) -> str:
    prof = tool_profile(config, "star")
    idx_p = ((prof.get("params") or {}).get("index") or {}) if isinstance(prof.get("params"), dict) else {}
    raw = idx_p.get("genomeSAindexNbases")
    if raw is None or str(raw).strip() == "":
        return ""
    return str(int(raw))


def render_star_index_args(config: dict[str, Any], has_gtf: bool = True) -> str:
    prof = tool_profile(config, "star")
    idx_p = ((prof.get("params") or {}).get("index") or {}) if isinstance(prof.get("params"), dict) else {}
    args: list[str] = []
    if has_gtf and idx_p.get("sjdbOverhang") is not None and str(idx_p.get("sjdbOverhang")).strip() != "":
        args.extend(["--sjdbOverhang", str(int(idx_p["sjdbOverhang"]))])
    extra = tool_extra(config, "star", section="index")
    if extra:
        args.append(extra)
    return " ".join(args)


def render_star_align_args(config: dict[str, Any], is_gzipped: bool) -> str:
    prof = tool_profile(config, "star")
    aln_p = ((prof.get("params") or {}).get("align") or {}) if isinstance(prof.get("params"), dict) else {}
    args: list[str] = ["--outSAMtype", "BAM", "SortedByCoordinate"]
    if is_gzipped:
        args.extend(["--readFilesCommand", "'gzip -dc'"])
    for key, default in (
        ("outFilterMultimapNmax", 20),
        ("outFilterMismatchNoverReadLmax", 0.04),
        ("alignSJoverhangMin", 8),
        ("alignSJDBoverhangMin", 1),
        ("alignEndsType", "Local"),
    ):
        val = aln_p.get(key, default)
        if val is not None and str(val).strip() != "":
            args.extend([f"--{key}", str(val).strip()])

    attrs = str(aln_p.get("outSAMattributes", "NH HI AS NM MD") or "").strip()
    if attrs:
        args.append("--outSAMattributes")
        args.extend(attrs.split())

    strand_field = str(aln_p.get("outSAMstrandField", "intronMotif") or "").strip()
    if strand_field and strand_field.lower() != "none":
        args.extend(["--outSAMstrandField", strand_field])

    extra = tool_extra(config, "star", section="align")
    if extra:
        args.append(extra)
    return " ".join(args)


def effective_minimap2_preset(config: dict[str, Any], sample_row: dict[str, str]) -> str:
    row_p = str(sample_row.get("long_read_preset", "") or "").strip().lower()
    if row_p and row_p != "auto":
        return row_p
    mod_p = str(alignment_module_config(config).get("long_read_preset", "auto") or "auto").strip().lower()
    if mod_p and mod_p != "auto":
        return mod_p
    prof = tool_profile(config, "minimap2")
    params = prof.get("params") if isinstance(prof.get("params"), dict) else {}
    tool_p = str(params.get("preset", "splice") or "splice").strip().lower()
    return tool_p if tool_p != "auto" else "splice"


def minimap2_preset_slug(preset: str) -> str:
    return preset.strip().lower().replace(":", "_")


def render_minimap2_index_args(config: dict[str, Any], preset_slug: str) -> str:
    if preset_slug == "ont_drna":
        args = ["-x", "splice", "-k14"]
    elif preset_slug == "splice_hq":
        args = ["-x", "splice:hq"]
    else:
        args = ["-x", "splice"]
    extra = tool_extra(config, "minimap2", section="index")
    if extra:
        args.append(extra)
    return " ".join(args)


def render_minimap2_align_args(config: dict[str, Any], sample_row: dict[str, str]) -> str:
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
    if not bool(params.get("secondary", False)):
        args.append("--secondary=no")
    max_intron = str(params.get("max_intron_len", "200k") or "").strip()
    if max_intron:
        args.extend(["-G", max_intron])
    if alignment_splice_guide_enabled(config) and params.get("junc_bonus") is not None:
        args.extend(["--junc-bonus", str(int(params["junc_bonus"]))])

    extra = tool_extra(config, "minimap2", section="align")
    if extra:
        args.append(extra)
    return " ".join(args)


def cds_calling_module_config(config: dict[str, Any]) -> dict[str, Any]:
    cds_cfg = (config.get("modules") or {}).get("cds_calling")
    return cds_cfg if isinstance(cds_cfg, dict) else {}


def cds_calling_enabled(config: dict[str, Any]) -> bool:
    cds_cfg = cds_calling_module_config(config)
    return bool(cds_cfg.get("enabled", True))


def cds_calling_engine(config: dict[str, Any]) -> str:
    if not cds_calling_enabled(config):
        return "native"
    return str(cds_calling_module_config(config).get("engine", "native") or "native").strip().lower()


def orfanage_binary(config: dict[str, Any]) -> str:
    custom = str(tool_profile(config, "orfanage").get("binary") or "").strip()
    return custom if custom else "orfanage"


def render_orfanage_args(config: dict[str, Any]) -> str:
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


def td2_longorfs_binary(config: dict[str, Any]) -> str:
    custom = str(tool_profile(config, "td2").get("longorfs_binary") or "").strip()
    return custom if custom else "TD2.LongOrfs"


def td2_predict_binary(config: dict[str, Any]) -> str:
    custom = str(tool_profile(config, "td2").get("predict_binary") or "").strip()
    return custom if custom else "TD2.Predict"


def render_td2_longorfs_args(config: dict[str, Any]) -> str:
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


def render_td2_predict_args(config: dict[str, Any]) -> str:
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
