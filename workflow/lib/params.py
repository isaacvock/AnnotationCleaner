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
