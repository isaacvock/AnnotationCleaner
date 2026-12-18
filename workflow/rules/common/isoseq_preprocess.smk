import re
import shlex

from params import (
    isoseq_ccs_chunks,
    isoseq_preprocess_module_config,
    render_isoseq_refine_args,
    render_lima_isoseq_args,
    render_pbccs_args,
    render_skera_args,
)
from refs import resolve_ref_path
from samples import (
    effective_row_pacbio_stage,
    isoseq_preprocess_units,
    pacbio_sra_bam_path,
    pacbio_sra_units,
    row_has_pacbio_sra,
    sample_by_unit,
)

ISOSEQ_UNITS = isoseq_preprocess_units(SAMPLES)
PACBIO_SRA_UNITS = pacbio_sra_units(SAMPLES)
ISOSEQ_STAGE_BY_UNIT = {
    u: effective_row_pacbio_stage(sample_by_unit(SAMPLES, u)) for u in ISOSEQ_UNITS
}
SUBREADS_UNITS = [u for u in ISOSEQ_UNITS if ISOSEQ_STAGE_BY_UNIT[u] == "subreads"]
CCS_CHUNKS = isoseq_ccs_chunks(config)

_ISO_CFG = isoseq_preprocess_module_config(config)
_RAW_PRIMERS = str(_ISO_CFG.get("primers_fasta", "auto") or "auto").strip()
if _RAW_PRIMERS.lower() in {"", "auto", "standard", "isoseq_standard"}:
    RESOLVED_ISOSEQ_PRIMERS_FASTA = workflow_file("resources/primers/isoseq_standard.fasta")
elif _RAW_PRIMERS.lower() == "isoseq_v2":
    RESOLVED_ISOSEQ_PRIMERS_FASTA = workflow_file("resources/primers/isoseq_v2_primers_12.fasta")
else:
    _p_fa = resolve_ref_path(config, _RAW_PRIMERS)
    RESOLVED_ISOSEQ_PRIMERS_FASTA = _p_fa.as_posix() if _p_fa is not None else _RAW_PRIMERS

_RAW_KINNEX = str(_ISO_CFG.get("kinnex_adapters_fasta", "auto") or "auto").strip()
BUNDLED_MAS8_FASTA = workflow_file("resources/primers/mas8_primers.fasta")
BUNDLED_MAS16_FASTA = workflow_file("resources/primers/mas16_primers.fasta")
if _RAW_KINNEX.lower() in {"", "auto"}:
    CUSTOM_KINNEX_FASTA = ""
elif _RAW_KINNEX.lower() == "mas8":
    CUSTOM_KINNEX_FASTA = BUNDLED_MAS8_FASTA
elif _RAW_KINNEX.lower() == "mas16":
    CUSTOM_KINNEX_FASTA = BUNDLED_MAS16_FASTA
else:
    _k_fa = resolve_ref_path(config, _RAW_KINNEX)
    CUSTOM_KINNEX_FASTA = _k_fa.as_posix() if _k_fa is not None else _RAW_KINNEX


def _pacbio_unit_source_bam(unit: str) -> str:
    row = sample_by_unit(SAMPLES, unit)
    if row_has_pacbio_sra(row):
        return pacbio_sra_bam_path(row, RESULTS_DIR)
    return row["resolved_pacbio_bam"]


def _refine_stage_arg(unit: str) -> str:
    row = sample_by_unit(SAMPLES, unit)
    if ISOSEQ_STAGE_BY_UNIT[unit] == "subreads":
        # After ccs + pbmerge, allow run-refine to auto-detect standard HiFi vs Kinnex MAS8/MAS16
        return "auto"
    declared = row.get("pacbio_stage", "").strip().lower()
    return declared if declared and declared != "auto" else "auto"


if PACBIO_SRA_UNITS:
    _PB_SRA_REGEX = "|".join(re.escape(u) for u in PACBIO_SRA_UNITS)

    rule download_pacbio_sra_bam:
        output:
            bam=temp(f"{RESULTS_DIR}/cache/isoseq/sra_bam/{{unit}}.raw.bam")
        wildcard_constraints:
            unit=_PB_SRA_REGEX
        log:
            f"{RESULTS_DIR}/logs/isoseq/fetch_sra_bam.{{unit}}.log"
        threads:
            rule_res("pacbio_sra_bam", "threads", 4)
        resources:
            mem_mb=rule_res("pacbio_sra_bam", "mem_mb", 8000),
            runtime_min=rule_res("pacbio_sra_bam", "runtime_min", 240)
        conda:
            workflow_file("envs/isoseq.yaml")
        params:
            prep=workflow_file("annotcleaner/pacbio_prep.py"),
            acc=lambda wc: sample_by_unit(SAMPLES, wc.unit).get("sra_id", "")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
            python {params.prep:q} fetch-sra-bam \
                --accession {params.acc:q} \
                --output {output.bam:q} > {log:q} 2>&1
            """


if SUBREADS_UNITS:
    _PB_SUB_REGEX = "|".join(re.escape(u) for u in SUBREADS_UNITS)

    rule stage_pacbio_subreads_pbi:
        input:
            bam=lambda wc: _pacbio_unit_source_bam(wc.unit)
        output:
            bam=temp(f"{RESULTS_DIR}/cache/isoseq/staged/{{unit}}.subreads.bam"),
            pbi=temp(f"{RESULTS_DIR}/cache/isoseq/staged/{{unit}}.subreads.bam.pbi")
        wildcard_constraints:
            unit=_PB_SUB_REGEX
        log:
            f"{RESULTS_DIR}/logs/isoseq/stage_pbi.{{unit}}.log"
        threads: 1
        resources:
            mem_mb=4000,
            runtime_min=60
        conda:
            workflow_file("envs/isoseq.yaml")
        params:
            prep=workflow_file("annotcleaner/pacbio_prep.py")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
            python {params.prep:q} stage-pbindex \
                --input-bam {input.bam:q} \
                --output-bam {output.bam:q} > {log:q} 2>&1
            """

    rule run_pacbio_ccs_chunk:
        input:
            bam=f"{RESULTS_DIR}/cache/isoseq/staged/{{unit}}.subreads.bam",
            pbi=f"{RESULTS_DIR}/cache/isoseq/staged/{{unit}}.subreads.bam.pbi"
        output:
            bam=temp(
                f"{RESULTS_DIR}/cache/isoseq/ccs_chunks/{{unit}}.chunk_{{chunk}}_of_{CCS_CHUNKS}.ccs.bam"
            )
        wildcard_constraints:
            unit=_PB_SUB_REGEX,
            chunk=r"\d+"
        log:
            f"{RESULTS_DIR}/logs/isoseq/ccs.{{unit}}.chunk_{{chunk}}_of_{CCS_CHUNKS}.log"
        threads:
            rule_res("pbccs", "threads", 12)
        resources:
            mem_mb=rule_res("pbccs", "mem_mb", 16000),
            runtime_min=rule_res("pbccs", "runtime_min", 240)
        conda:
            workflow_file("envs/isoseq.yaml")
        params:
            ccs_args=render_pbccs_args(config),
            n_chunks=CCS_CHUNKS
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
            ccs --chunk "{wildcards.chunk}/{params.n_chunks}" \
                -j {threads} \
                {params.ccs_args} \
                {input.bam:q} {output.bam:q} > {log:q} 2>&1
            """

    rule merge_pacbio_ccs_chunks:
        input:
            chunks=lambda wc: [
                f"{RESULTS_DIR}/cache/isoseq/ccs_chunks/{wc.unit}.chunk_{i}_of_{CCS_CHUNKS}.ccs.bam"
                for i in range(1, CCS_CHUNKS + 1)
            ]
        output:
            bam=temp(f"{RESULTS_DIR}/cache/isoseq/hifi/{{unit}}.hifi.bam"),
            pbi=temp(f"{RESULTS_DIR}/cache/isoseq/hifi/{{unit}}.hifi.bam.pbi")
        wildcard_constraints:
            unit=_PB_SUB_REGEX
        log:
            f"{RESULTS_DIR}/logs/isoseq/merge_ccs.{{unit}}.log"
        threads:
            rule_res("isoseq_refine", "threads", 8)
        resources:
            mem_mb=rule_res("isoseq_refine", "mem_mb", 16000),
            runtime_min=rule_res("isoseq_refine", "runtime_min", 120)
        conda:
            workflow_file("envs/isoseq.yaml")
        params:
            n_chunks=CCS_CHUNKS
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
            if [ "{params.n_chunks}" -eq 1 ]; then
                cp -f {input.chunks[0]:q} {output.bam:q}
            else
                pbmerge -o {output.bam:q} {input.chunks:q} > {log:q} 2>&1
            fi
            pbindex {output.bam:q} >> {log:q} 2>&1
            """


if ISOSEQ_UNITS:
    _PB_ALL_REGEX = "|".join(re.escape(u) for u in ISOSEQ_UNITS)

    rule preprocess_pacbio_isoseq_unit:
        input:
            bam=lambda wc: (
                f"{RESULTS_DIR}/cache/isoseq/hifi/{wc.unit}.hifi.bam"
                if ISOSEQ_STAGE_BY_UNIT[wc.unit] == "subreads"
                else _pacbio_unit_source_bam(wc.unit)
            ),
            primers=RESOLVED_ISOSEQ_PRIMERS_FASTA,
            mas8=BUNDLED_MAS8_FASTA,
            mas16=BUNDLED_MAS16_FASTA,
            custom_kinnex=([CUSTOM_KINNEX_FASTA] if CUSTOM_KINNEX_FASTA else [])
        output:
            fq=f"{RESULTS_DIR}/fastq/isoseq/{{unit}}.flnc.fastq.gz",
            summary=f"{RESULTS_DIR}/audit/isoseq/{{unit}}.preprocess_summary.json"
        wildcard_constraints:
            unit=_PB_ALL_REGEX
        log:
            f"{RESULTS_DIR}/logs/isoseq/refine.{{unit}}.log"
        threads:
            rule_res("isoseq_refine", "threads", 8)
        resources:
            mem_mb=rule_res("isoseq_refine", "mem_mb", 16000),
            runtime_min=rule_res("isoseq_refine", "runtime_min", 120)
        conda:
            workflow_file("envs/isoseq.yaml")
        params:
            prep=workflow_file("annotcleaner/pacbio_prep.py"),
            stage=lambda wc: _refine_stage_arg(wc.unit),
            custom_kinnex=shlex.quote(CUSTOM_KINNEX_FASTA),
            skera_args=shlex.quote(render_skera_args(config)),
            lima_args=shlex.quote(render_lima_isoseq_args(config)),
            refine_args=shlex.quote(render_isoseq_refine_args(config))
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.fq:q}) $(dirname {output.summary:q}) $(dirname {log:q})
            python {params.prep:q} run-refine \
                --input-bam {input.bam:q} \
                --stage={params.stage:q} \
                --primers-fasta {input.primers:q} \
                --mas8-fasta {input.mas8:q} \
                --mas16-fasta {input.mas16:q} \
                --custom-kinnex-fasta={params.custom_kinnex} \
                --skera-args={params.skera_args} \
                --lima-args={params.lima_args} \
                --refine-args={params.refine_args} \
                --out-fastq-gz {output.fq:q} \
                --out-summary-json {output.summary:q} \
                -t {threads} > {log:q} 2>&1
            """
