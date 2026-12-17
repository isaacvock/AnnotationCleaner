import re

from params import (
    configured_star_sa_nbases,
    effective_minimap2_preset,
    minimap2_preset_slug,
    render_minimap2_align_args,
    render_minimap2_index_args,
    render_star_align_args,
    render_star_index_args,
    samtools_sort_mem,
)
from refs import (
    aligner_index_inputs,
    aligner_index_marker,
    aligner_index_prefix,
    configured_index,
    index_requires_build,
    minimap2_index_target,
)
from samples import alignment_fastq_1, alignment_fastq_2, as_space, star_reads_arg


if SHORT_ALIGN_IDS:
    STAR_GENOME_DIR = aligner_index_prefix(config, RESULTS_DIR, "star")

    if index_requires_build(config, "star"):
        rule build_star_index:
            input:
                fasta=FASTA_FILE,
                gtf=([ALIGN_SPLICE_GUIDE_GTF] if ALIGN_SPLICE_GUIDE_GTF else [])
            output:
                marker=touch(aligner_index_marker(config, RESULTS_DIR, "star"))
            log:
                f"{RESULTS_DIR}/logs/star/build_index.log"
            threads:
                rule_res("star_index", "threads", 16)
            resources:
                mem_mb=rule_res("star_index", "mem_mb", 48000),
                runtime_min=rule_res("star_index", "runtime_min", 240)
            conda:
                workflow_file("envs/star.yaml")
            params:
                genome_dir=STAR_GENOME_DIR,
                sa_nbases=configured_star_sa_nbases(config),
                has_gtf=("1" if ALIGN_SPLICE_GUIDE_GTF else "0"),
                gtf_in=ALIGN_SPLICE_GUIDE_GTF,
                idx_args=render_star_index_args(
                    config, has_gtf=bool(ALIGN_SPLICE_GUIDE_GTF)
                )
            shell:
                """
                set -euo pipefail
                mkdir -p {params.genome_dir:q} $(dirname {log:q})
                tmpdir=""
                cleanup() {{
                    if [ -n "$tmpdir" ] && [ -d "$tmpdir" ]; then
                        rm -rf "$tmpdir"
                    fi
                }}
                trap cleanup EXIT

                gtf_args=()
                if [ "{params.has_gtf}" = "1" ]; then
                    gtf_src={params.gtf_in:q}
                    case "$gtf_src" in
                        *.gz)
                            tmpdir=$(mktemp -d)
                            gzip -dc "$gtf_src" > "$tmpdir/splice_guide.gtf"
                            gtf_args=(--sjdbGTFfile "$tmpdir/splice_guide.gtf")
                            ;;
                        *)
                            gtf_args=(--sjdbGTFfile "$gtf_src")
                            ;;
                    esac
                fi

                sa_nb="{params.sa_nbases}"
                if [ -z "$sa_nb" ]; then
                    sa_nb=$(awk '!/^>/ {{bp += length($0)}} END {{if (bp < 64) bp = 64; v = int(log(bp)/log(2)/2 - 1); if (v < 4) v = 4; if (v > 14) v = 14; print v}}' {input.fasta:q})
                fi
                STAR --runMode genomeGenerate \
                    --runThreadN {threads} \
                    --genomeDir {params.genome_dir:q} \
                    --outFileNamePrefix {params.genome_dir:q}/ \
                    --genomeFastaFiles {input.fasta:q} \
                    --genomeSAindexNbases "$sa_nb" \
                    "${{gtf_args[@]}}" {params.idx_args} > {log:q} 2>&1
                """

    _SHORT_ALIGN_REGEX = "|".join(re.escape(sid) for sid in SHORT_ALIGN_IDS)

    rule align_short_fastq_star:
        input:
            idx=aligner_index_inputs(config, RESULTS_DIR, "star"),
            r1=lambda wc: alignment_fastq_1(
                SAMPLES, wc.sample, RESULTS_DIR, ALIGN_TRIM_SHORT
            ),
            r2=lambda wc: alignment_fastq_2(
                SAMPLES, wc.sample, RESULTS_DIR, ALIGN_TRIM_SHORT
            )
        output:
            bam=f"{RESULTS_DIR}/aligned/short/{{sample}}.bam",
            bai=f"{RESULTS_DIR}/aligned/short/{{sample}}.bam.bai",
            sj=f"{RESULTS_DIR}/aligned/short/{{sample}}.SJ.out.tab"
        wildcard_constraints:
            sample=_SHORT_ALIGN_REGEX
        log:
            f"{RESULTS_DIR}/logs/star/{{sample}}.log"
        threads:
            rule_res("star", "threads", 16)
        resources:
            mem_mb=rule_res("star", "mem_mb", 48000),
            runtime_min=rule_res("star", "runtime_min", 240)
        conda:
            workflow_file("envs/star.yaml")
        params:
            genome_dir=STAR_GENOME_DIR,
            reads=lambda wc, input: star_reads_arg(input.r1, input.r2),
            work_prefix=lambda wc: f"{RESULTS_DIR}/cache/star_work/{wc.sample}/",
            align_args=lambda wc, input: render_star_align_args(
                config, is_gzipped=all(str(p).endswith(".gz") for p in input.r1)
            )
        shell:
            """
            set -euo pipefail
            rm -rf {params.work_prefix:q}
            mkdir -p {params.work_prefix:q} $(dirname {output.bam:q}) $(dirname {log:q})
            STAR --runThreadN {threads} \
                --genomeDir {params.genome_dir:q} \
                --readFilesIn {params.reads} \
                --outFileNamePrefix {params.work_prefix:q} \
                {params.align_args} > {log:q} 2>&1
            mv -f "{params.work_prefix}Aligned.sortedByCoord.out.bam" {output.bam:q}
            mv -f "{params.work_prefix}SJ.out.tab" {output.sj:q}
            samtools index -@ {threads} {output.bam:q} {output.bai:q} >> {log:q} 2>&1
            rm -rf {params.work_prefix:q}
            """


if LONG_ALIGN_IDS:
    if ALIGN_SPLICE_GUIDE_GTF:
        MINIMAP2_JUNC_BED = f"{RESULTS_DIR}/reference/minimap2/{GENOME_SLUG}.splice_guide.bed"

        rule build_minimap2_junc_bed:
            input:
                gtf=ALIGN_SPLICE_GUIDE_GTF
            output:
                bed=temp(MINIMAP2_JUNC_BED)
            log:
                f"{RESULTS_DIR}/logs/minimap2/build_junc_bed.log"
            threads: 2
            resources:
                mem_mb=4000,
                runtime_min=30
            conda:
                workflow_file("envs/annotcleaner.yaml")
            params:
                cli=stage_annotcleaner_cli()
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.bed:q}) $(dirname {log:q})
                python {params.cli:q} gtf-to-junc-bed \
                    --gtf {input.gtf:q} \
                    --output {output.bed:q} > {log:q} 2>&1
                """

    if index_requires_build(config, "minimap2"):
        _CFG_MM2_DST = configured_index(config, "minimap2")
        if _CFG_MM2_DST:
            _DEFAULT_LR_SLUG = minimap2_preset_slug(
                effective_minimap2_preset(config, LONG_ALIGN_ROWS[0])
            )

            rule build_configured_minimap2_index:
                input:
                    fasta=FASTA_FILE
                output:
                    mmi=_CFG_MM2_DST
                log:
                    f"{RESULTS_DIR}/logs/minimap2/build_index.configured.log"
                threads:
                    rule_res("minimap2_index", "threads", 8)
                resources:
                    mem_mb=rule_res("minimap2_index", "mem_mb", 24000),
                    runtime_min=rule_res("minimap2_index", "runtime_min", 120)
                conda:
                    workflow_file("envs/minimap2.yaml")
                params:
                    idx_args=render_minimap2_index_args(config, _DEFAULT_LR_SLUG)
                shell:
                    """
                    set -euo pipefail
                    mkdir -p $(dirname {output.mmi:q}) $(dirname {log:q})
                    minimap2 -t {threads} {params.idx_args} -d {output.mmi:q} {input.fasta:q} > {log:q} 2>&1
                    """
        else:
            rule build_minimap2_index:
                input:
                    fasta=FASTA_FILE
                output:
                    mmi=temp(
                        f"{RESULTS_DIR}/reference/minimap2/{GENOME_SLUG}/{GENOME_SLUG}.{{preset_slug}}.mmi"
                    )
                wildcard_constraints:
                    preset_slug="splice|splice_hq|ont_drna"
                log:
                    f"{RESULTS_DIR}/logs/minimap2/build_index.{{preset_slug}}.log"
                threads:
                    rule_res("minimap2_index", "threads", 8)
                resources:
                    mem_mb=rule_res("minimap2_index", "mem_mb", 24000),
                    runtime_min=rule_res("minimap2_index", "runtime_min", 120)
                conda:
                    workflow_file("envs/minimap2.yaml")
                params:
                    idx_args=lambda wc: render_minimap2_index_args(config, wc.preset_slug)
                shell:
                    """
                    set -euo pipefail
                    mkdir -p $(dirname {output.mmi:q}) $(dirname {log:q})
                    minimap2 -t {threads} {params.idx_args} -d {output.mmi:q} {input.fasta:q} > {log:q} 2>&1
                    """

    _LONG_ALIGN_REGEX = "|".join(re.escape(sid) for sid in LONG_ALIGN_IDS)

    rule align_long_fastq_minimap2:
        input:
            ref=lambda wc: minimap2_index_target(
                config,
                RESULTS_DIR,
                minimap2_preset_slug(
                    effective_minimap2_preset(config, SAMPLE_BY_ID[wc.sample])
                ),
            ),
            fq=lambda wc: alignment_fastq_1(
                SAMPLES, wc.sample, RESULTS_DIR, use_trimmed=False
            ),
            junc_bed=([MINIMAP2_JUNC_BED] if ALIGN_SPLICE_GUIDE_GTF else [])
        output:
            bam=f"{RESULTS_DIR}/aligned/long/{{sample}}.bam",
            bai=f"{RESULTS_DIR}/aligned/long/{{sample}}.bam.bai"
        wildcard_constraints:
            sample=_LONG_ALIGN_REGEX
        log:
            f"{RESULTS_DIR}/logs/minimap2/{{sample}}.log"
        threads:
            rule_res("minimap2", "threads", 12)
        resources:
            mem_mb=rule_res("minimap2", "mem_mb", 24000),
            runtime_min=rule_res("minimap2", "runtime_min", 240)
        conda:
            workflow_file("envs/minimap2.yaml")
        params:
            align_args=lambda wc: render_minimap2_align_args(config, SAMPLE_BY_ID[wc.sample]),
            fq_args=lambda wc, input: as_space(input.fq),
            sort_mem=lambda wc: samtools_sort_mem(config),
            junc_arg=lambda wc, input: (
                f"--junc-bed '{input.junc_bed[0]}'" if len(input.junc_bed) > 0 else ""
            )
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
            sort_t=$(( {threads} > 4 ? 4 : 1 ))
            map_t=$(( {threads} > sort_t ? {threads} - sort_t : 1 ))
            minimap2 -t "$map_t" {params.align_args} {params.junc_arg} \
                {input.ref:q} {params.fq_args} 2> {log:q} \
                | samtools sort -@ "$sort_t" -m {params.sort_mem} -o {output.bam:q} - >> {log:q} 2>&1
            samtools index -@ {threads} {output.bam:q} {output.bai:q} >> {log:q} 2>&1
            """
