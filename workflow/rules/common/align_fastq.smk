import re

if SHORT_ALIGN_IDS and ALIGN_TRIM_SHORT:
    if SHORT_ALIGN_PE_IDS:
        _PE_REGEX = "|".join(re.escape(sid) for sid in SHORT_ALIGN_PE_IDS)

        rule trim_short_fastq_pe:
            input:
                r1=lambda wc: SAMPLE_BY_ID[wc.sample]["resolved_fastq_1"],
                r2=lambda wc: SAMPLE_BY_ID[wc.sample]["resolved_fastq_2"]
            output:
                r1=temp(f"{RESULTS_DIR}/cache/trimmed_fastq/{{sample}}_R1.fastq.gz"),
                r2=temp(f"{RESULTS_DIR}/cache/trimmed_fastq/{{sample}}_R2.fastq.gz"),
                html=f"{RESULTS_DIR}/qc/fastp/{{sample}}.html",
                json=f"{RESULTS_DIR}/qc/fastp/{{sample}}.json"
            wildcard_constraints:
                sample=_PE_REGEX
            log:
                f"{RESULTS_DIR}/logs/fastp/{{sample}}.log"
            threads:
                rule_res("fastp", "threads", 8)
            resources:
                mem_mb=rule_res("fastp", "mem_mb", 8000),
                runtime_min=rule_res("fastp", "runtime_min", 120)
            conda:
                workflow_file("envs/fastp.yaml")
            params:
                fastp_args=lambda wc: render_fastp_args(config, is_paired=True)
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.r1:q}) $(dirname {output.html:q}) $(dirname {log:q})
                fastp --thread {threads} {params.fastp_args} \
                    --in1 {input.r1:q} --in2 {input.r2:q} \
                    --out1 {output.r1:q} --out2 {output.r2:q} \
                    --html {output.html:q} --json {output.json:q} > {log:q} 2>&1
                """

    if SHORT_ALIGN_SE_IDS:
        _SE_REGEX = "|".join(re.escape(sid) for sid in SHORT_ALIGN_SE_IDS)

        rule trim_short_fastq_se:
            input:
                r1=lambda wc: SAMPLE_BY_ID[wc.sample]["resolved_fastq_1"]
            output:
                r1=temp(f"{RESULTS_DIR}/cache/trimmed_fastq/{{sample}}_R1.fastq.gz"),
                html=f"{RESULTS_DIR}/qc/fastp/{{sample}}.html",
                json=f"{RESULTS_DIR}/qc/fastp/{{sample}}.json"
            wildcard_constraints:
                sample=_SE_REGEX
            log:
                f"{RESULTS_DIR}/logs/fastp/{{sample}}.log"
            threads:
                rule_res("fastp", "threads", 8)
            resources:
                mem_mb=rule_res("fastp", "mem_mb", 8000),
                runtime_min=rule_res("fastp", "runtime_min", 120)
            conda:
                workflow_file("envs/fastp.yaml")
            params:
                fastp_args=lambda wc: render_fastp_args(config, is_paired=False)
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.r1:q}) $(dirname {output.html:q}) $(dirname {log:q})
                fastp --thread {threads} {params.fastp_args} \
                    --in1 {input.r1:q} \
                    --out1 {output.r1:q} \
                    --html {output.html:q} --json {output.json:q} > {log:q} 2>&1
                """


if SHORT_ALIGN_IDS:
    if CONFIGURED_STAR_INDEX:
        STAR_GENOME_DIR = CONFIGURED_STAR_INDEX
        STAR_INDEX_READY = CONFIGURED_STAR_INDEX
    else:
        STAR_GENOME_DIR = f"{RESULTS_DIR}/cache/indices/star"
        STAR_INDEX_READY = f"{RESULTS_DIR}/cache/indices/star/.star_index.done"

        rule build_star_index:
            input:
                fasta=FASTA_FILE,
                gtf=([STAGE0_GTF] if ALIGN_USE_SPLICE_GUIDE else [])
            output:
                marker=touch(STAR_INDEX_READY)
            log:
                f"{RESULTS_DIR}/logs/star/build_star_index.log"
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
                gtf_arg=lambda wc, input: (f"--sjdbGTFfile '{input.gtf[0]}'" if len(input.gtf) > 0 else ""),
                idx_args=render_star_index_args(config, has_gtf=ALIGN_USE_SPLICE_GUIDE)
            shell:
                """
                set -euo pipefail
                mkdir -p {params.genome_dir:q} $(dirname {log:q})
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
                    {params.gtf_arg} {params.idx_args} > {log:q} 2>&1
                """

    _SHORT_ALIGN_REGEX = "|".join(re.escape(sid) for sid in SHORT_ALIGN_IDS)

    rule align_short_fastq_star:
        input:
            idx=STAR_INDEX_READY,
            reads=lambda wc: short_align_fastq_inputs(wc.sample)
        output:
            bam=f"{RESULTS_DIR}/aligned/short/{{sample}}.bam",
            bai=f"{RESULTS_DIR}/aligned/short/{{sample}}.bam.bai",
            sj=f"{RESULTS_DIR}/aligned/short/{{sample}}.SJ.out.tab"
        wildcard_constraints:
            sample=_SHORT_ALIGN_REGEX
        log:
            f"{RESULTS_DIR}/logs/star/align.{{sample}}.log"
        threads:
            rule_res("star", "threads", 16)
        resources:
            mem_mb=rule_res("star", "mem_mb", 48000),
            runtime_min=rule_res("star", "runtime_min", 240)
        conda:
            workflow_file("envs/star.yaml")
        params:
            genome_dir=STAR_GENOME_DIR,
            work_prefix=lambda wc: f"{RESULTS_DIR}/cache/star_work/{wc.sample}/",
            align_args=lambda wc, input: render_star_align_args(
                config, is_gzipped=str(input.reads[0]).endswith(".gz")
            )
        shell:
            """
            set -euo pipefail
            rm -rf {params.work_prefix:q}
            mkdir -p {params.work_prefix:q} $(dirname {output.bam:q}) $(dirname {log:q})
            STAR --runThreadN {threads} \
                --genomeDir {params.genome_dir:q} \
                --readFilesIn {input.reads:q} \
                --outFileNamePrefix {params.work_prefix:q} \
                {params.align_args} > {log:q} 2>&1
            mv -f "{params.work_prefix}Aligned.sortedByCoord.out.bam" {output.bam:q}
            mv -f "{params.work_prefix}SJ.out.tab" {output.sj:q}
            samtools index -@ {threads} {output.bam:q} {output.bai:q} >> {log:q} 2>&1
            rm -rf {params.work_prefix:q}
            """


if LONG_ALIGN_IDS:
    if ALIGN_USE_SPLICE_GUIDE:
        MINIMAP2_JUNC_BED = f"{RESULTS_DIR}/cache/indices/minimap2/splice_guide.bed"

        rule build_minimap2_junc_bed:
            input:
                gtf=STAGE0_GTF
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

    if not CONFIGURED_MINIMAP2_INDEX:
        rule build_minimap2_index:
            input:
                fasta=FASTA_FILE
            output:
                mmi=temp(f"{RESULTS_DIR}/cache/indices/minimap2/genome.{{preset_slug}}.mmi")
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
            ref=lambda wc: (
                CONFIGURED_MINIMAP2_INDEX
                if CONFIGURED_MINIMAP2_INDEX
                else f"{RESULTS_DIR}/cache/indices/minimap2/genome.{minimap2_preset_slug(effective_minimap2_preset(config, SAMPLE_BY_ID[wc.sample]))}.mmi"
            ),
            fq=lambda wc: SAMPLE_BY_ID[wc.sample]["resolved_fastq_1"],
            junc_bed=([MINIMAP2_JUNC_BED] if ALIGN_USE_SPLICE_GUIDE else [])
        output:
            bam=f"{RESULTS_DIR}/aligned/long/{{sample}}.bam",
            bai=f"{RESULTS_DIR}/aligned/long/{{sample}}.bam.bai"
        wildcard_constraints:
            sample=_LONG_ALIGN_REGEX
        log:
            f"{RESULTS_DIR}/logs/minimap2/align.{{sample}}.log"
        threads:
            rule_res("minimap2", "threads", 12)
        resources:
            mem_mb=rule_res("minimap2", "mem_mb", 24000),
            runtime_min=rule_res("minimap2", "runtime_min", 240)
        conda:
            workflow_file("envs/minimap2.yaml")
        params:
            align_args=lambda wc: render_minimap2_align_args(config, SAMPLE_BY_ID[wc.sample]),
            junc_arg=lambda wc, input: (f"--junc-bed '{input.junc_bed[0]}'" if len(input.junc_bed) > 0 else "")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
            sort_t=$(( {threads} > 4 ? 4 : 1 ))
            map_t=$(( {threads} > sort_t ? {threads} - sort_t : 1 ))
            minimap2 -t "$map_t" {params.align_args} {params.junc_arg} \
                {input.ref:q} {input.fq:q} 2> {log:q} \
                | samtools sort -@ "$sort_t" -o {output.bam:q} - >> {log:q} 2>&1
            samtools index -@ {threads} {output.bam:q} {output.bai:q} >> {log:q} 2>&1
            """
