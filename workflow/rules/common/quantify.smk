if QUANT_ENGINE == "salmon_bam":
    rule salmon_genome_bam_quant:
        input:
            bam=f"{RESULTS_DIR}/cache/collated_bam/{{sample}}.collated.bam",
            gtf=lambda wc: STAGE_GTF_MAP[wc.stage],
            fasta=FASTA_FILE
        output:
            quant=f"{RESULTS_DIR}/quant/{{stage}}/{{sample}}/quant.sf"
        wildcard_constraints:
            stage="stage0|stage1|stage2",
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/quant/{{stage}}.{{sample}}.salmon_bam.log"
        threads:
            rule_res("salmon", "threads", 8)
        resources:
            mem_mb=rule_res("salmon", "mem_mb", 16000),
            runtime_min=rule_res("salmon", "runtime_min", 180)
        conda:
            workflow_file("envs/salmon.yaml")
        params:
            outdir=lambda wc: f"{RESULTS_DIR}/quant/{wc.stage}/{wc.sample}",
            libtype=lambda wc: salmon_libtype_arg(config, SAMPLE_BY_ID[wc.sample]),
            flags=lambda wc: render_salmon_quant_flags(config, is_genome_bam=True)
        shell:
            """
            set -euo pipefail
            mkdir -p {params.outdir:q} $(dirname {log:q})
            salmon quant \
                -p {threads} \
                -a {input.bam:q} \
                --annotation {input.gtf:q} \
                --genome {input.fasta:q} \
                -l {params.libtype:q} \
                {params.flags} \
                -o {params.outdir:q} > {log:q} 2>&1
            """

elif QUANT_ENGINE == "salmon_fastq":
    rule extract_stage_transcripts_salmon:
        input:
            gtf=lambda wc: STAGE_GTF_MAP[wc.stage],
            fasta=FASTA_FILE
        output:
            tx_fa=temp(f"{RESULTS_DIR}/cache/salmon_idx/{{stage}}/transcripts.fa"),
            idx_dir=temp(directory(f"{RESULTS_DIR}/cache/salmon_idx/{{stage}}/index"))
        wildcard_constraints:
            stage="stage0|stage1|stage2"
        log:
            f"{RESULTS_DIR}/logs/quant/{{stage}}.salmon_index.log"
        threads:
            rule_res("salmon", "threads", 8)
        resources:
            mem_mb=rule_res("salmon", "mem_mb", 16000),
            runtime_min=rule_res("salmon", "runtime_min", 180)
        conda:
            workflow_file("envs/salmon.yaml")
        params:
            extra=lambda wc: tool_extra(config, "salmon", section="index")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.tx_fa:q}) $(dirname {log:q})
            gffread {input.gtf:q} -g {input.fasta:q} -w {output.tx_fa:q} > {log:q} 2>&1
            salmon index -p {threads} -t {output.tx_fa:q} -i {output.idx_dir:q} {params.extra} >> {log:q} 2>&1
            """

    rule salmon_fastq_quant:
        input:
            idx_dir=f"{RESULTS_DIR}/cache/salmon_idx/{{stage}}/index",
            fq1=lambda wc: SAMPLE_BY_ID[wc.sample]["resolved_fastq_1"]
        output:
            quant=f"{RESULTS_DIR}/quant/{{stage}}/{{sample}}/quant.sf"
        wildcard_constraints:
            stage="stage0|stage1|stage2",
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/quant/{{stage}}.{{sample}}.salmon_fastq.log"
        threads:
            rule_res("salmon", "threads", 8)
        resources:
            mem_mb=rule_res("salmon", "mem_mb", 16000),
            runtime_min=rule_res("salmon", "runtime_min", 180)
        conda:
            workflow_file("envs/salmon.yaml")
        params:
            outdir=lambda wc: f"{RESULTS_DIR}/quant/{wc.stage}/{wc.sample}",
            fq2=lambda wc: SAMPLE_BY_ID[wc.sample]["resolved_fastq_2"],
            libtype=lambda wc: salmon_libtype_arg(config, SAMPLE_BY_ID[wc.sample]),
            flags=lambda wc: render_salmon_quant_flags(config, is_genome_bam=False)
        shell:
            """
            set -euo pipefail
            mkdir -p {params.outdir:q} $(dirname {log:q})
            if [ -n "{params.fq2}" ]; then
                salmon quant -p {threads} -i {input.idx_dir:q} -l {params.libtype:q} \
                    -1 {input.fq1:q} -2 "{params.fq2}" {params.flags} -o {params.outdir:q} > {log:q} 2>&1
            else
                salmon quant -p {threads} -i {input.idx_dir:q} -l {params.libtype:q} \
                    -r {input.fq1:q} {params.flags} -o {params.outdir:q} > {log:q} 2>&1
            fi
            """

elif QUANT_ENGINE == "kallisto":
    rule build_stage_kallisto_index:
        input:
            gtf=lambda wc: STAGE_GTF_MAP[wc.stage],
            fasta=FASTA_FILE
        output:
            tx_fa=temp(f"{RESULTS_DIR}/cache/kallisto_idx/{{stage}}/transcripts.fa"),
            idx=temp(f"{RESULTS_DIR}/cache/kallisto_idx/{{stage}}/transcripts.kidx")
        wildcard_constraints:
            stage="stage0|stage1|stage2"
        log:
            f"{RESULTS_DIR}/logs/quant/{{stage}}.kallisto_index.log"
        threads:
            rule_res("kallisto", "threads", 8)
        resources:
            mem_mb=rule_res("kallisto", "mem_mb", 16000),
            runtime_min=rule_res("kallisto", "runtime_min", 180)
        conda:
            workflow_file("envs/kallisto.yaml")
        params:
            extra=lambda wc: tool_extra(config, "kallisto", section="index")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.tx_fa:q}) $(dirname {log:q})
            gffread {input.gtf:q} -g {input.fasta:q} -w {output.tx_fa:q} > {log:q} 2>&1
            kallisto index -t {threads} -i {output.idx:q} {params.extra} {output.tx_fa:q} >> {log:q} 2>&1
            """

    rule kallisto_fastq_quant:
        input:
            idx=f"{RESULTS_DIR}/cache/kallisto_idx/{{stage}}/transcripts.kidx",
            fq1=lambda wc: SAMPLE_BY_ID[wc.sample]["resolved_fastq_1"]
        output:
            quant=f"{RESULTS_DIR}/quant/{{stage}}/{{sample}}/abundance.tsv"
        wildcard_constraints:
            stage="stage0|stage1|stage2",
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/quant/{{stage}}.{{sample}}.kallisto.log"
        threads:
            rule_res("kallisto", "threads", 8)
        resources:
            mem_mb=rule_res("kallisto", "mem_mb", 16000),
            runtime_min=rule_res("kallisto", "runtime_min", 180)
        conda:
            workflow_file("envs/kallisto.yaml")
        params:
            outdir=lambda wc: f"{RESULTS_DIR}/quant/{wc.stage}/{wc.sample}",
            fq2=lambda wc: SAMPLE_BY_ID[wc.sample]["resolved_fastq_2"],
            flen=lambda wc: int((tool_profile(config, "kallisto").get("params") or {}).get("single_fragment_length", 200)),
            fsd=lambda wc: int((tool_profile(config, "kallisto").get("params") or {}).get("single_fragment_sd", 30)),
            strand_flag=lambda wc: (
                "--rf-stranded"
                if SAMPLE_BY_ID[wc.sample]["strandedness"] == "reverse"
                else ("--fr-stranded" if SAMPLE_BY_ID[wc.sample]["strandedness"] == "forward" else "")
            ),
            extra=lambda wc: tool_extra(config, "kallisto", section="quant")
        shell:
            """
            set -euo pipefail
            mkdir -p {params.outdir:q} $(dirname {log:q})
            if [ -n "{params.fq2}" ]; then
                kallisto quant -t {threads} -i {input.idx:q} -o {params.outdir:q} \
                    {params.strand_flag} {params.extra} {input.fq1:q} "{params.fq2}" > {log:q} 2>&1
            else
                kallisto quant -t {threads} -i {input.idx:q} -o {params.outdir:q} \
                    --single -l {params.flen} -s {params.fsd} {params.strand_flag} {params.extra} {input.fq1:q} > {log:q} 2>&1
            fi
            """
