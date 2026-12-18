rule normalize_reference_gtf:
    input:
        gtf=PRIMARY_GTF
    output:
        gtf=STAGE0_GTF
    log:
        f"{RESULTS_DIR}/logs/reference/normalize_reference.log"
    threads: 2
    resources:
        mem_mb=8000,
        runtime_min=60
    conda:
        workflow_file("envs/annotcleaner.yaml")
    params:
        cli=stage_annotcleaner_cli()
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.gtf:q}) $(dirname {log:q})
        python {params.cli:q} normalize-reference \
            --gtf {input.gtf:q} \
            --output {output.gtf:q} > {log:q} 2>&1
        """


rule prepare_coord_bam:
    input:
        bam=lambda wc: sample_source_bam(wc.sample),
        bai=lambda wc: sample_source_bai_inputs(wc.sample)
    output:
        bam=f"{RESULTS_DIR}/cache/coord_bam/{{sample}}.bam",
        bai=f"{RESULTS_DIR}/cache/coord_bam/{{sample}}.bam.bai"
    wildcard_constraints:
        sample="[^/]+"
    log:
        f"{RESULTS_DIR}/logs/bam_prep/prepare_coord_bam.{{sample}}.log"
    threads:
        rule_res("samtools_sort", "threads", 8)
    resources:
        mem_mb=rule_res("samtools_sort", "mem_mb", 16000),
        runtime_min=rule_res("samtools_sort", "runtime_min", 180)
    conda:
        workflow_file("envs/samtools.yaml")
    params:
        sort_mem=lambda wc: samtools_sort_mem(config),
        extra=lambda wc: tool_extra(config, "samtools", section="sort")
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
        src_bam=$(realpath {input.bam:q})
        if samtools view -H "$src_bam" 2>>{log:q} | grep -q "SO:coordinate"; then
            ln -sf "$src_bam" {output.bam:q}
            if [ -f "${{src_bam}}.bai" ] && [ ! "$src_bam" -nt "${{src_bam}}.bai" ]; then
                ln -sf "${{src_bam}}.bai" {output.bai:q}
            else
                samtools index -@ {threads} {output.bam:q} {output.bai:q} >> {log:q} 2>&1
            fi
        else
            samtools sort -@ {threads} -m {params.sort_mem} {params.extra} \
                -o {output.bam:q} "$src_bam" >> {log:q} 2>&1
            samtools index -@ {threads} {output.bam:q} {output.bai:q} >> {log:q} 2>&1
        fi
        """


if QUANT_ENGINE == "salmon_bam":
    rule collate_bam_for_salmon:
        input:
            bam=lambda wc: sample_source_bam(wc.sample)
        output:
            bam=temp(f"{RESULTS_DIR}/cache/collated_bam/{{sample}}.collated.bam")
        wildcard_constraints:
            sample="[^/]+"
        log:
            f"{RESULTS_DIR}/logs/bam_prep/collate_bam.{{sample}}.log"
        threads:
            rule_res("samtools_collate", "threads", 8)
        resources:
            mem_mb=rule_res("samtools_collate", "mem_mb", 16000),
            runtime_min=rule_res("samtools_collate", "runtime_min", 180)
        conda:
            workflow_file("envs/samtools.yaml")
        params:
            extra=lambda wc: tool_extra(config, "samtools", section="collate")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
            if samtools view -H {input.bam:q} 2>>{log:q} | grep -Eq "SO:queryname|GO:query"; then
                cp -f {input.bam:q} {output.bam:q}
            else
                tmp_pref="{output.bam}.tmp"
                samtools collate -@ {threads} {params.extra} -o {output.bam:q} {input.bam:q} "$tmp_pref" >> {log:q} 2>&1
            fi
            """


rule build_sample_bam_digest:
    input:
        bam=f"{RESULTS_DIR}/cache/coord_bam/{{sample}}.bam",
        bai=f"{RESULTS_DIR}/cache/coord_bam/{{sample}}.bam.bai"
    output:
        npz=f"{RESULTS_DIR}/cache/bam_digest/{{sample}}.digest.npz",
        sj=f"{RESULTS_DIR}/cache/bam_digest/{{sample}}.sj.tsv"
    wildcard_constraints:
        sample="[^/]+"
    log:
        f"{RESULTS_DIR}/logs/bam_digest/{{sample}}.log"
    threads:
        rule_res("bam_digest", "threads", 8)
    resources:
        mem_mb=rule_res("bam_digest", "mem_mb", 16000),
        runtime_min=rule_res("bam_digest", "runtime_min", 180)
    conda:
        workflow_file("envs/annotcleaner.yaml")
    params:
        cli=stage_annotcleaner_cli(),
        strand=lambda wc: SAMPLE_BY_ID[wc.sample]["strandedness"],
        ends_arg=lambda wc: (
            ""
            if (END_CALLING_ACTIVE and wc.sample in END_DIGEST_SAMPLE_IDS)
            else "--no-ends"
        )
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.npz:q}) $(dirname {log:q})
        python {params.cli:q} bam-digest \
            --bam {input.bam:q} \
            --sample-id {wildcards.sample:q} \
            --strandedness {params.strand:q} \
            {params.ends_arg} \
            --out-npz {output.npz:q} \
            --out-sj {output.sj:q} \
            -t {threads} > {log:q} 2>&1
        """
