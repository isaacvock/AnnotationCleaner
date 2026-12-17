rule stage0_fastjcc_cohort:
    input:
        gtf=STAGE0_GTF,
        fasta=FASTA_FILE,
        bams=[f"{RESULTS_DIR}/cache/coord_bam/{sid}.bam" for sid in SHORT_RNA_IDS],
        bais=[f"{RESULTS_DIR}/cache/coord_bam/{sid}.bam.bai" for sid in SHORT_RNA_IDS],
        sjs=[sample_sj_path(sid) for sid in SHORT_RNA_IDS],
        quants=[stage_quant_path("stage0", sid) for sid in SHORT_RNA_IDS]
    output:
        manifest=f"{RESULTS_DIR}/jcc/stage0/manifest.tsv",
        cohort_gene=f"{RESULTS_DIR}/jcc/stage0/cohort.gene_jcc.tsv",
        cohort_qc=f"{RESULTS_DIR}/jcc/stage0/cohort.sample_qc.tsv",
        biases=[f"{RESULTS_DIR}/cache/bias_models/{sid}.bias_model.npz" for sid in SHORT_RNA_IDS]
    log:
        f"{RESULTS_DIR}/logs/jcc/stage0_fastjcc.log"
    threads:
        rule_res("fastjcc", "threads", 8)
    resources:
        mem_mb=rule_res("fastjcc", "mem_mb", 16000),
        runtime_min=rule_res("fastjcc", "runtime_min", 120)
    conda:
        workflow_file("envs/annotcleaner.yaml")
    params:
        cli=stage_annotcleaner_cli(),
        cfg=ACTIVE_CONFIGFILE,
        outdir=f"{RESULTS_DIR}/jcc/stage0",
        bias_dir=f"{RESULTS_DIR}/cache/bias_models",
        manifest_rows=lambda wc: [
            "sample\tbam\tquant\tsj\tcondition",
            *[
                "\t".join(
                    [
                        sid,
                        f"{RESULTS_DIR}/cache/coord_bam/{sid}.bam",
                        stage_quant_path("stage0", sid),
                        sample_sj_path(sid),
                        SAMPLE_BY_ID[sid]["condition"],
                    ]
                )
                for sid in SHORT_RNA_IDS
            ],
        ]
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir:q} {params.bias_dir:q} $(dirname {log:q})
        printf '%s\\n' {params.manifest_rows:q} > {output.manifest:q}
        python {params.cli:q} jcc-eval \
            --configfile {params.cfg:q} \
            --stage stage0 \
            --gtf {input.gtf:q} \
            --manifest {output.manifest:q} \
            --outdir {params.outdir:q} \
            --save-bias-dir {params.bias_dir:q} \
            -t {threads} > {log:q} 2>&1
        """


rule cached_stage_fastjcc_cohort:
    input:
        gtf=lambda wc: STAGE_GTF_MAP[wc.stage],
        fasta=FASTA_FILE,
        bams=[f"{RESULTS_DIR}/cache/coord_bam/{sid}.bam" for sid in SHORT_RNA_IDS],
        bais=[f"{RESULTS_DIR}/cache/coord_bam/{sid}.bam.bai" for sid in SHORT_RNA_IDS],
        sjs=[sample_sj_path(sid) for sid in SHORT_RNA_IDS],
        biases=[f"{RESULTS_DIR}/cache/bias_models/{sid}.bias_model.npz" for sid in SHORT_RNA_IDS],
        quants=lambda wc: [stage_quant_path(wc.stage, sid) for sid in SHORT_RNA_IDS]
    output:
        manifest=f"{RESULTS_DIR}/jcc/{{stage}}/manifest.tsv",
        cohort_gene=f"{RESULTS_DIR}/jcc/{{stage}}/cohort.gene_jcc.tsv",
        cohort_qc=f"{RESULTS_DIR}/jcc/{{stage}}/cohort.sample_qc.tsv"
    wildcard_constraints:
        stage="stage1|stage2"
    log:
        f"{RESULTS_DIR}/logs/jcc/{{stage}}_fastjcc.log"
    threads:
        rule_res("fastjcc", "threads", 8)
    resources:
        mem_mb=rule_res("fastjcc", "mem_mb", 16000),
        runtime_min=rule_res("fastjcc", "runtime_min", 120)
    conda:
        workflow_file("envs/annotcleaner.yaml")
    params:
        cli=stage_annotcleaner_cli(),
        cfg=ACTIVE_CONFIGFILE,
        outdir=lambda wc: f"{RESULTS_DIR}/jcc/{wc.stage}",
        coord_bam_dir=f"{RESULTS_DIR}/cache/coord_bam",
        manifest_rows=lambda wc: [
            "sample\tquant\tsj\tbias_model\tcondition",
            *[
                "\t".join(
                    [
                        sid,
                        stage_quant_path(wc.stage, sid),
                        sample_sj_path(sid),
                        f"{RESULTS_DIR}/cache/bias_models/{sid}.bias_model.npz",
                        SAMPLE_BY_ID[sid]["condition"],
                    ]
                )
                for sid in SHORT_RNA_IDS
            ],
        ]
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir:q} $(dirname {log:q})
        printf '%s\\n' {params.manifest_rows:q} > {output.manifest:q}
        python {params.cli:q} jcc-eval \
            --configfile {params.cfg:q} \
            --stage {wildcards.stage:q} \
            --gtf {input.gtf:q} \
            --manifest {output.manifest:q} \
            --outdir {params.outdir:q} \
            --coord-bam-dir {params.coord_bam_dir:q} \
            -t {threads} > {log:q} 2>&1
        """


rule stage2_jcc_posthoc_surgery:
    input:
        gtf=STAGE1_GTF,
        guide=STAGE0_GTF,
        fasta=FASTA_FILE,
        stage1_jcc=f"{RESULTS_DIR}/jcc/stage1/cohort.gene_jcc.tsv",
        digests=[f"{RESULTS_DIR}/cache/bam_digest/{sid}.digest.npz" for sid in SHORT_RNA_IDS],
        biases=[f"{RESULTS_DIR}/cache/bias_models/{sid}.bias_model.npz" for sid in SHORT_RNA_IDS],
        peaks=([PEAKS_CATALOG_JSON] if END_CALLING_ACTIVE else [])
    output:
        gtf=STAGE2_GTF,
        audit=f"{RESULTS_DIR}/audit/stage2_surgery_audit.tsv"
    log:
        f"{RESULTS_DIR}/logs/surgery/stage2_jcc_surgery.log"
    threads:
        rule_res("posthoc_surgery", "threads", 8)
    resources:
        mem_mb=rule_res("posthoc_surgery", "mem_mb", 16000),
        runtime_min=rule_res("posthoc_surgery", "runtime_min", 120)
    conda:
        workflow_file("envs/annotcleaner.yaml")
    params:
        cli=stage_annotcleaner_cli(),
        cfg=ACTIVE_CONFIGFILE,
        digest_dir=f"{RESULTS_DIR}/cache/bam_digest",
        bias_dir=f"{RESULTS_DIR}/cache/bias_models",
        jcc_dir=f"{RESULTS_DIR}/jcc/stage1",
        peaks_arg=(f"--peaks-json '{PEAKS_CATALOG_JSON}'" if END_CALLING_ACTIVE else "")
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.gtf:q}) $(dirname {output.audit:q}) $(dirname {log:q})
        python {params.cli:q} jcc-surgery \
            --configfile {params.cfg:q} \
            --gtf {input.gtf:q} \
            --guide-gtf {input.guide:q} \
            --digest-dir {params.digest_dir:q} \
            --bias-dir {params.bias_dir:q} \
            --stage1-jcc-dir {params.jcc_dir:q} \
            --out-gtf {output.gtf:q} \
            --out-audit {output.audit:q} \
            {params.peaks_arg} > {log:q} 2>&1
        """


rule compile_jcc_trajectory_report:
    input:
        g0=STAGE0_GTF,
        j0=f"{RESULTS_DIR}/jcc/stage0/cohort.gene_jcc.tsv",
        g1=STAGE1_GTF,
        j1=f"{RESULTS_DIR}/jcc/stage1/cohort.gene_jcc.tsv",
        g2=STAGE2_GTF,
        j2=f"{RESULTS_DIR}/jcc/stage2/cohort.gene_jcc.tsv"
    output:
        summary=f"{RESULTS_DIR}/jcc/jcc_trajectory_summary.tsv",
        genes=f"{RESULTS_DIR}/jcc/jcc_gene_trajectories.tsv",
        plot=f"{RESULTS_DIR}/jcc/jcc_trajectory_overview.png"
    log:
        f"{RESULTS_DIR}/logs/jcc/trajectory_report.log"
    threads: 2
    resources:
        mem_mb=8000,
        runtime_min=60
    conda:
        workflow_file("envs/annotcleaner.yaml")
    params:
        cli=stage_annotcleaner_cli(),
        route=ROUTE
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.summary:q}) $(dirname {log:q})
        python {params.cli:q} report-trajectory \
            --stage0-gtf {input.g0:q} \
            --stage0-jcc {input.j0:q} \
            --stage1-gtf {input.g1:q} \
            --stage1-jcc {input.j1:q} \
            --stage2-gtf {input.g2:q} \
            --stage2-jcc {input.j2:q} \
            --route {params.route:q} \
            --out-summary {output.summary:q} \
            --out-genes {output.genes:q} \
            --out-plot {output.plot:q} > {log:q} 2>&1
        """
