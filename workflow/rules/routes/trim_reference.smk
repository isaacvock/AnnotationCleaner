rule route_d_trim_reference:
    input:
        gtf=STAGE0_GTF,
        fasta=FASTA_FILE,
        digests=[
            f"{RESULTS_DIR}/cache/bam_digest/{sid}.digest.npz"
            for sid in sorted(
                set(SHORT_RNA_IDS) | set(LONG_RNA_IDS) | set(END_5P_IDS) | set(END_3P_IDS)
            )
        ],
        peaks=([PEAKS_CATALOG_JSON] if END_CALLING_ACTIVE else [])
    output:
        gtf=STAGE2_GTF,
        audit=f"{RESULTS_DIR}/audit/trim_reference_audit.tsv",
        cds_audit=f"{RESULTS_DIR}/audit/cds_calling_audit.tsv",
        structural_qc=f"{RESULTS_DIR}/audit/structural_classification.tsv"
    log:
        f"{RESULTS_DIR}/logs/trimming/route_d_trim_reference.log"
    threads:
        rule_res("terminal_trimming", "threads", 4)
    resources:
        mem_mb=rule_res("terminal_trimming", "mem_mb", 16000),
        runtime_min=rule_res("terminal_trimming", "runtime_min", 120)
    conda:
        workflow_file("envs/annotcleaner.yaml")
    params:
        cli=stage_annotcleaner_cli(),
        cfg=ACTIVE_CONFIGFILE,
        digest_dir=f"{RESULTS_DIR}/cache/bam_digest",
        peaks_arg=(f"--peaks-json '{PEAKS_CATALOG_JSON}'" if END_CALLING_ACTIVE else "")
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.gtf:q}) $(dirname {output.audit:q}) $(dirname {log:q})
        python {params.cli:q} trim-reference \
            --configfile {params.cfg:q} \
            --gtf {input.gtf:q} \
            --digest-dir {params.digest_dir:q} \
            --out-gtf {output.gtf:q} \
            --out-audit {output.audit:q} \
            --out-cds-audit {output.cds_audit:q} \
            --out-structural-qc {output.structural_qc:q} \
            {params.peaks_arg} > {log:q} 2>&1
        """
