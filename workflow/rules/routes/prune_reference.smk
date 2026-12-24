rule route_a_prune_reference_stage1:
    input:
        gtf=STAGE0_GTF,
        digests=[
            f"{RESULTS_DIR}/cache/bam_digest/{sid}.digest.npz"
            for sid in sorted(set(SHORT_RNA_IDS) | set(LONG_RNA_IDS))
        ],
        peaks=([PEAKS_CATALOG_JSON] if END_CALLING_ACTIVE else [])
    output:
        gtf=STAGE1_GTF,
        audit=f"{RESULTS_DIR}/audit/stage1_pruning_audit.tsv",
        bins=f"{RESULTS_DIR}/audit/stage1_exon_bins.tsv"
    log:
        f"{RESULTS_DIR}/logs/pruning/route_a_prune_stage1.log"
    threads:
        rule_res("pruning", "threads", 8)
    resources:
        mem_mb=rule_res("pruning", "mem_mb", 24000),
        runtime_min=rule_res("pruning", "runtime_min", 120)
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
        python {params.cli:q} prune-stage1 \
            --configfile {params.cfg:q} \
            --gtf {input.gtf:q} \
            --digest-dir {params.digest_dir:q} \
            --out-gtf {output.gtf:q} \
            --out-audit {output.audit:q} \
            --out-bins {output.bins:q} \
            {params.peaks_arg} > {log:q} 2>&1
        """
