if END_CALLING_ACTIVE:
    rule call_five_and_three_prime_ends:
        input:
            gtf=STAGE0_GTF,
            fasta=FASTA_FILE,
            bams=[
                f"{RESULTS_DIR}/cache/coord_bam/{sid}.bam"
                for sid in END_DIGEST_SAMPLE_IDS
            ],
            bais=[
                f"{RESULTS_DIR}/cache/coord_bam/{sid}.bam.bai"
                for sid in END_DIGEST_SAMPLE_IDS
            ],
            digests=[
                f"{RESULTS_DIR}/cache/bam_digest/{sid}.digest.npz"
                for sid in END_DIGEST_SAMPLE_IDS
            ]
        output:
            json=PEAKS_CATALOG_JSON,
            tsv=f"{RESULTS_DIR}/audit/end_peaks_called.tsv",
            ptf=CALLED_ENDS_PTF,
            gtf=f"{RESULTS_DIR}/annotations/end_features.gtf"
        log:
            f"{RESULTS_DIR}/logs/ends/call_ends.log"
        threads:
            rule_res("end_calling", "threads", 4)
        resources:
            mem_mb=rule_res("end_calling", "mem_mb", 12000),
            runtime_min=rule_res("end_calling", "runtime_min", 120)
        conda:
            workflow_file("envs/annotcleaner.yaml")
        params:
            cli=stage_annotcleaner_cli(),
            cfg=ACTIVE_CONFIGFILE,
            digest_dir=f"{RESULTS_DIR}/cache/bam_digest",
            coord_bam_dir=f"{RESULTS_DIR}/cache/coord_bam"
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.json:q}) $(dirname {output.tsv:q}) $(dirname {output.gtf:q}) $(dirname {log:q})
            python {params.cli:q} call-ends \
                --configfile {params.cfg:q} \
                --gtf {input.gtf:q} \
                --digest-dir {params.digest_dir:q} \
                --coord-bam-dir {params.coord_bam_dir:q} \
                --out-catalog-json {output.json:q} \
                --out-peaks-tsv {output.tsv:q} \
                --out-ptf {output.ptf:q} \
                --out-features-gtf {output.gtf:q} > {log:q} 2>&1
            """
