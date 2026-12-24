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
        stage="stage1a|stage1|stage2"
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


if ROUTE != "trim_reference" and CDS_ENGINE == "native":
    rule stage2_jcc_posthoc_surgery:
        input:
            gtf=STAGE1_GTF,
            guide=MERGE_BACKBONE_GTF,
            fasta=FASTA_FILE,
            stage1_jcc=f"{RESULTS_DIR}/jcc/stage1/cohort.gene_jcc.tsv",
            digests=[f"{RESULTS_DIR}/cache/bam_digest/{sid}.digest.npz" for sid in SHORT_RNA_IDS],
            biases=[f"{RESULTS_DIR}/cache/bias_models/{sid}.bias_model.npz" for sid in SHORT_RNA_IDS],
            peaks=([PEAKS_CATALOG_JSON] if END_CALLING_ACTIVE else [])
        output:
            gtf=STAGE2_GTF,
            audit=f"{RESULTS_DIR}/audit/stage2_surgery_audit.tsv",
            cds_audit=f"{RESULTS_DIR}/audit/cds_calling_audit.tsv",
            structural_qc=f"{RESULTS_DIR}/audit/structural_classification.tsv"
        log:
            f"{RESULTS_DIR}/logs/surgery/stage2_jcc_surgery.log"
        threads:
            rule_res("posthoc_surgery", "threads", 8)
        resources:
            mem_mb=rule_res("posthoc_surgery", "mem_mb", 24000),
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
                --out-cds-audit {output.cds_audit:q} \
                --out-structural-qc {output.structural_qc:q} \
                {params.peaks_arg} > {log:q} 2>&1
            """
elif ROUTE != "trim_reference":
    _STAGE2_POST_SURGERY_GTF = f"{RESULTS_DIR}/cache/stage2/01_post_surgery.gtf"
    _STAGE2_ORF_TEMPLATES_GTF = f"{RESULTS_DIR}/cache/stage2/01_orfanage_templates.gtf"
    _STAGE2_ORF_OUT_GTF = f"{RESULTS_DIR}/cache/stage2/02_orfanage_cds.gtf"
    _STAGE2_TD2_CAND_FA = (
        f"{RESULTS_DIR}/cache/stage2/01_td2_candidates.fa"
        if CDS_ENGINE == "td2"
        else f"{RESULTS_DIR}/cache/stage2/02_td2_candidates.fa"
    )
    _STAGE2_TD2_PEP = f"{RESULTS_DIR}/cache/stage2/03_td2_predictions.pep"

    rule stage2_jcc_posthoc_surgery:
        input:
            gtf=STAGE1_GTF,
            guide=MERGE_BACKBONE_GTF,
            fasta=FASTA_FILE,
            stage1_jcc=f"{RESULTS_DIR}/jcc/stage1/cohort.gene_jcc.tsv",
            digests=[f"{RESULTS_DIR}/cache/bam_digest/{sid}.digest.npz" for sid in SHORT_RNA_IDS],
            biases=[f"{RESULTS_DIR}/cache/bias_models/{sid}.bias_model.npz" for sid in SHORT_RNA_IDS],
            peaks=([PEAKS_CATALOG_JSON] if END_CALLING_ACTIVE else [])
        output:
            gtf=_STAGE2_POST_SURGERY_GTF,
            audit=f"{RESULTS_DIR}/audit/stage2_surgery_audit.tsv",
            templates=([_STAGE2_ORF_TEMPLATES_GTF] if CDS_ENGINE in {"orfanage", "orfanage_then_td2"} else []),
            td2_fa=([_STAGE2_TD2_CAND_FA] if CDS_ENGINE == "td2" else [])
        log:
            f"{RESULTS_DIR}/logs/surgery/stage2_jcc_surgery.log"
        threads:
            rule_res("posthoc_surgery", "threads", 8)
        resources:
            mem_mb=rule_res("posthoc_surgery", "mem_mb", 24000),
            runtime_min=rule_res("posthoc_surgery", "runtime_min", 120)
        conda:
            workflow_file("envs/annotcleaner.yaml")
        params:
            cli=stage_annotcleaner_cli(),
            cfg=ACTIVE_CONFIGFILE,
            digest_dir=f"{RESULTS_DIR}/cache/bam_digest",
            bias_dir=f"{RESULTS_DIR}/cache/bias_models",
            jcc_dir=f"{RESULTS_DIR}/jcc/stage1",
            peaks_arg=(f"--peaks-json '{PEAKS_CATALOG_JSON}'" if END_CALLING_ACTIVE else ""),
            tmpl_arg=(
                f"--out-orfanage-templates '{_STAGE2_ORF_TEMPLATES_GTF}'"
                if CDS_ENGINE in {"orfanage", "orfanage_then_td2"}
                else ""
            ),
            td2_arg=(
                f"--out-td2-fasta '{_STAGE2_TD2_CAND_FA}'"
                if CDS_ENGINE == "td2"
                else ""
            )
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
                --prepare-external-cds \
                --out-gtf {output.gtf:q} \
                --out-audit {output.audit:q} \
                {params.tmpl_arg} \
                {params.td2_arg} \
                {params.peaks_arg} > {log:q} 2>&1
            """

    if CDS_ENGINE in {"orfanage", "orfanage_then_td2"}:
        rule stage2_cds_orfanage:
            input:
                gtf=_STAGE2_POST_SURGERY_GTF,
                templates=_STAGE2_ORF_TEMPLATES_GTF,
                fasta=FASTA_FILE
            output:
                gtf=_STAGE2_ORF_OUT_GTF
            log:
                f"{RESULTS_DIR}/logs/cds/orfanage.log"
            threads:
                rule_res("orfanage", "threads", 8)
            resources:
                mem_mb=rule_res("orfanage", "mem_mb", 12000),
                runtime_min=rule_res("orfanage", "runtime_min", 60)
            conda:
                workflow_file("envs/orfanage.yaml")
            params:
                orf_bin=lambda wc: orfanage_binary(config),
                orf_args=lambda wc: render_orfanage_args(config)
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.gtf:q}) $(dirname {log:q})
                if grep -q $'\\tCDS\\t' {input.templates:q} 2>/dev/null; then
                    "{params.orf_bin}" \
                        --reference {input.fasta:q} \
                        --query {input.gtf:q} \
                        --output {output.gtf:q} \
                        --threads {threads} \
                        {params.orf_args} \
                        {input.templates:q} > {log:q} 2>&1
                else
                    cp -f {input.gtf:q} {output.gtf:q}
                    echo "No coding template transcripts present; skipping ORFanage." > {log:q}
                fi
                """

    if CDS_ENGINE == "orfanage_then_td2":
        rule stage2_prepare_td2_after_orfanage:
            input:
                gtf=_STAGE2_POST_SURGERY_GTF,
                guide=MERGE_BACKBONE_GTF,
                orfanage_gtf=_STAGE2_ORF_OUT_GTF,
                fasta=FASTA_FILE
            output:
                td2_fa=_STAGE2_TD2_CAND_FA
            log:
                f"{RESULTS_DIR}/logs/cds/prepare_td2_fasta.log"
            threads: 2
            resources:
                mem_mb=8000,
                runtime_min=30
            conda:
                workflow_file("envs/annotcleaner.yaml")
            params:
                cli=stage_annotcleaner_cli(),
                cfg=ACTIVE_CONFIGFILE
            shell:
                """
                set -euo pipefail
                mkdir -p $(dirname {output.td2_fa:q}) $(dirname {log:q})
                python {params.cli:q} prepare-td2-fasta \
                    --configfile {params.cfg:q} \
                    --gtf {input.gtf:q} \
                    --guide-gtf {input.guide:q} \
                    --orfanage-gtf {input.orfanage_gtf:q} \
                    --out-td2-fasta {output.td2_fa:q} > {log:q} 2>&1
                """

    if CDS_ENGINE in {"td2", "orfanage_then_td2"}:
        rule stage2_cds_td2:
            input:
                td2_fa=_STAGE2_TD2_CAND_FA
            output:
                pep=_STAGE2_TD2_PEP
            log:
                f"{RESULTS_DIR}/logs/cds/td2.log"
            threads:
                rule_res("td2", "threads", 8)
            resources:
                mem_mb=rule_res("td2", "mem_mb", 16000),
                runtime_min=rule_res("td2", "runtime_min", 120)
            conda:
                workflow_file("envs/td2.yaml")
            params:
                lo_bin=lambda wc: td2_longorfs_binary(config),
                pr_bin=lambda wc: td2_predict_binary(config),
                lo_args=lambda wc: render_td2_longorfs_args(config),
                pr_args=lambda wc: render_td2_predict_args(config),
                work_dir=f"{RESULTS_DIR}/cache/stage2/td2_work"
            shell:
                """
                set -euo pipefail
                wdir={params.work_dir:q}
                rm -rf "$wdir"
                mkdir -p "$wdir" $(dirname {output.pep:q}) $(dirname {log:q})
                fa_abs=$(realpath {input.td2_fa:q})
                pep_abs=$(realpath -m {output.pep:q})
                log_abs=$(realpath -m {log:q})
                : > "$log_abs"
                if [ ! -s "$fa_abs" ]; then
                    : > "$pep_abs"
                else
                    (
                        cd "$wdir"
                        "{params.lo_bin}" -t "$fa_abs" -O "$wdir" {params.lo_args} -@ {threads} >> "$log_abs" 2>&1
                        if [ -s "$wdir/longest_orfs.pep" ]; then
                            "{params.pr_bin}" -t "$fa_abs" -O "$wdir" {params.pr_args} >> "$log_abs" 2>&1
                        fi
                    )
                    fa_base=$(basename "$fa_abs")
                    if [ -f "$wdir/${{fa_base}}.TD2.pep" ]; then
                        cp -f "$wdir/${{fa_base}}.TD2.pep" "$pep_abs"
                    else
                        : > "$pep_abs"
                    fi
                fi
                """

    rule stage2_finalize_external_cds_and_qc:
        input:
            gtf=_STAGE2_POST_SURGERY_GTF,
            guide=MERGE_BACKBONE_GTF,
            fasta=FASTA_FILE,
            digests=[f"{RESULTS_DIR}/cache/bam_digest/{sid}.digest.npz" for sid in SHORT_RNA_IDS],
            peaks=([PEAKS_CATALOG_JSON] if END_CALLING_ACTIVE else []),
            orfanage_gtf=([_STAGE2_ORF_OUT_GTF] if CDS_ENGINE in {"orfanage", "orfanage_then_td2"} else []),
            td2_pep=([_STAGE2_TD2_PEP] if CDS_ENGINE in {"td2", "orfanage_then_td2"} else [])
        output:
            gtf=STAGE2_GTF,
            cds_audit=f"{RESULTS_DIR}/audit/cds_calling_audit.tsv",
            structural_qc=f"{RESULTS_DIR}/audit/structural_classification.tsv"
        log:
            f"{RESULTS_DIR}/logs/surgery/stage2_finalize_cds_qc.log"
        threads: 4
        resources:
            mem_mb=16000,
            runtime_min=60
        conda:
            workflow_file("envs/annotcleaner.yaml")
        params:
            cli=stage_annotcleaner_cli(),
            cfg=ACTIVE_CONFIGFILE,
            digest_dir=f"{RESULTS_DIR}/cache/bam_digest",
            peaks_arg=(f"--peaks-json '{PEAKS_CATALOG_JSON}'" if END_CALLING_ACTIVE else ""),
            orf_arg=(
                f"--orfanage-gtf '{_STAGE2_ORF_OUT_GTF}'"
                if CDS_ENGINE in {"orfanage", "orfanage_then_td2"}
                else ""
            ),
            td2_arg=(
                f"--td2-pep '{_STAGE2_TD2_PEP}'"
                if CDS_ENGINE in {"td2", "orfanage_then_td2"}
                else ""
            )
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.gtf:q}) $(dirname {output.cds_audit:q}) $(dirname {log:q})
            python {params.cli:q} finalize-stage2 \
                --configfile {params.cfg:q} \
                --gtf {input.gtf:q} \
                --guide-gtf {input.guide:q} \
                --digest-dir {params.digest_dir:q} \
                {params.peaks_arg} \
                {params.orf_arg} \
                {params.td2_arg} \
                --out-gtf {output.gtf:q} \
                --out-cds-audit {output.cds_audit:q} \
                --out-structural-qc {output.structural_qc:q} > {log:q} 2>&1
            """


if JCC_EVAL_ACTIVE:
    rule compile_jcc_trajectory_report:
        input:
            g0=STAGE0_GTF,
            j0=f"{RESULTS_DIR}/jcc/stage0/cohort.gene_jcc.tsv",
            g1a=([STAGE1A_PRUNED_GTF] if SCORE_PRUNED_STAGE_JCC else []),
            j1a=([f"{RESULTS_DIR}/jcc/stage1a/cohort.gene_jcc.tsv"] if SCORE_PRUNED_STAGE_JCC else []),
            g1=([] if ROUTE == "trim_reference" else [STAGE1_GTF]),
            j1=([] if ROUTE == "trim_reference" else [f"{RESULTS_DIR}/jcc/stage1/cohort.gene_jcc.tsv"]),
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
            route=ROUTE,
            stage1a_args=(
                f"--stage1a-gtf '{STAGE1A_PRUNED_GTF}' --stage1a-jcc '{RESULTS_DIR}/jcc/stage1a/cohort.gene_jcc.tsv'"
                if SCORE_PRUNED_STAGE_JCC
                else ""
            ),
            stage1_args=(
                ""
                if ROUTE == "trim_reference"
                else f"--stage1-gtf '{STAGE1_GTF}' --stage1-jcc '{RESULTS_DIR}/jcc/stage1/cohort.gene_jcc.tsv'"
            )
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.summary:q}) $(dirname {log:q})
            python {params.cli:q} report-trajectory \
                --stage0-gtf {input.g0:q} \
                --stage0-jcc {input.j0:q} \
                {params.stage1a_args} \
                {params.stage1_args} \
                --stage2-gtf {input.g2:q} \
                --stage2-jcc {input.j2:q} \
                --route {params.route:q} \
                --out-summary {output.summary:q} \
                --out-genes {output.genes:q} \
                --out-plot {output.plot:q} > {log:q} 2>&1
            """
