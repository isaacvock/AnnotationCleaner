def _unit_input_bams(wc):
    u = STRINGTIE_UNIT_BY_ID[wc.unit]
    bams = []
    if u["sr_sample"]:
        bams.append(f"{RESULTS_DIR}/cache/coord_bam/{u['sr_sample']}.bam")
    if u["lr_sample"]:
        bams.append(f"{RESULTS_DIR}/cache/coord_bam/{u['lr_sample']}.bam")
    return bams


def _unit_input_bais(wc):
    return [f"{b}.bai" for b in _unit_input_bams(wc)]


def _unit_guide_gtf(wc):
    if not USE_REFERENCE_GUIDE:
        return []
    u = STRINGTIE_UNIT_BY_ID[wc.unit]
    if ASSEMBLY_MODE == "two_stage_lr_then_sr" and u["stage_pass"] == "primary":
        return [f"{RESULTS_DIR}/annotations/lr_preguide.gtf"]
    return [STRINGTIE_GUIDE_GTF]


rule stringtie_assemble_unit:
    input:
        bams=_unit_input_bams,
        bais=_unit_input_bais,
        guide=_unit_guide_gtf,
        ptf=([CALLED_ENDS_PTF] if END_CALLING_ACTIVE else [])
    output:
        gtf=f"{RESULTS_DIR}/assemblies/{{unit}}.gtf"
    wildcard_constraints:
        unit="[^/]+"
    log:
        f"{RESULTS_DIR}/logs/stringtie/assemble.{{unit}}.log"
    threads:
        rule_res("stringtie", "threads", 12)
    resources:
        mem_mb=rule_res("stringtie", "mem_mb", 16000),
        runtime_min=rule_res("stringtie", "runtime_min", 180)
    conda:
        workflow_file("envs/stringtie.yaml")
    params:
        st_bin=lambda wc: stringtie_binary(config),
        st_args=lambda wc: render_stringtie_assembly_args(
            config,
            STRINGTIE_UNIT_BY_ID[wc.unit]["kind"],
            STRINGTIE_UNIT_BY_ID[wc.unit]["strandedness"],
        ),
        guide_arg=lambda wc, input: (f"-G '{input.guide[0]}'" if len(input.guide) > 0 else ""),
        ptf_file=(CALLED_ENDS_PTF if END_CALLING_ACTIVE else "")
    shell:
        """
        set -euo pipefail
        mkdir -p $(dirname {output.gtf:q}) $(dirname {log:q})
        ptf_arg=()
        if [ -n "{params.ptf_file}" ] && [ -s "{params.ptf_file}" ]; then
            ver=$("{params.st_bin}" --version 2>/dev/null | head -n 1 || echo "0.0.0")
            if printf '3.0.4\\n%s\\n' "$ver" | sort -V -C 2>/dev/null; then
                ptf_arg=(--ptf "{params.ptf_file}")
            fi
        fi
        "{params.st_bin}" {params.guide_arg} ${{ptf_arg[@]+"${{ptf_arg[@]}}"}} -p {threads} \
            {params.st_args} -o {output.gtf:q} {input.bams:q} > {log:q} 2>&1
        """


if ASSEMBLY_MODE == "two_stage_lr_then_sr":
    rule merge_longread_preguide:
        input:
            unit_gtfs=[
                f"{RESULTS_DIR}/assemblies/{u['unit_id']}.gtf"
                for u in LR_PREGUIDE_UNITS
            ],
            guide=([STRINGTIE_GUIDE_GTF] if USE_REFERENCE_GUIDE else [])
        output:
            gtf=f"{RESULTS_DIR}/annotations/lr_preguide.gtf",
            report=f"{RESULTS_DIR}/audit/lr_preguide_merge_report.tsv"
        log:
            f"{RESULTS_DIR}/logs/stringtie/merge_lr_preguide.log"
        threads:
            rule_res("merge_assemblies", "threads", 4)
        resources:
            mem_mb=rule_res("merge_assemblies", "mem_mb", 12000),
            runtime_min=rule_res("merge_assemblies", "runtime_min", 120)
        conda:
            workflow_file("envs/annotcleaner.yaml")
        params:
            cli=stage_annotcleaner_cli(),
            cfg=ACTIVE_CONFIGFILE,
            guide_arg=(f"--guide-gtf '{STRINGTIE_GUIDE_GTF}'" if USE_REFERENCE_GUIDE else ""),
            unit_kv=[
                f"{u['unit_id']}={RESULTS_DIR}/assemblies/{u['unit_id']}.gtf"
                for u in LR_PREGUIDE_UNITS
            ]
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.gtf:q}) $(dirname {output.report:q}) $(dirname {log:q})
            python {params.cli:q} merge-assemblies \
                --configfile {params.cfg:q} \
                --unit-gtfs {params.unit_kv:q} \
                {params.guide_arg} \
                --preguide-only \
                --out-gtf {output.gtf:q} \
                --out-merge-report {output.report:q} > {log:q} 2>&1
            """


if MERGER_ENGINE == "stringtie":
    rule stringtie_cli_merge_raw:
        input:
            unit_gtfs=[
                f"{RESULTS_DIR}/assemblies/{u['unit_id']}.gtf"
                for u in PRIMARY_STRINGTIE_UNITS
            ],
            guide=([STRINGTIE_GUIDE_GTF] if USE_REFERENCE_GUIDE else [])
        output:
            gtf=temp(f"{RESULTS_DIR}/assemblies/_stringtie_raw_merged.gtf")
        log:
            f"{RESULTS_DIR}/logs/stringtie/stringtie_cli_merge.log"
        threads:
            rule_res("merge_assemblies", "threads", 4)
        resources:
            mem_mb=rule_res("merge_assemblies", "mem_mb", 12000),
            runtime_min=rule_res("merge_assemblies", "runtime_min", 120)
        conda:
            workflow_file("envs/stringtie.yaml")
        params:
            st_bin=lambda wc: stringtie_binary(config),
            guide_arg=(f"-G '{STRINGTIE_GUIDE_GTF}'" if USE_REFERENCE_GUIDE else ""),
            extra=lambda wc: tool_extra(config, "stringtie", section="merge")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.gtf:q}) $(dirname {log:q})
            "{params.st_bin}" --merge {params.guide_arg} -p {threads} \
                {params.extra} -o {output.gtf:q} {input.unit_gtfs:q} > {log:q} 2>&1
            """

    rule route_b_postprocess_stringtie_merge:
        input:
            merged_raw=f"{RESULTS_DIR}/assemblies/_stringtie_raw_merged.gtf",
            guide=MERGE_BACKBONE_GTF,
            digests=[
                f"{RESULTS_DIR}/cache/bam_digest/{sid}.digest.npz"
                for sid in sorted(set(SHORT_RNA_IDS) | set(LONG_RNA_IDS))
            ],
            peaks=([PEAKS_CATALOG_JSON] if END_CALLING_ACTIVE else [])
        output:
            gtf=STAGE1_GTF,
            report=f"{RESULTS_DIR}/audit/stage1_merge_report.tsv",
            audit=f"{RESULTS_DIR}/audit/stage1_pruning_audit.tsv"
        log:
            f"{RESULTS_DIR}/logs/stringtie/postprocess_merge.log"
        threads:
            rule_res("merge_assemblies", "threads", 4)
        resources:
            mem_mb=rule_res("merge_assemblies", "mem_mb", 12000),
            runtime_min=rule_res("merge_assemblies", "runtime_min", 120)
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
            mkdir -p $(dirname {output.gtf:q}) $(dirname {output.report:q}) $(dirname {log:q})
            python {params.cli:q} merge-assemblies \
                --configfile {params.cfg:q} \
                --unit-gtfs "stringtie_merged={input.merged_raw}" \
                --guide-gtf {input.guide:q} \
                --digest-dir {params.digest_dir:q} \
                --out-gtf {output.gtf:q} \
                --out-merge-report {output.report:q} \
                --out-audit {output.audit:q} \
                {params.peaks_arg} > {log:q} 2>&1
            """
else:
    rule route_b_native_barrier_merge:
        input:
            unit_gtfs=[
                f"{RESULTS_DIR}/assemblies/{u['unit_id']}.gtf"
                for u in PRIMARY_STRINGTIE_UNITS
            ],
            guide=MERGE_BACKBONE_GTF,
            digests=[
                f"{RESULTS_DIR}/cache/bam_digest/{sid}.digest.npz"
                for sid in sorted(set(SHORT_RNA_IDS) | set(LONG_RNA_IDS))
            ],
            peaks=([PEAKS_CATALOG_JSON] if END_CALLING_ACTIVE else [])
        output:
            gtf=STAGE1_GTF,
            report=f"{RESULTS_DIR}/audit/stage1_merge_report.tsv",
            audit=f"{RESULTS_DIR}/audit/stage1_pruning_audit.tsv"
        log:
            f"{RESULTS_DIR}/logs/stringtie/native_barrier_merge.log"
        threads:
            rule_res("merge_assemblies", "threads", 4)
        resources:
            mem_mb=rule_res("merge_assemblies", "mem_mb", 12000),
            runtime_min=rule_res("merge_assemblies", "runtime_min", 120)
        conda:
            workflow_file("envs/annotcleaner.yaml")
        params:
            cli=stage_annotcleaner_cli(),
            cfg=ACTIVE_CONFIGFILE,
            guide_arg=(f"--guide-gtf '{MERGE_BACKBONE_GTF}'" if USE_REFERENCE_GUIDE else ""),
            digest_dir=f"{RESULTS_DIR}/cache/bam_digest",
            peaks_arg=(f"--peaks-json '{PEAKS_CATALOG_JSON}'" if END_CALLING_ACTIVE else ""),
            unit_kv=[
                f"{u['unit_id']}={RESULTS_DIR}/assemblies/{u['unit_id']}.gtf"
                for u in PRIMARY_STRINGTIE_UNITS
            ]
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.gtf:q}) $(dirname {output.report:q}) $(dirname {log:q})
            python {params.cli:q} merge-assemblies \
                --configfile {params.cfg:q} \
                --unit-gtfs {params.unit_kv:q} \
                {params.guide_arg} \
                --digest-dir {params.digest_dir:q} \
                --out-gtf {output.gtf:q} \
                --out-merge-report {output.report:q} \
                --out-audit {output.audit:q} \
                {params.peaks_arg} > {log:q} 2>&1
            """
