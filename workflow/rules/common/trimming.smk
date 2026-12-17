from params import module_tool_extra, render_tool_params, resource_value, trimming_adapter_params
from samples import optional_pre_trimming_fastq_for_read, pre_trimming_fastq_for_read, unit_layout


if TRIMMING_TOOL == "fastp":
    rule fastp:
        input:
            r1=lambda wildcards: pre_trimming_fastq_for_read(
                SAMPLES, wildcards.unit, "R1", RESULTS_DIR
            ),
            r2=lambda wildcards: optional_pre_trimming_fastq_for_read(
                SAMPLES, wildcards.unit, "R2", RESULTS_DIR
            )
        output:
            r1=f"{RESULTS_DIR}/fastq/trimmed/{{unit}}_R1.fastq.gz",
            r2=f"{RESULTS_DIR}/fastq/trimmed/{{unit}}_R2.fastq.gz",
            html=f"{RESULTS_DIR}/qc/fastp/{{unit}}.html",
            json=f"{RESULTS_DIR}/qc/fastp/{{unit}}.json"
        log:
            f"{RESULTS_DIR}/logs/fastp/{{unit}}.log"
        threads:
            int(resource_value(config, "fastp", "threads", 8))
        resources:
            mem_mb=int(resource_value(config, "fastp", "mem_mb", 8000)),
            runtime_min=int(resource_value(config, "fastp", "runtime_min", 240))
        conda:
            workflow_file("envs/fastp.yaml")
        params:
            layout=lambda wildcards: unit_layout(SAMPLES, wildcards.unit),
            rendered=lambda wildcards: render_tool_params(
                config,
                "fastp",
                overrides=trimming_adapter_params(
                    config,
                    "fastp",
                    unit_layout(SAMPLES, wildcards.unit),
                ),
                module="trimming",
                drop_keys=(
                    ()
                    if unit_layout(SAMPLES, wildcards.unit) == "paired"
                    else ("detect_adapter_for_pe", "adapter_sequence_r2")
                ),
            ),
            extra=lambda wildcards: module_tool_extra(config, "trimming", "fastp")
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.r1:q}) $(dirname {output.html:q}) $(dirname {log:q})
            if [ "{params.layout}" = "paired" ]; then
                fastp {params.rendered} {params.extra} --thread {threads} \
                    --in1 {input.r1:q} --in2 {input.r2:q} \
                    --out1 {output.r1:q} --out2 {output.r2:q} \
                    --html {output.html:q} --json {output.json:q} > {log:q} 2>&1
            else
                fastp {params.rendered} {params.extra} --thread {threads} \
                    --in1 {input.r1:q} --out1 {output.r1:q} \
                    --html {output.html:q} --json {output.json:q} > {log:q} 2>&1
                gzip -c /dev/null > {output.r2:q}
            fi
            """
elif TRIMMING_TOOL == "cutadapt":
    rule cutadapt:
        input:
            r1=lambda wildcards: pre_trimming_fastq_for_read(
                SAMPLES, wildcards.unit, "R1", RESULTS_DIR
            ),
            r2=lambda wildcards: optional_pre_trimming_fastq_for_read(
                SAMPLES, wildcards.unit, "R2", RESULTS_DIR
            )
        output:
            r1=f"{RESULTS_DIR}/fastq/trimmed/{{unit}}_R1.fastq.gz",
            r2=f"{RESULTS_DIR}/fastq/trimmed/{{unit}}_R2.fastq.gz"
        log:
            f"{RESULTS_DIR}/logs/cutadapt/{{unit}}.log"
        threads:
            int(resource_value(config, "cutadapt", "threads", 8))
        resources:
            mem_mb=int(resource_value(config, "cutadapt", "mem_mb", 8000)),
            runtime_min=int(resource_value(config, "cutadapt", "runtime_min", 240))
        conda:
            workflow_file("envs/cutadapt.yaml")
        params:
            layout=lambda wildcards: unit_layout(SAMPLES, wildcards.unit),
            rendered=lambda wildcards: render_tool_params(
                config,
                "cutadapt",
                overrides=trimming_adapter_params(
                    config,
                    "cutadapt",
                    unit_layout(SAMPLES, wildcards.unit),
                ),
                module="trimming",
                drop_keys=(
                    ()
                    if unit_layout(SAMPLES, wildcards.unit) == "paired"
                    else ("adapter_r2", "front_r2", "cut_r2")
                ),
            ),
            extra=lambda wildcards: module_tool_extra(
                config, "trimming", "cutadapt", section="trim"
            )
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.r1:q}) $(dirname {log:q})
            if [ "{params.layout}" = "paired" ]; then
                cutadapt {params.rendered} {params.extra} --cores {threads} \
                    -o {output.r1:q} -p {output.r2:q} {input.r1:q} {input.r2:q} > {log:q} 2>&1
            else
                cutadapt {params.rendered} {params.extra} --cores {threads} \
                    -o {output.r1:q} {input.r1:q} > {log:q} 2>&1
                gzip -c /dev/null > {output.r2:q}
            fi
            """
else:
    raise ValueError(f"Unsupported trimming.tool: {TRIMMING_TOOL}")
