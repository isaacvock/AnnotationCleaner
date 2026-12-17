# AGENTS.md

## Project Overview

`AnnotationCleaner` v2 is a modular Snakemake + Python/Numba framework for bespoke transcriptome annotation curation, modeled directly on the `SnakeVerse` and `SimVerse` (`schema_version: 2`) configuration architecture and powered by `fastJCC`.

Supported annotation cleaning routes (`route:`):
- `prune_reference` (Route A): Start from an off-the-shelf comprehensive reference (e.g., GENCODE / Ensembl), prune isoforms lacking unique splice-junction or above-intronic-background unique exonic support across biological conditions, and run closed-loop `fastJCC` post-hoc optimization and 5'/3'-end refinement.
- `augment_reference` (Route B): Start from a clean minimal backbone (e.g., MANE / `primary_strict`), augment with StringTie3 (`short_rna`, `long_rna`, or paired `--mix`) and a Conda-pure barrier-protected intron-chain merger (with optional `catalog_gtf` ID/CDS promotion), and run closed-loop `fastJCC` post-hoc surgery.

Every run executes a 3-stage `fastJCC` cohort evaluation loop (`stage0` baseline -> `stage1` pruned/augmented -> `stage2` post-hoc refined) using Bioconda `salmon >= 2.8` genome-BAM projection (`salmon_bam`, or optional `salmon_fastq` / `kallisto`).

Snakemake is the workflow runner. `config/bin/cleanflow.py` only generates, activates, explains, and validates configuration files; never add a custom workflow runner.
