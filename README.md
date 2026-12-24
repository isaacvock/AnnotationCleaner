# AnnotationCleaner

AnnotationCleaner is a Snakemake pipeline that builds or cleans a transcript isoform annotation tailored to your RNA-seq dataset. Standard reference annotations (such as full GENCODE or Ensembl) contain thousands of isoforms that are unexpressed in any given cell type, while *de novo* or guided transcriptome assemblers like StringTie often introduce overextended 3' UTRs, readthrough fusions, and unsupported splice combinations. Both issues degrade isoform quantification and downstream analyses. AnnotationCleaner addresses this by combining cohort-level read-support filtering, optional StringTie3 assembly and 5'/3'-end data integration, and closed-loop annotation quality scoring powered by [`fastJCC`](https://github.com/isaacvock/fastJCC).

## What's New in v2

**AnnotationCleaner v2 is a complete ground-up rewrite and expansion of the original pipeline.** Configuration files from v1 are not compatible with v2; existing users should initialize a fresh run configuration as shown below.

Major additions and improvements in v2 include:

1. **Four distinct cleaning strategies**:
   - **Prune an existing comprehensive reference (`prune_reference`)**: Start from an off-the-shelf annotation like full GENCODE and remove isoforms whose unique splice junctions or unique exonic regions lack support above intronic pre-mRNA background across your biological conditions.
   - **Augment a minimal clean reference (`augment_reference`)**: Start from a high-confidence minimal reference (such as MANE Select or a strict primary-isoform GTF), assemble expressed isoforms with StringTie3 from short and/or long reads, and merge across samples while blocking multi-gene readthrough chimeras.
   - **Prune a comprehensive reference, then augment (`prune_then_augment`)**: Start from a comprehensive reference (such as full GENCODE), prune unsupported isoforms and silent-gene noise first, and pass the expressed pruned annotation to StringTie3 (`-G`) to discover novel isoforms without bloating StringTie's guide graph—automatically promoting any re-assembled reference splice chains back to their official IDs and verified `CDS`.
   - **Trim terminal UTRs on a fixed reference (`trim_reference`)**: Start from a 1-isoform-per-gene or fixed reference (such as MANE Select) and strictly preserve 100% of genes, transcript IDs, splice chains, and `CDS` coordinates—trimming terminal 3' UTRs (and 5' UTRs when orthogonal 5'-end evidence is provided) inward only on well-powered genes using short-read, long-read, and/or 5'/3'-end sequencing while leaving low-coverage and full-length isoforms untouched.
2. **Three-stage JCC scoring and automated post-hoc refinement**: Uses [`fastJCC`](https://github.com/isaacvock/fastJCC) to score Junction Coverage Compatibility (JCC) on (a) your initial reference, (b) the pruned or StringTie-augmented annotation, and (c) the final annotation after targeted cleanup of UTR overextensions and discordant isoforms—only keeping post-hoc edits at loci where compatibility improves.
3. **5'-end, 3'-end, and optional long-read 3'-end calling**: Supply dedicated 5'-end (e.g., CAGE, STRIPE-seq, RAMPAGE) and/or 3'-end (e.g., QuantSeq, 3'-READS, PAS-seq) libraries—or optionally use poly(A)/PAS-validated long-read 3' ends with chemistry-specific rules (`ont_drna`, `isoseq`, `ont_cdna`, or `use_long_read_ends: false` to disable)—to anchor transcript ends and annotate alternative TSS/APA isoforms without truncating long distal 3' UTRs supported by short reads.
4. **Built-in CDS calling, structural isoform classification, and splice-artifact filtering**: Calls coding sequences (`CDS` + UTRs + 50-nt NMD status) on novel isoforms via a self-contained 4-tier caller by default—or optionally via [`ORFanage`](https://github.com/alevar/ORFanage) and/or [`TD2`](https://github.com/Markusjsommer/TD2)—screens novel junctions for RT-switching, micro-intron, and non-canonical splice artifacts, rescues expressed `catalog_gtf` loci when assembled transfrags are fragmented, and writes a full SQANTI3-style structural classification table.
5. **Substantially faster execution**: Scans each BAM once and quantifies isoforms directly from genome BAMs with Salmon (`>= 2.8`), eliminating slow `featureCounts` passes and R post-processing bottlenecks.

---

## Inputs

1. **Aligned BAM files, local FASTQ files, and/or NCBI SRA accessions** from one or more samples/conditions (you can freely mix BAMs, local FASTQs, and SRA accessions in the same sample sheet, and group multi-lane or multi-run inputs for one biological sample using `unit_id`):
   - Short-read RNA-seq (`short_rna`), plus optional long-read RNA-seq (`long_rna`), 5'-end sequencing (`end_5p`), and/or 3'-end sequencing (`end_3p`).
   - Any sample provided via `sra_id` is downloaded automatically with `fasterq-dump`, short/5'/3' reads are trimmed (`fastp` or `cutadapt`) and aligned with `STAR`, long reads are aligned with `minimap2` using splice-junction guidance, and samples with an existing `bam` path are taken as-is.
2. **Genome FASTA file** (`.fa` / `.fasta`).
3. **Starting reference annotation** (`.gtf`), plus an optional comprehensive **`catalog_gtf`** when running `augment_reference`.

---

## Quickstart

Below are the minimal commands needed to set up, configure, and run AnnotationCleaner on a new dataset. Each step is explained in more detail in the [Detailed Guide](#detailed-guide) below.

```bash
###
# 1. ONE-TIME SETUP: CREATE SNAKEMAKE ENVIRONMENT & CLONE REPO
###
mamba create -n snakemake -c conda-forge -c bioconda snakemake pyyaml
conda activate snakemake

git clone https://github.com/isaacvock/AnnotationCleaner.git

###
# 2. SET UP A WORKING DIRECTORY FOR YOUR DATASET
###
mkdir my_annotation_project
cd my_annotation_project
cp -r /path/to/AnnotationCleaner/workflow ./
cp -r /path/to/AnnotationCleaner/config ./

###
# 3. INITIALIZE A RUN CONFIGURATION
#    (See `python config/bin/cleanflow.py list routes` for all options)
###
python config/bin/cleanflow.py init-run \
  --route augment_reference \
  --recipe clean_sr \
  --genome hg38 \
  --run-name my_cohort

###
# 4. EDIT YOUR SAMPLE SHEET & REFERENCE PATHS
#    - Fill in sample BAM, FASTQ, or SRA inputs & conditions in: config/samples/my_cohort.tsv
#    - Fill in genome FASTA & GTF paths in:                   config/references/hg38.yaml
#    - (Optional) Review run options in:                      config/runs/my_cohort.yaml
###

###
# 5. VALIDATE & RUN PIPELINE
###
python config/bin/cleanflow.py validate
snakemake --cores all --use-conda --rerun-triggers mtime --show-failed-logs
```

---

## Detailed Guide

### 1. Installing Conda/Mamba and Deploying the Pipeline

AnnotationCleaner installs all of its bioinformatics dependencies (StringTie3, Salmon, Samtools, `fastJCC`, etc.) automatically per rule via Conda/Mamba. If you do not yet have Mamba/Miniforge installed, follow the [Miniforge installation instructions](https://github.com/conda-forge/miniforge), then create a small environment with Snakemake and PyYAML:

```bash
mamba create -n snakemake -c conda-forge -c bioconda snakemake pyyaml
conda activate snakemake
```

You can either run directly inside a cloned `AnnotationCleaner` repository or copy its `workflow/` and `config/` folders into a separate project directory as shown in the Quickstart (copying locally avoids intermittent GitHub `429 Too Many Requests` errors that can occur with remote `snakedeploy` workflows).

### 2. Choosing a Route and Initializing Configuration (`cleanflow.py`)

Rather than putting every possible option for every workflow into one giant `config.yaml`, AnnotationCleaner includes a small configuration helper (`config/bin/cleanflow.py`) that generates a clean set of editable config files for the specific strategy you want to run.

First, pick one of the four cleaning routes and a matching recipe:

| Route | Recipe | Starting `gtf` | When to Use |
| :--- | :--- | :--- | :--- |
| `prune_reference` | `comprehensive_sr` | Full GENCODE / Ensembl | Remove unsupported isoforms from a standard reference using short-read RNA-seq and refine discordant loci with `fastJCC`. |
| `prune_reference` | `comprehensive_with_ends` | Full GENCODE / Ensembl | Same as above, plus 5'-end (`end_5p`) and/or 3'-end (`end_3p`) data to refine TSS and 3' UTR ends. |
| `augment_reference` | `clean_sr` | MANE / strict primary GTF | Augment a clean minimal reference with short-read StringTie3, optional `catalog_gtf` ID/CDS rescue, and `fastJCC` cleanup. |
| `augment_reference` | `clean_lr_or_mix` | MANE / strict primary GTF | Augment a clean minimal reference using long-read (`-L`) or paired short+long (`--mix`) StringTie3 and `fastJCC` cleanup. |
| `augment_reference` | `clean_multimodal` | MANE / strict primary GTF | Combine short/long RNA-seq assembly, 5'-end and/or 3'-end peak calling, `catalog_gtf` rescue, and `fastJCC` cleanup. |
| `prune_then_augment` | `prune_augment_sr` | Full GENCODE / Ensembl | Prune unsupported isoforms from a comprehensive reference first, then augment expressed loci with short-read StringTie3 and `fastJCC` cleanup. |
| `prune_then_augment` | `prune_augment_lr_or_mix` | Full GENCODE / Ensembl | Prune a comprehensive reference using pooled short/long evidence, then augment with long-read (`-L`) or paired (`--mix`) StringTie3 and `fastJCC` cleanup. |
| `prune_then_augment` | `prune_augment_multimodal` | Full GENCODE / Ensembl | Prune a comprehensive reference, then run full multimodal StringTie3 augmentation with short/long RNA-seq, 5'/3'-end calling, and `fastJCC` cleanup. |
| `trim_reference` | `mane_sr` | MANE / fixed 1-isoform GTF | Strictly preserve all transcripts, splice chains, and `CDS`s 1-to-1; trim well-powered overextended 3' UTRs using short-read RNA-seq + 2-stage `fastJCC` QC. |
| `trim_reference` | `mane_lr_or_mix` | MANE / fixed 1-isoform GTF | Strictly 1-to-1 UTR trimming using long-read RNA-seq alone or paired with short-read RNA-seq (with short-read distal-3'-UTR guard). |
| `trim_reference` | `mane_multimodal` | MANE / fixed 1-isoform GTF | Strictly 1-to-1 UTR trimming combining any subset of 5'-end, 3'-end, long-read, and/or short-read sequencing evidence. |

You can list all routes and recipes from the terminal at any time:

```bash
python config/bin/cleanflow.py list routes
python config/bin/cleanflow.py list recipes --route prune_reference
python config/bin/cleanflow.py list recipes --route augment_reference
python config/bin/cleanflow.py list recipes --route prune_then_augment
python config/bin/cleanflow.py list recipes --route trim_reference
```

Initializing a run:

```bash
python config/bin/cleanflow.py init-run \
  --route prune_reference \
  --recipe comprehensive_sr \
  --genome hg38 \
  --run-name gencode_pruned
```

creates (or reuses) five files under `config/`:

```text
config/samples/gencode_pruned.tsv   Your sample IDs, conditions, assay roles, and BAM paths
config/references/hg38.yaml         Paths to your genome FASTA, starting GTF, and optional catalog_gtf
config/runs/gencode_pruned.yaml     Complete settings and resource requests for this run
config/tools/<tool>.yaml            Advanced CLI settings for StringTie, Salmon, Kallisto, and Samtools
config/config.yaml                  Pointer recording which run in config/runs/ is currently active
```

Because `config/references/` and `config/tools/` are shared across runs while `config/runs/<run>.yaml` and `config/samples/<run>.tsv` are per-run, you can initialize multiple runs in the same project directory (for example, comparing `prune_reference` against `augment_reference` on the same cohort) without re-entering reference paths. Switch which run Snakemake targets with:

```bash
python config/bin/cleanflow.py activate-run <run_name>
python config/bin/cleanflow.py add-tool <tool_name>
```

### 3. Editing Your Sample Sheet and Reference File

#### `config/samples/<run_name>.tsv`

Replace the template rows in `config/samples/<run_name>.tsv` with your dataset's BAM paths, local FASTQ paths, and/or SRA run accessions (all three can be mixed in one run, and multi-lane FASTQs or multiple SRA runs belonging to the same biological `sample_id` are merged automatically at alignment/quantification when given distinct `unit_id` values). Paths can be absolute or relative to your working directory:

| Column | Required | Description |
| :--- | :---: | :--- |
| `sample_id` | Yes | Biological sample identifier. |
| `unit_id` | No | Lane or sequencing run unit label (e.g., `L001`, `run1`, `run2`). Optional when there is one row per `sample_id`; use distinct `unit_id` values across multiple rows to combine multiple FASTQ lanes or SRA runs into a single `sample_id`. |
| `condition` | Yes | Biological group label (e.g., `WT`, `KO`, `day0`, `day14`). Used so condition-specific isoforms are preserved even if absent in other groups. |
| `assay_role` | Yes | `short_rna`, `long_rna`, `end_5p`, or `end_3p`. |
| `bam` | One of `bam`, `pacbio_bam`, `fastq_1`, or `sra_id` | Path to a pre-aligned genomic BAM file (taken as-is; sorted/indexed automatically if needed). Leave blank to align from `pacbio_bam`, `fastq_1`, or `sra_id`. |
| `pacbio_bam`, `pacbio_stage` | One of `bam`, `pacbio_bam`, `fastq_1`, or `sra_id` | Unaligned PacBio movie BAM (`subreads.bam`, `hifi_reads.bam`, Kinnex concatenated `hifi_reads.bam`, or `flnc.bam`) for `long_rna` rows. `pacbio_stage` (`auto` by default, or `subreads`, `hifi`, `kinnex_mas8`, `kinnex_mas16`, `flnc`) auto-detects the input stage from local BAMs and runs `[ccs --chunk] -> [skera] -> lima -> isoseq refine` before `minimap2 -ax splice:hq -uf -y`. |
| `fastq_1`, `fastq_2` | One of `bam`, `pacbio_bam`, `fastq_1`, or `sra_id` | Local FASTQ file(s) (`fastq_2` for paired-end short reads; leave `fastq_2` blank for single-end or `long_rna`). Aligned automatically with `STAR` (`short_rna`/`end_5p`/`end_3p`) or `minimap2` (`long_rna`) whenever `bam` is blank. |
| `sra_id`, `sra_layout` | One of `bam`, `pacbio_bam`, `fastq_1`, or `sra_id` | NCBI SRA run accession (e.g., `SRR000001`) and layout (`single` or `paired`; defaults to `single` if blank). Downloaded via `fasterq-dump` by default, or when paired with an explicit `pacbio_stage` (`subreads`, `hifi`, `kinnex_mas8`, `kinnex_mas16`) fetches the original submitted PacBio `.bam` from EBI ENA / NCBI for `isoseq_preprocess`. |
| `strandedness` | Yes | `reverse` (dUTP/TruSeq; R2 is sense), `forward` (R1 is sense; typical for QuantSeq FWD / CAGE / direct RNA), `unstranded`, or `auto`. |
| `pair_group` | No | Give a `short_rna` sample and a `long_rna` sample the same label (e.g., `rep1`) to assemble them jointly with `stringtie --mix`. |
| `sj_tab` | No | Optional STAR `SJ.out.tab` file; if left blank, splice junctions are counted directly from the BAM. |
| `long_read_preset` | No | Optional per-sample `minimap2` preset override for `long_rna` FASTQ/SRA inputs (`splice`, `splice:hq` for PacBio HiFi/Kinnex, or `ont_drna`). |
| `notes` | No | Optional free-text notes. |

#### `config/references/<genome>.yaml`

Fill in your genome files:

- **`fasta`** *(required)*: Genome sequence FASTA used for alignment, Salmon bias modeling, `fastJCC`, coding-sequence verification, and 5'/3'-end internal-priming checks.
- **`gtf`** *(required)*: Your starting GTF (a comprehensive reference like full GENCODE for `prune_reference` and `prune_then_augment`, or a clean minimal reference like MANE Select for `augment_reference`).
- **`catalog_gtf`** *(optional; recommended for `augment_reference`, automatic in `prune_then_augment`)*: Path to a comprehensive reference GTF (e.g., full GENCODE). Used automatically to guide `STAR` and `minimap2` splice-junction alignment indexing when building indices, and whenever StringTie assembles a novel multi-exon transcript whose splice-junction chain matches an isoform in `catalog_gtf`, AnnotationCleaner promotes it from a generic `MSTRG` ID to its official `ENST` ID, `ENSG` gene, gene symbol, and verified coding sequence while keeping data-supported 5'/3' UTR ends. In `prune_then_augment`, `catalog_gtf` defaults automatically to your unpruned starting `gtf` when left blank.
- **`indexes.star` / `indexes.minimap2`** *(optional)*: Existing pre-built STAR genome directory or `minimap2` `.mmi` index (or destination path where AnnotationCleaner should build and save the index). Leave blank to build automatically under `results/<run_name>/reference/` when FASTQ or SRA samples need alignment.

### 4. Key Options in `config/runs/<run_name>.yaml`

Most defaults in `config/runs/<run_name>.yaml` work well out of the box. The options most commonly adjusted are:

- **FASTQ/SRA trimming and alignment (`modules.trimming` & `modules.alignment`)**:
  - When any sample row omits `bam` and supplies `fastq_1` or `sra_id`, short-read / 5'-end / 3'-end reads are trimmed via `modules.trimming` (`tool`: `fastp` or `cutadapt`; `adapters.mode`: `auto`, `sequences`, or `none`) and aligned with two-pass `STAR` (`twopassMode: Basic` by default in `config/tools/star.yaml`), while `long_rna` reads are aligned with `minimap2` (`long_read_preset`: `splice`, `splice:hq`, or `ont_drna`). By default (`splice_guide_source: auto`), both `STAR` and `minimap2` build their splice-junction guides from `reference.catalog_gtf` when provided (falling back to `reference.gtf`, or set `splice_guide_source: reference_gtf` to force the starting GTF).
- **PacBio Iso-Seq & Kinnex preprocessing (`modules.isoseq_preprocess`)**:
  - Automatically activates whenever a `long_rna` sample row supplies `pacbio_bam` (or `sra_id` with an explicit `pacbio_stage`). Auto-detects `subreads`, `kinnex_mas8`, `kinnex_mas16`, `hifi`, or `flnc` on local BAMs, runs parallel chunked `ccs` (`ccs_chunks: 8`) on subreads, optional `skera split` on Kinnex concatemers, `lima --isoseq --peek-guess` using bundled NEB/Clontech/Iso-Seq v2 primers (`primers_fasta: auto` or custom FASTA), and `isoseq refine` (`require_polya: true`), preserving pre-trim poly(A) tail lengths as `pt:i:` BAM tags into `minimap2 -ax splice:hq -uf -y`.
- **How unexpressed genes are handled (`modules.pruning.unexpressed_genes`)**:
  - `keep_canonical` *(default in `prune_reference` and `prune_then_augment`)*: For genes with zero expression in your cohort, keeps a single canonical isoform (prioritizing `MANE_Select` / `Ensembl_canonical` / longest `CDS`) and removes secondary isoforms. In `prune_then_augment`, silent genes are omitted from the active guide passed to `stringtie -G` (`stage1a_active_guide.gtf`) so stray reads do not light up unexpressed templates, and their single canonical placeholder is re-attached during assembly merging.
  - `keep_all`: Leaves completely unexpressed genes untouched and only prunes unsupported isoforms within expressed genes.
  - `drop`: Removes unexpressed genes entirely for a strictly expressed-only GTF.
- **StringTie assembly mode (`modules.assembly.mode`, for `augment_reference` and `prune_then_augment`)**:
  - `short_only`, `long_only`, `mixed` / `auto` (uses `stringtie --mix` whenever `short_rna` and `long_rna` rows share a `pair_group`), or `two_stage_lr_then_sr` (builds a long-read guide first, then runs short-read assembly).
- **Optional 4-stage JCC scoring in `prune_then_augment` (`modules.jcc_evaluation.score_pruned_stage`)**:
  - Defaults to `false` (scores Stage 0 initial reference, Stage 1 pruned + StringTie3, and Stage 2 JCC-refined final with zero extra quantification passes). Set `score_pruned_stage: true` to also run Salmon + `fastJCC` on the intermediate `stage1a_pruned.gtf` and generate a 4-stage trajectory summary and plot separating the JCC gain from pruning vs. StringTie3 augmentation.
- **Long-read 3'-end calling (`modules.end_calling`)**:
  - When `use_long_read_ends: true`, primary long-read 3' ends are filtered using chemistry-specific poly(A) and PAS rules (`long_read_chemistry`: `auto`, `ont_drna`, `isoseq`, or `ont_cdna`), linked directly to their full multi-intron splice chains, and guarded by paired short-read coverage (`attribution.short_read_utr_guard: true`) so PCR/RT length dropout cannot truncate expressed distal 3' UTRs. Set `use_long_read_ends: false` if you do not want `long_rna` treated like a 3'-end assay at all.
- **Coding sequence / ORF calling (`modules.cds_calling.engine`)**:
  - `native` *(default)*: Self-contained 4-tier caller (exact splice-chain transfer, canonical start-codon projection, shared-exon reading-frame projection for alternative 5' promoters, and *ab initio* coding-potential calling on novel genes).
  - `orfanage`, `td2`, or `orfanage_then_td2`: Run [`ORFanage`](https://github.com/alevar/ORFanage) for reference-guided frame projection and/or [`TD2`](https://github.com/Markusjsommer/TD2) for *de novo* coding ORF prediction (installed automatically via Conda when selected).
- **Quantification engine (`modules.quantification.engine`)**:
  - `salmon_bam` *(default)*: Quantifies directly from genome BAMs using Salmon (`>= 2.8`), requiring no FASTQs or transcriptome index builds. `salmon_fastq` and `kallisto` are also supported if FASTQs are supplied in the sample sheet.
- **Rule threads and memory (`resources`)**:
  - Adjust per-rule `threads`, `mem_mb`, and `runtime_min` at the bottom of `config/runs/<run_name>.yaml` to match your machine or cluster profile.

### 5. Validating and Running the Pipeline

Before launching Snakemake, inspect the active configuration and catch missing paths or mismatched settings early:

```bash
python config/bin/cleanflow.py explain
python config/bin/cleanflow.py validate
snakemake --dry-run
```

Then run the workflow:

```bash
snakemake --cores all --use-conda --rerun-triggers mtime --show-failed-logs
```

*(On Snakemake 9+, `--software-deployment-method conda` is equivalent to `--use-conda`.)*

---

## Output Files

All outputs for a run are written under `results/<run_name>/`:

- **`annotations/final_cleaned.gtf`**: Your final cleaned annotation—complete with `gene`, `transcript`, `exon`, verified `CDS`, and UTR features—ready for downstream tools such as `fastq2EZbakR`, Salmon, RSEM, or STAR.
- **`annotations/stage0_reference.gtf` & `annotations/stage1_candidate.gtf`** *(plus `stage1a_pruned.gtf` and `stage1a_active_guide.gtf` in `prune_then_augment`)*: Normalized starting reference (`stage0`), intermediate pruned guide (`stage1a` in `prune_then_augment`), and intermediate annotation after pruning or StringTie augmentation (`stage1`), saved so you can inspect changes at any locus in IGV.
- **`annotations/end_features.gtf`** *(when 5'/3'-end calling is enabled)*: Called `TSS` and `3UTR` peak intervals with summit positions and read counts.
- **`jcc/jcc_trajectory_overview.png`**: Four-panel diagnostic plot comparing Stage 0, Stage 1, and Stage 2 across your cohort (overall JCC distribution, counts of `WARN`/`FAIL` loci, unannotated splice-junction leakage, and per-gene before/after improvements from Stage-2 post-hoc refinement).
- **`jcc/jcc_trajectory_summary.tsv` & `jcc/jcc_gene_trajectories.tsv`**: Cohort-wide summary metrics across all three stages and a per-gene table tracking how each spliced gene's JCC score and status (`PASS`, `CONSTITUTIVE_WARN`, `CONSTITUTIVE_FAIL`, `CONDITION_SPECIFIC_FLAG`) changed from Stage 0 to Stage 2.
- **`jcc/stage{0,1,2}/`**: Full [`fastJCC`](https://github.com/isaacvock/fastJCC) cohort and per-sample gene/junction diagnostic tables for each stage.
- **`audit/`**: Transparent per-transcript and per-gene logs recording why every change was made:
  - `stage1_pruning_audit.tsv`: Which transcripts were kept or pruned in Stage 1 and why.
  - `stage1_merge_report.tsv` *(`augment_reference`)*: How StringTie transcripts were merged, promoted from `catalog_gtf`, or filtered out.
  - `stage2_surgery_audit.tsv`: Which post-hoc edits (UTR trimming, sibling UTR harmonization, ghost-isoform removal, readthrough splitting, or `catalog_gtf` splice rescue) were tested at each flagged gene and whether they improved JCC (`accepted`) or were reverted.
  - `structural_classification.tsv`: SQANTI3-style structural classification (`full-splice_match`, `incomplete-splice_match`, `novel_in_catalog`, `novel_not_in_catalog`, `genic`, `antisense`, `fusion`, `genic_intron`, `intergenic`), subcategories, TSS/TTS offsets, splice-site & RT-switching flags, poly(A) motif/downstream A%, coding length, and predicted NMD status for every final transcript.
  - `cds_calling_audit.tsv`: Per-transcript coding/non-coding call, CDS source tier/engine, ORF nucleotide length, and NMD flag.
  - `end_peaks_called.tsv` *(when 5'/3'-end calling is enabled)*: All called TSS and CPAS peaks, assay source (`end_seq`, `long_rna`, or `both`), motif support, and internal-priming filter flags.
