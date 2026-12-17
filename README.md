# AnnotationCleaner

`AnnotationCleaner` is a modular, Snakemake-native framework for constructing, pruning, and surgically refining bespoke RNA-seq transcriptome annotations across multi-sample biological cohorts. It combines:

- **Two complementary cleaning routes**:
  - **`prune_reference` (Route A)**: Start from a comprehensive off-the-shelf annotation (e.g., full GENCODE or Ensembl), prune isoforms lacking condition-replicated unique splice-junction support or above-pre-mRNA exonic coverage, collapse contained sub-chain fragments, and optimize discordant loci with `fastJCC`.
  - **`augment_reference` (Route B)**: Start from a clean, high-confidence minimal backbone (e.g., MANE Select or `primary_strict`), augment with StringTie3 (`short_rna`, `long_rna` `-L`, or `pair_group`-matched `--mix`), merge across samples with fusion/CDS barrier protection, promote known intron chains from an optional comprehensive `catalog_gtf`, and refine assembly mistakes with `fastJCC`.
- **Three-stage closed-loop `fastJCC` quality auditing**: Quantifies cohort Junction Coverage Compatibility (JCC) at **Stage 0** (initial reference), **Stage 1** (pruned or StringTie-augmented candidate), and **Stage 2** (after `fastJCC`-guided post-hoc UTR/isoform surgery), producing cross-stage gene trajectory tables and a 4-panel diagnostic summary plot.
- **5'-end (TSS) and 3'-end (CPAS) sequencing integration**: Calls strand-aware TSS and cleavage/polyadenylation peaks from dedicated `end_5p` (CAGE, STRIPE-seq, RAMPAGE, 5' single-cell/bulk) and `end_3p` (QuantSeq, 3'-READS, PAS-seq) libraries—as well as full-length `long_rna` alignments—with internal poly(A) priming and TSO `GGGG` strand-invasion vetoes plus a 4-tier isoform attribution cascade.
- **Single-pass BAM digestion & genome-BAM Salmon projection**: Scans each coordinate BAM once into a compressed run-length-encoded (RLE) `SampleBamDigest`, collates each short-read BAM once into a temporary query-grouped BAM for Bioconda Rust `salmon >= 2.8` (`salmon quant -a <collated.bam> --annotation <stage.gtf> --genome <fasta>`), and reuses Stage-0 `fastJCC` fragment-bias models in Stages 1 and 2 with zero repeated BAM passes.

Snakemake is the sole workflow runner. The local `config/bin/cleanflow.py` helper only lists, initializes, activates, explains, and validates configuration files; it never executes the workflow.

---

## Configuration in One Minute

`AnnotationCleaner` uses the explicit v2 generator architecture of `SnakeVerse` and `SimVerse`:

```text
config/config.yaml              active-run pointer
config/runs/<run>.yaml          complete route, module, and resource configuration (schema_version: 2)
config/samples/<run>.tsv        cohort samples, conditions, assay roles, and BAM paths
config/references/<genome>.yaml genome FASTA, starting reference GTF, and optional catalog_gtf
config/tools/<tool>.yaml        advanced tool settings (stringtie, salmon, kallisto, samtools)
```

`config/_catalog/` is the shipped catalog of route recipes, sample templates, schemas, reference templates, and tool defaults. Users do not edit `config/_catalog/`; running `cleanflow.py init-run` materializes a self-contained run config and compatible toolbox into the active directories above with no hidden runtime inheritance.

---

## Quickstart

### 1. Create a Snakemake Deployment Environment

Install [Miniforge](https://github.com/conda-forge/miniforge), then create a lightweight Snakemake runner environment (and ensure [`fastJCC`](../fastJCC) is either installed or checked out alongside `AnnotationCleaner`, or pointed to via `FASTJCC_ROOT`):

```bash
mamba create -n deploy_snakemake -c conda-forge -c bioconda \
  snakemake snakedeploy pyyaml
conda activate deploy_snakemake
```

### 2. Initialize a Run

List available routes and recipes, then materialize a run:

```bash
python config/bin/cleanflow.py list routes
python config/bin/cleanflow.py list recipes --route augment_reference

python config/bin/cleanflow.py init-run \
  --route augment_reference \
  --recipe clean_sr \
  --genome hg38 \
  --run-name my_cohort
```

Edit the generated files in this order:

1. **`config/samples/my_cohort.tsv`**: Replace template rows with your cohort samples (`sample_id`, `condition`, `assay_role`, `bam`, `strandedness`, and optional `pair_group` / `fastq_1` / `fastq_2` / `sj_tab`).
2. **`config/references/hg38.yaml`**: Set `reference.fasta` (required), `reference.gtf` (comprehensive GTF for `prune_reference`, or clean minimal GTF for `augment_reference`), and optional `reference.catalog_gtf` (e.g., full GENCODE v50 for Route B official ID/CDS promotion).
3. **`config/runs/my_cohort.yaml`**: Review enabled `modules` (`end_calling`, `assembly`, `pruning`, `quantification`, `jcc_evaluation`, `posthoc_surgery`) and per-rule `resources`.
4. **`config/tools/*.yaml`**: Adjust low-level StringTie, Salmon, Kallisto, or Samtools flags only if needed.

### 3. Inspect, Validate, and Execute

```bash
python config/bin/cleanflow.py explain
python config/bin/cleanflow.py validate

snakemake --dry-run
snakemake --cores 16 --software-deployment-method conda --rerun-triggers mtime
```

Switch between multiple runs in the same checkout at any time with:

```bash
python config/bin/cleanflow.py activate-run <other_run_name>
```

---

## Cleaning Routes & Recipes

| Route | Recipe | Starting `reference.gtf` | Typical Use Case |
| :--- | :--- | :--- | :--- |
| `prune_reference` | `comprehensive_sr` | Full GENCODE / Ensembl | Remove unexpressed / unsupported isoforms from an off-the-shelf reference using short-read RNA-seq + 3-stage `fastJCC` surgery. |
| `prune_reference` | `comprehensive_with_ends` | Full GENCODE / Ensembl | Same as above, plus 5'-end (`end_5p`) and/or 3'-end (`end_3p`) peak calling and UTR anchoring. |
| `augment_reference` | `clean_sr` | MANE / `primary_strict` | Augment a clean backbone with short-read StringTie3, Conda-pure barrier merging, optional `catalog_gtf` ID/CDS rescue, and `fastJCC` surgery. |
| `augment_reference` | `clean_lr_or_mix` | MANE / `primary_strict` | Augment a clean backbone with long-read (`-L`), paired short+long (`--mix`), or two-stage (`two_stage_lr_then_sr`) StringTie3 + `fastJCC` surgery. |
| `augment_reference` | `clean_multimodal` | MANE / `primary_strict` | Full multimodal augmentation combining `short_rna`, optional `long_rna`, `end_5p`/`end_3p` libraries, `catalog_gtf` rescue, and `fastJCC` surgery. |

### Unexpressed Gene Policies (`modules.pruning.unexpressed_genes`)

In Route A (`prune_reference`), genes with zero expression across all conditions in the current cohort are handled according to `modules.pruning.unexpressed_genes`:

- **`keep_canonical` (default)**: Retains 1 canonical anchor isoform per unexpressed gene (prioritizing `MANE_Select` > `MANE_Plus_Clinical` > `Ensembl_canonical` > `APPRIS` principal > longest verified `CDS` > longest spliced transcript) while pruning redundant secondary isoforms. This keeps downstream gene-level count matrices complete without carrying dozens of dead isoforms per silent locus.
- **`keep_all`**: Leaves unexpressed genes untouched and prunes unsupported isoforms only within expressed multi-isoform genes.
- **`drop`**: Removes unexpressed genes completely to yield a strictly tissue-expressed transcriptome.

### Barrier-Protected Merging & `catalog_gtf` Promotion (Route B)

Bioconda currently distributes StringTie `3.0.3`, prior to StringTie `3.0.4`'s revamped `--merge` barrier flags and short-read `--ptf` fixes. `AnnotationCleaner` implements StringTie `3.0.4`'s *"Observed chains first"* barrier-protected merger natively in Python (`modules.assembly.merger.engine: native`, default):

1. **Anti-chimera barriers**: Vetoes novel transcripts whose exons/introns bridge two distinct non-overlapping guide genes (`allow_fusions: false`) or connect distinct guide coding sequences (`allow_cds_bridges: false`).
2. **Exact intron-chain clustering & replicated terminal election**: Groups multi-exon transcripts by exact ordered intron chain and elects reproducible 5'/3' endpoints (`min_support_5p`, `min_support_3p`) rather than taking the union of noisy readthrough tails across samples.
3. **`catalog_gtf` official ID & CDS rescue**: When `reference.catalog_gtf` (e.g., full GENCODE) is configured, any novel StringTie transcript whose exact intron chain matches a catalog transcript is automatically promoted from `MSTRG.*` to its official `ENST*` `transcript_id`, `ENSG*` `gene_id`, `gene_name`, biotype, and sequence-verified `CDS` while preserving data-driven 5'/3' UTR boundaries.

---

## Sample Sheet Format (`config/samples/<run>.tsv`)

| Column | Required | Description |
| :--- | :--- | :--- |
| `sample_id` | Yes | Unique sample identifier across all assay roles. |
| `condition` | Yes | Biological group / condition label (e.g., `WT`, `KO`, `day0`, `day14`). Condition-specific evidence is preserved across both pruning and `fastJCC` surgery. |
| `assay_role` | Yes | One of `short_rna`, `long_rna`, `end_5p`, or `end_3p`. |
| `bam` | Yes | Path to aligned genomic BAM (coordinate-sorted or raw unsorted STAR BAM; `AnnotationCleaner` sorts/indexes or symlinks automatically). |
| `strandedness` | Yes | `reverse` (`ISR`/`--rf`), `forward` (`ISF`/`--fr`), `unstranded`, or `auto`. |
| `pair_group` | Optional | Shared label linking a `short_rna` row and `long_rna` row from the same biological replicate for `stringtie --mix`. |
| `fastq_1`, `fastq_2` | Optional | Only needed when `modules.quantification.engine` is switched from default `salmon_bam` to `salmon_fastq` or `kallisto`. |
| `sj_tab` | Optional | Optional pre-computed STAR `SJ.out.tab` path; if blank, splice junctions are extracted during the single-pass `SampleBamDigest`. |
| `notes` | Optional | Free-text metadata notes. |

---

## Closed-Loop Stage-2 `fastJCC` Surgical Operators

After Stage-1 `fastJCC` identifies discordant loci (`systematic_jcc >= jcc_trigger_threshold`, large quantification redistribution gap `systematic_jcc - weighted_jcc_opt >= quant_gap_threshold`, high unannotated splice leakage `weighted_novel_sj_frac >= novel_sj_rescue_frac`, or readthrough candidates), Stage 2 applies five targeted operators in biological order:

1. **Readthrough Chimera De-Fusion**: Splits multi-gene readthrough transcripts at intergenic valleys lacking splice support.
2. **PELT Step-Down Terminal UTR Trimming**: Runs a Numba-compiled Pruned Exact Linear Time (PELT) Poisson-deviance changepoint detector along terminal 3' and 5' exons—catching readthrough 3' tails even when tail coverage remains above the `2x` intronic floor—and snaps cuts to nearby `end_3p`/`end_5p` summits or canonical `AATAAA`/`ATTAAA` PAS hexamers when available.
3. **Sibling Terminal UTR Harmonization**: Transfers empirically supported 3'/5' UTR boundaries across sibling isoforms sharing the same terminal splice acceptor/donor so truncated guide stubs do not distort effective-length EM read allocation.
4. **Ghost / Parasitic Isoform Pruning**: Prunes transcripts carrying constitutively over-predicted "ghost" junctions (`z_residual <= -3.0` across all expressed conditions) while protecting `CONDITION_SPECIFIC_FLAG` alternative splicing loci.
5. **Catalog Missing-SJ Rescue**: Rescues missing `catalog_gtf` isoforms that explain high unannotated splice-junction leakage (`weighted_novel_sj_frac >= 0.15`) at annotated splice sites.

Every modified locus is scored immediately via a local millisecond EM + `fastJCC` evaluator (`require_monotonic_jcc: true`); edits that do not improve compatibility are rolled back ("do-no-harm" checkpointing), followed by sequence-verified `CDS` / `start_codon` / `stop_codon` / `UTR` restoration.

---

## Output Files Reference

All outputs for a run are written under `results/<run_name>/`:

### 1. Annotations (`results/<run_name>/annotations/`)

- **`final_cleaned.gtf`**: Final Stage-2 refined annotation with `gene`, `transcript`, `exon`, verified `CDS`/`start_codon`/`stop_codon`, `five_prime_utr`/`three_prime_utr` features, preserved `gene_name`/biotypes/tags, and provenance attributes (`cleaner_origin`, `cleaner_edits`). Ready for direct input into `fastq2EZbakR`, `SnakeVerse`, Salmon, RSEM, or STAR.
- **`stage0_reference.gtf`**: Normalized starting reference annotation.
- **`stage1_candidate.gtf`**: Intermediate Stage-1 annotation (post-pruning in Route A, or post-StringTie3 + barrier merge + `catalog_gtf` rescue in Route B).
- **`end_features.gtf`** *(when `end_calling` is active)*: Called `TSS` and `3UTR` peak intervals with summit positions and read support.

### 2. Three-Stage `fastJCC` Reports (`results/<run_name>/jcc/`)

- **`jcc_trajectory_overview.png`**: Four-panel diagnostic figure comparing Stage 0, Stage 1, and Stage 2:
  - *Panel A*: Empirical CDF of cohort `systematic_jcc` across expressed spliced genes (leftward shift = better junction-quantification compatibility).
  - *Panel B*: Counts of `CONSTITUTIVE_WARN`, `CONSTITUTIVE_FAIL`, and high novel-splice-leakage (`>= 15%`) genes at each stage.
  - *Panel C*: Log-scale complementary CDF tail of unannotated splice-junction leakage (`weighted_novel_sj_frac`).
  - *Panel D*: Per-gene Stage-1 vs. Stage-2 `systematic_jcc` scatter highlighting loci improved by closed-loop post-hoc surgery.
- **`jcc_trajectory_summary.tsv`**: One summary row per stage (`stage0`, `stage1`, `stage2`) reporting total genes/transcripts, `median_systematic_jcc`, `mean_systematic_jcc`, `q90_systematic_jcc`, `median_jcc_opt`, `mean_novel_sj_frac`, `genes_novel_sj_ge_0.15`, and cohort status counts (`n_PASS`, `n_CONSTITUTIVE_WARN`, `n_CONSTITUTIVE_FAIL`, `n_CONDITION_SPECIFIC_FLAG`).
- **`jcc_gene_trajectories.tsv`**: Wide per-gene table tracking `systematic_jcc`, `weighted_jcc_opt`, `weighted_novel_sj_frac`, `cohort_status`, and `delta_jcc` (`stage2 - stage0` and `stage2 - stage1`) for every spliced gene.
- **`stage{0,1,2}/cohort.gene_jcc.tsv` & `samples/<sample>.*.tsv`**: Full `fastJCC` cohort and per-sample gene/junction/isoform-redistribution tables.

### 3. Provenance & Audit Tables (`results/<run_name>/audit/`)

- **`stage1_pruning_audit.tsv`**: Per-transcript Stage-1 retention/pruning decision and exact reason (`kept_expressed`, `pruned_unsupported_unique_sj`, `pruned_unique_exonic_below_intronic_eb`, `pruned_contained_subchain_of_<tx>`, `kept_unexpressed_canonical`, `pruned_unexpressed_noncanonical`).
- **`stage1_merge_report.tsv`** *(Route B)*: Per-cluster native barrier-merge provenance (`guide_exact`, `catalog_promoted`, `novel_supported`, `vetoed_fusion_barrier`, `vetoed_cds_bridge`, `dropped_low_support`).
- **`stage2_surgery_audit.tsv`**: Every locus evaluated by Stage-2 `fastJCC` surgery, listing applied operators (`defuse_readthrough`, `pelt_trim_3p`, `harmonize_3p`, `prune_ghost_tx`, `rescue_catalog_sj`), `local_jcc_before` vs. `local_jcc_after`, `novel_sj_before` vs. `novel_sj_after`, and whether the edit was `accepted` or `rolled_back_do_no_harm`.
- **`end_peaks_called.tsv`** *(when `end_calling` is active)*: All called `TSS` and `CPAS` peaks with cluster bounds, summit/anchor coordinates, read support, condition usage fraction, PAS/promoter motif tier, and false-priming veto flags.

---

## Testing

Run the unit and end-to-end Snakemake integration test suite from the repository root:

```bash
PYTHONPATH=workflow pytest -v
```
