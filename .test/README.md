# AnnotationCleaner `chr21` Test Fixtures

`.test/` contains real K562 `chr21` (`hg38`) fixtures matching `fastq2EZbakR`:

- `.test/data/genome/genome.fasta`: `chr21` reference sequence.
- `.test/data/annotation/genome.gtf`: Multi-isoform `chr21` annotation (173 genes, 287 transcripts).
- `.test/data/annotation/genome_minimal.gtf`: Single-canonical-isoform `chr21` backbone (173 genes, 173 transcripts).
- `.test/data/bams/WT_replicate_{1,2}.bam`, `WT_nos4U.bam`: Reverse-stranded paired-end K562 short-read RNA-seq BAMs.
- `.test/data/bams/Muhar_3pseq_K562_{1,2}.bam`: Forward-stranded single-end K562 QuantSeq 3'-end BAMs.
- `.test/configs/chr21_prune.yaml`: Route A (`prune_reference`) CI run config.
- `.test/configs/chr21_augment_3p.yaml`: Route B (`augment_reference` + `catalog_gtf` + 3'-end CPAS calling) CI run config.

## Running the Test Suite

Run all unit, synthetic, and `chr21` end-to-end Snakemake workflow tests:

```bash
PYTHONPATH=workflow pytest -v
```

Or run a `chr21` test configuration directly via Snakemake:

```bash
python config/bin/cleanflow.py validate --configfile .test/configs/chr21_prune.yaml
snakemake --configfile .test/configs/chr21_prune.yaml --cores 4 --use-conda
```
