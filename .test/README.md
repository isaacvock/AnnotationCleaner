# AnnotationCleaner v2 Smoke Test Fixtures

`.test/data/` contains lightweight `chr21` (`hg38`) STAR alignments (`WT_replicate_1.bam`, `WT_replicate_2.bam`, `WT_nos4U.bam`) and an example `chr21` GTF (`annotation/genome.gtf`).

## Automated End-to-End Test Suite

Run the full unit and live Snakemake integration test suite (covering all 5 catalog recipes, Route A `prune_reference`, Route B `augment_reference`, StringTie3 assembly, barrier-protected merging, `catalog_gtf` ID/CDS rescue, 5'/3'-end calling, Salmon genome-BAM quantification, and 3-stage `fastJCC` closed-loop surgery):

```bash
PYTHONPATH=workflow pytest -v
```

## Manual Local `chr21` Smoke Run

If you have an `hg38` reference FASTA locally:

```bash
python config/bin/cleanflow.py init-run \
  --route prune_reference \
  --recipe comprehensive_sr \
  --genome hg38 \
  --run-name chr21_smoke

# Set `fasta:` to your hg38 FASTA and `gtf: .test/data/annotation/genome.gtf`
# in config/references/hg38.yaml, point config/samples/chr21_smoke.tsv at
# .test/data/bams/WT_replicate_1.bam and WT_replicate_2.bam, then validate & run:
python config/bin/cleanflow.py validate
snakemake --cores 4 --software-deployment-method conda
```
