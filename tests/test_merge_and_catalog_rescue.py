from __future__ import annotations

from pathlib import Path

from annotcleaner.gtf_graph import load_gtf
from annotcleaner.merge_engine import merge_sample_assemblies


def test_native_merger_fusion_barrier_endpoint_election_catalog_and_cds_projection(tmp_path: Path):
    # Build synthetic chr1 FASTA (15,000 bp) with an in-frame ATG..TAA coding sequence
    seq = list("C" * 15000)
    # Place ATG at 1-based 1101..1103 (inside Exon 1 [1001, 1300])
    seq[1100:1103] = list("ATG")
    # Fill all coding regions with non-stop codon 'GCT' (Alanine) and place in-frame TAA stop!
    # Exon 1 CDS: 1101..1300 -> 200 nt (200 % 3 == 2 -> 2 bases carried into next exon)
    for p in range(1103, 1300, 3):
        seq[p : min(1300, p + 3)] = list("GCT")[: min(3, 1300 - p)]
    # Optional cassette Exon 2 [2001, 2090]: 90 nt (multiple of 3! Preserves reading frame!)
    for p in range(2000, 2090):
        seq[p] = "G"
    # Exon 3 [3001, 3600]: 1st base completes split codon (2 + 1 = 3), so codons start at 1-based 3002!
    # Place TAA at 1-based 3122..3124 (0-based 3121..3124): (200 + 90 + 121) = 411 = 137 * 3!
    # Without cassette exon: (200 + 121) = 321 = 107 * 3 -> BOTH isoforms use exact same TAA at 3122..3124!
    for p in range(3000, 3200):
        seq[p] = "G"
    seq[3121:3124] = list("TAA")

    fa_p = tmp_path / "genome.fa"
    fa_p.write_text(">chr1\n" + "".join(seq) + "\n", encoding="utf-8")

    # Minimal clean guide (e.g. MANE): Gene A (skips Exon 2: [1001, 1300] -> [3001, 3500])
    # and adjacent same-strand Gene B ([8001, 8400] -> [9001, 9500])
    guide_p = tmp_path / "mane.gtf"
    guide_p.write_text(
        'chr1\tMANE\ttranscript\t1001\t3500\t.\t+\t.\tgene_id "ENSG_A"; transcript_id "ENST_A_MANE"; gene_name "GENEA"; transcript_type "protein_coding"; tag "MANE_Select";\n'
        'chr1\tMANE\texon\t1001\t1300\t.\t+\t.\tgene_id "ENSG_A"; transcript_id "ENST_A_MANE";\n'
        'chr1\tMANE\texon\t3001\t3500\t.\t+\t.\tgene_id "ENSG_A"; transcript_id "ENST_A_MANE";\n'
        'chr1\tMANE\tCDS\t1101\t1300\t.\t+\t0\tgene_id "ENSG_A"; transcript_id "ENST_A_MANE";\n'
        'chr1\tMANE\tCDS\t3001\t3121\t.\t+\t1\tgene_id "ENSG_A"; transcript_id "ENST_A_MANE";\n'
        'chr1\tMANE\ttranscript\t8001\t9500\t.\t+\t.\tgene_id "ENSG_B"; transcript_id "ENST_B_MANE"; gene_name "GENEB";\n'
        'chr1\tMANE\texon\t8001\t8400\t.\t+\t.\tgene_id "ENSG_B"; transcript_id "ENST_B_MANE";\n'
        'chr1\tMANE\texon\t9001\t9500\t.\t+\t.\tgene_id "ENSG_B"; transcript_id "ENST_B_MANE";\n',
        encoding="utf-8",
    )

    # Full catalog (e.g. GENCODE) contains a known non-MANE isoform of ENSG_B with cassette exon [8601, 8700]
    catalog_p = tmp_path / "gencode_full.gtf"
    catalog_p.write_text(
        'chr1\tGENCODE\ttranscript\t8001\t9500\t.\t+\t.\tgene_id "ENSG_B"; transcript_id "ENST_B_ALT202"; gene_name "GENEB"; transcript_type "protein_coding";\n'
        'chr1\tGENCODE\texon\t8001\t8400\t.\t+\t.\tgene_id "ENSG_B"; transcript_id "ENST_B_ALT202";\n'
        'chr1\tGENCODE\texon\t8601\t8700\t.\t+\t.\tgene_id "ENSG_B"; transcript_id "ENST_B_ALT202";\n'
        'chr1\tGENCODE\texon\t9001\t9500\t.\t+\t.\tgene_id "ENSG_B"; transcript_id "ENST_B_ALT202";\n'
        'chr1\tGENCODE\tCDS\t8101\t8400\t.\t+\t0\tgene_id "ENSG_B"; transcript_id "ENST_B_ALT202";\n'
        'chr1\tGENCODE\tCDS\t8601\t8700\t.\t+\t0\tgene_id "ENSG_B"; transcript_id "ENST_B_ALT202";\n'
        'chr1\tGENCODE\tCDS\t9001\t9200\t.\t+\t2\tgene_id "ENSG_B"; transcript_id "ENST_B_ALT202";\n',
        encoding="utf-8",
    )

    # Sample 1:
    # - Novel cassette-exon isoform in Gene A ([1001, 1300] -> [2001, 2090] -> [3001, 7200], noisy 3.7kb 3' overextension in Sample 1 ONLY!)
    # - Catalog isoform in Gene B ([8001, 8400] -> [8601, 8700] -> [9001, 9500])
    # - Bogus readthrough chimera bridging Gene A -> Gene B ([1001, 1300] -> [3001, 3500] -> [8001, 8400] -> [9001, 9500])
    s1_p = tmp_path / "s1.gtf"
    s1_p.write_text(
        'chr1\tStringTie\ttranscript\t1001\t7200\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\texon\t1001\t1300\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\texon\t2001\t2090\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\texon\t3001\t7200\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\ttranscript\t8001\t9500\t1000\t+\t.\tgene_id "STRG.2"; transcript_id "STRG.2.1";\n'
        'chr1\tStringTie\texon\t8001\t8400\t1000\t+\t.\tgene_id "STRG.2"; transcript_id "STRG.2.1";\n'
        'chr1\tStringTie\texon\t8601\t8700\t1000\t+\t.\tgene_id "STRG.2"; transcript_id "STRG.2.1";\n'
        'chr1\tStringTie\texon\t9001\t9500\t1000\t+\t.\tgene_id "STRG.2"; transcript_id "STRG.2.1";\n'
        'chr1\tStringTie\ttranscript\t1001\t9500\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.99";\n'
        'chr1\tStringTie\texon\t1001\t1300\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.99";\n'
        'chr1\tStringTie\texon\t3001\t3500\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.99";\n'
        'chr1\tStringTie\texon\t8001\t8400\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.99";\n'
        'chr1\tStringTie\texon\t9001\t9500\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.99";\n',
        encoding="utf-8",
    )

    # Sample 2 & Sample 3:
    # - Same novel cassette-exon isoform in Gene A, ending cleanly at 3520 (replicated 3' end!)
    # - Split partial transfrags on novel intergenic gene MSTRG.1: Sample 2 has exons 1-2, Sample 3 has exons 2-3!
    s2_p = tmp_path / "s2.gtf"
    s2_p.write_text(
        'chr1\tStringTie\ttranscript\t1001\t3520\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\texon\t1001\t1300\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\texon\t2001\t2090\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\texon\t3001\t3520\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\ttranscript\t11001\t12200\t1000\t+\t.\tgene_id "STRG.9"; transcript_id "STRG.9.1";\n'
        'chr1\tStringTie\texon\t11001\t11300\t1000\t+\t.\tgene_id "STRG.9"; transcript_id "STRG.9.1";\n'
        'chr1\tStringTie\texon\t11801\t12000\t1000\t+\t.\tgene_id "STRG.9"; transcript_id "STRG.9.1";\n'
        'chr1\tStringTie\texon\t12101\t12200\t1000\t+\t.\tgene_id "STRG.9"; transcript_id "STRG.9.1";\n',
        encoding="utf-8",
    )
    s3_p = tmp_path / "s3.gtf"
    s3_p.write_text(
        'chr1\tStringTie\ttranscript\t1001\t3510\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\texon\t1001\t1300\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\texon\t2001\t2090\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\texon\t3001\t3510\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";\n'
        'chr1\tStringTie\ttranscript\t11820\t13400\t1000\t+\t.\tgene_id "STRG.9"; transcript_id "STRG.9.2";\n'
        'chr1\tStringTie\texon\t11820\t12000\t1000\t+\t.\tgene_id "STRG.9"; transcript_id "STRG.9.2";\n'
        'chr1\tStringTie\texon\t12101\t12300\t1000\t+\t.\tgene_id "STRG.9"; transcript_id "STRG.9.2";\n'
        'chr1\tStringTie\texon\t13001\t13400\t1000\t+\t.\tgene_id "STRG.9"; transcript_id "STRG.9.2";\n',
        encoding="utf-8",
    )

    guide = load_gtf(guide_p)
    catalog = load_gtf(catalog_p)
    merged, rep_df = merge_sample_assemblies(
        [("S1", s1_p), ("S2", s2_p), ("S3", s3_p)],
        guide_gtf=guide,
        catalog_gtf=catalog,
        fasta_path=fa_p,
        min_support=2,
        path_mode="shared",
        min_support_3p=2,
        slop_bp_3p=250,
    )

    # 1. Cross-gene readthrough chimera was rejected!
    assert any(rep_df["reason"] == "cross_gene_fusion")

    # 2. Known gene IDs ENSG_A and ENSG_B were preserved (NOT overwritten to MSTRG!)
    assert "ENSG_A" in merged.genes
    assert "ENSG_B" in merged.genes

    # 3. Novel cassette-exon isoform in ENSG_A elected replicated 3' end 3520 (not S1's 7200 outlier!)
    #    AND inherited a sequence-verified 3-exon projected CDS ending at 3121!
    gene_a = merged.genes["ENSG_A"]
    novel_a = [t for t in gene_a.transcripts if t.transcript_id != "ENST_A_MANE"]
    assert len(novel_a) == 1
    assert novel_a[0].three_prime_coord == 3520
    assert len(novel_a[0].cds_blocks) == 3
    assert novel_a[0].cds_blocks[-1] == (3001, 3121)

    # 4. Catalog isoform ENST_B_ALT202 was promoted with official ID & verified CDS even with 1-sample support!
    gene_b = merged.genes["ENSG_B"]
    tids_b = {t.transcript_id for t in gene_b.transcripts}
    assert "ENST_B_ALT202" in tids_b
    alt_b = next(t for t in gene_b.transcripts if t.transcript_id == "ENST_B_ALT202")
    assert alt_b.extra_attrs["cleaner_origin"] == "catalog_promoted"
    assert len(alt_b.cds_blocks) == 3

    # 5. Intergenic shared-intron partial transfrags in S2 + S3 joined into one 4-exon MSTRG.1.1 transcript
    #    and absorbed the 2 partial fragments!
    assert "MSTRG.1" in merged.genes
    ig_txs = merged.genes["MSTRG.1"].transcripts
    assert len(ig_txs) == 1
    assert len(ig_txs[0].exons) == 4
