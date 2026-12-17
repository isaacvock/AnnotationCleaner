from __future__ import annotations

from pathlib import Path

import numpy as np
import pysam

from annotcleaner.bam_digest import SampleBamDigest, build_sample_bam_digest
from annotcleaner.gtf_graph import load_gtf
from annotcleaner.intronic_eb import evaluate_cohort_intronic_background


def test_gtf_graph_cds_utr_projection_and_canonical_selection(tmp_path: Path):
    gtf_text = (
        'chr1\tGENCODE\tgene\t1000\t4500\t.\t-\t.\tgene_id "ENSG1"; gene_name "GENE1"; gene_type "protein_coding";\n'
        'chr1\tGENCODE\ttranscript\t1000\t4500\t.\t-\t.\tgene_id "ENSG1"; transcript_id "ENST_MANE"; gene_name "GENE1"; transcript_type "protein_coding"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t1000\t2200\t.\t-\t.\tgene_id "ENSG1"; transcript_id "ENST_MANE";\n'
        'chr1\tGENCODE\texon\t3000\t3300\t.\t-\t.\tgene_id "ENSG1"; transcript_id "ENST_MANE";\n'
        'chr1\tGENCODE\texon\t4000\t4500\t.\t-\t.\tgene_id "ENSG1"; transcript_id "ENST_MANE";\n'
        'chr1\tGENCODE\tCDS\t1800\t2200\t.\t-\t2\tgene_id "ENSG1"; transcript_id "ENST_MANE";\n'
        'chr1\tGENCODE\tCDS\t3000\t3300\t.\t-\t0\tgene_id "ENSG1"; transcript_id "ENST_MANE";\n'
        'chr1\tGENCODE\tCDS\t4000\t4200\t.\t-\t0\tgene_id "ENSG1"; transcript_id "ENST_MANE";\n'
        'chr1\tGENCODE\ttranscript\t1000\t4500\t.\t-\t.\tgene_id "ENSG1"; transcript_id "ENST_NMD"; gene_name "GENE1"; transcript_type "nonsense_mediated_decay";\n'
        'chr1\tGENCODE\texon\t1000\t2200\t.\t-\t.\tgene_id "ENSG1"; transcript_id "ENST_NMD";\n'
        'chr1\tGENCODE\texon\t4000\t4500\t.\t-\t.\tgene_id "ENSG1"; transcript_id "ENST_NMD";\n'
        # Opposite strand duplicate gene_id -> must disambiguate cleanly
        'chr1\tGENCODE\texon\t8000\t8500\t.\t+\t.\tgene_id "ENSG1"; transcript_id "ENST_DUP_PLUS";\n'
    )
    gtf_p = tmp_path / "in.gtf"
    gtf_p.write_text(gtf_text, encoding="utf-8")

    tg = load_gtf(gtf_p)
    assert tg.n_genes == 2
    assert tg.n_transcripts == 3

    minus_gene = next(g for g in tg.genes.values() if g.strand == "-")
    assert minus_gene.canonical_transcript().transcript_id == "ENST_MANE"

    tx_mane = minus_gene.canonical_transcript()
    assert tx_mane.five_prime_coord == 4500
    assert tx_mane.three_prime_coord == 1000
    assert len(tx_mane.cds_blocks) == 3

    # Trim minus-strand 3' UTR from 1000 -> 1500 (CDS stops at 1800, so CDS must remain 100% intact!)
    trimmed_ok = tx_mane.with_updated_ends(new_three_prime=1500)
    assert trimmed_ok.three_prime_coord == 1500
    assert trimmed_ok.cds_blocks == tx_mane.cds_blocks

    # Trim minus-strand 3' end past 1800 (into CDS at 1950) -> CDS must be cleared cleanly
    trimmed_cut_cds = tx_mane.with_updated_ends(new_three_prime=1950)
    assert trimmed_cut_cds.cds_blocks == ()

    # Round-trip write & reload
    out_p = tmp_path / "out.gtf"
    minus_gene.transcripts[0] = trimmed_ok
    tg.write_gtf(out_p)
    reloaded = load_gtf(out_p)
    tx_re = reloaded.transcript_map()["ENST_MANE"]
    assert tx_re.three_prime_coord == 1500
    assert tx_re.cds_blocks == tx_mane.cds_blocks
    out_text = out_p.read_text(encoding="utf-8")
    assert "\tfive_prime_utr\t4201\t4500\t" in out_text
    assert "\tthree_prime_utr\t1500\t1799\t" in out_text


def test_bam_digest_rle_sj_ends_and_intronic_eb(tmp_path: Path):
    # Gene on + strand: Exon 1 [1001, 1400], Intron [1401, 2999], Exon 2 [3000, 3400] (true),
    # plus bogus 3' readthrough extension [3401, 4200] in TX_OVEREXT at intronic-background level!
    gtf_p = tmp_path / "model.gtf"
    gtf_p.write_text(
        'chr1\tST\ttranscript\t1001\t3400\t.\t+\t.\tgene_id "G1"; transcript_id "TX_CLEAN";\n'
        'chr1\tST\texon\t1001\t1400\t.\t+\t.\tgene_id "G1"; transcript_id "TX_CLEAN";\n'
        'chr1\tST\texon\t3000\t3400\t.\t+\t.\tgene_id "G1"; transcript_id "TX_CLEAN";\n'
        'chr1\tST\ttranscript\t1001\t4200\t.\t+\t.\tgene_id "G1"; transcript_id "TX_OVEREXT";\n'
        'chr1\tST\texon\t1001\t1400\t.\t+\t.\tgene_id "G1"; transcript_id "TX_OVEREXT";\n'
        'chr1\tST\texon\t3000\t4200\t.\t+\t.\tgene_id "G1"; transcript_id "TX_OVEREXT";\n',
        encoding="utf-8",
    )
    tg = load_gtf(gtf_p)

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"LN": 20000, "SN": "chr1"}]}
    rng = np.random.default_rng(7)
    digests = []
    conds = {}

    for rep_idx in range(2):
        sid = f"WT_{rep_idx + 1}"
        conds[sid] = "WT"
        bam_p = tmp_path / f"{sid}.bam"
        records = []

        # 120 exonic SE forward reads across Exon 1 [1001, 1400] (with cap-G soft-clip at 1001 on 15 reads)
        for i in range(120):
            a = pysam.AlignedSegment()
            a.query_name = f"e1_{rep_idx}_{i}"
            a.reference_id = 0
            if i < 15:
                a.reference_start = 1000  # 1-based 1001
                a.cigartuples = [(4, 1), (0, 100)]
                a.query_sequence = "G" + "A" * 100
            else:
                a.reference_start = int(rng.integers(1000, 1300))
                a.cigartuples = [(0, 100)]
                a.query_sequence = "A" * 100
            a.flag = 0
            a.mapping_quality = 255
            a.set_tag("NH", 1)
            records.append(a)

        # 80 spliced reads crossing 1400 -> 3000 (intron 1401..2999)
        for i in range(80):
            a = pysam.AlignedSegment()
            a.query_name = f"sj_{rep_idx}_{i}"
            a.reference_id = 0
            a.reference_start = 1350  # 50bp in exon 1 (1351..1400), skip 1599bp (1401..2999), 50bp in exon 2 (3000..3049)
            a.cigartuples = [(0, 50), (3, 1599), (0, 50)]
            a.query_sequence = "A" * 100
            a.flag = 0
            a.mapping_quality = 255
            a.set_tag("NH", 1)
            a.set_tag("XS", "+")
            records.append(a)

        # 120 exonic reads across true Exon 2 [3000, 3400] (with polyA soft-clip ending at 3400 on 20 reads)
        for i in range(120):
            a = pysam.AlignedSegment()
            a.query_name = f"e2_{rep_idx}_{i}"
            a.reference_id = 0
            if i < 20:
                a.reference_start = 3300  # 100bp match -> ends at 1-based 3400!
                a.cigartuples = [(0, 100), (4, 8)]
                a.query_sequence = "C" * 100 + "AAAAAAAA"
            else:
                a.reference_start = int(rng.integers(2999, 3300))
                a.cigartuples = [(0, 100)]
                a.query_sequence = "C" * 100
            a.flag = 0
            a.mapping_quality = 255
            a.set_tag("NH", 1)
            records.append(a)

        # Sparse pre-mRNA background: 4 intronic reads in [1500, 2800] and 2 noise reads in bogus 3' extension [3450, 4100]
        for pos0 in (1550, 1850, 2150, 2550, 3600, 3950):
            a = pysam.AlignedSegment()
            a.query_name = f"bg_{rep_idx}_{pos0}"
            a.reference_id = 0
            a.reference_start = pos0
            a.cigartuples = [(0, 100)]
            a.query_sequence = "T" * 100
            a.flag = 0
            a.mapping_quality = 255
            a.set_tag("NH", 1)
            records.append(a)

        records.sort(key=lambda r: r.reference_start)
        with pysam.AlignmentFile(str(bam_p), "wb", header=header) as out_b:
            for r in records:
                out_b.write(r)
        pysam.index(str(bam_p))

        dig = build_sample_bam_digest(bam_p, sample_id=sid, strandedness="forward", threads=2)
        npz_p = tmp_path / f"{sid}.digest.npz"
        dig.save_npz(npz_p)
        reloaded_dig = SampleBamDigest.load_npz(npz_p)
        assert reloaded_dig.sj_table[("chr1", 1401, 2999, "+")] == (80.0, 0.0)
        # Check cap-G tagged 5' end at 1001 and polyA-tagged 3' end at 3400
        p5, c5, t5 = reloaded_dig.end5_by_cs[("chr1", "+")]
        idx_1001 = int(np.searchsorted(p5, 1001))
        assert int(p5[idx_1001]) == 1001 and int(t5[idx_1001]) == 15
        p3, c3, t3 = reloaded_dig.end3_by_cs[("chr1", "+")]
        idx_3400 = int(np.searchsorted(p3, 3400))
        assert int(p3[idx_3400]) == 3400 and int(t3[idx_3400]) == 20
        digests.append(reloaded_dig)

    eb = evaluate_cohort_intronic_background(
        tg,
        digests,
        sample_conditions=conds,
        exon_bin_size_bp=100,
        intron_bin_size_bp=300,
        fdr=0.05,
        coverage_floor=2.0,
    )
    df = eb.exon_bins_df
    true_bins = df[df["end"] <= 3400]
    overext_bins = df[df["start"] >= 3401]
    assert len(true_bins) > 0 and bool(true_bins["supported"].all())
    assert len(overext_bins) > 0 and not bool(overext_bins["supported"].any())
