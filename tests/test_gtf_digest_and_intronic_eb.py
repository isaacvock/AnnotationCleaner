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


def test_streaming_bam_digest_window_crossings_multimappers_and_no_ends(tmp_path: Path):
    """Stress-test streaming RLE delta windows (64 bp, 256 bp, 4 Mbp) against unsorted `_events_to_rle` fallback."""
    unsorted_p = tmp_path / "unsorted.bam"
    coord_p = tmp_path / "coord.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "unsorted"},
        "SQ": [{"SN": "chr1", "LN": 6000}, {"SN": "chr2", "LN": 3000}],
    }
    rng = np.random.default_rng(1234)
    recs = []

    # Exact boundary-straddling & multi-window spliced alignments on chr1 and chr2
    specs = [
        # (ref_id, pos0, cigar, is_rev, nh, xs, seq)
        (0, 60, [(0, 4)], False, 1, "+", "ACGT"),  # ends at exact 64 boundary
        (0, 60, [(0, 12)], False, 3, "+", "A" * 12),  # crosses 64 boundary (fractional weight 1/3)
        (0, 64, [(0, 64)], False, 1, "+", "C" * 64),  # exact [64, 128) window
        (0, 50, [(0, 40), (3, 1410), (0, 80)], False, 1, "+", "G" * 120),  # intron jumps >20 64-bp windows!
        (0, 110, [(0, 90), (3, 500), (0, 75)], True, 7, "-", "T" * 165),  # minus strand fractional NH=7
        (0, 4500, [(4, 1), (0, 100), (4, 6)], False, 1, "+", "G" + "C" * 100 + "AAAAAA"),  # after 3kb desert, cap-G + polyA
        (0, 4520, [(4, 6), (0, 95), (4, 1)], True, 1, "-", "TTTTTT" + "G" * 95 + "C"),  # minus strand cap-G + polyA
        (1, 200, [(0, 85), (3, 900), (0, 65)], False, 2, "+", "A" * 150),  # chr2 multimapper
    ]
    for idx, (rid, p0, cig, is_rev, nh, xs, seq) in enumerate(specs):
        for copy_i in range(nh if nh <= 3 else 2):
            a = pysam.AlignedSegment()
            a.query_name = f"edge_{idx}_{copy_i}"
            a.reference_id = rid
            a.reference_start = p0
            a.cigartuples = cig
            a.query_sequence = seq
            a.flag = (0x10 if is_rev else 0) | (0x100 if copy_i > 0 else 0)
            a.mapping_quality = 60 if nh == 1 else 3
            a.set_tag("NH", nh)
            a.set_tag("XS", xs)
            recs.append(a)

    # Add 400 randomized spliced + unspliced reads across both chromosomes and strands
    for i in range(400):
        rid = 0 if (i % 3 != 0) else 1
        max_c = 5200 if rid == 0 else 2300
        p0 = int(rng.integers(10, max_c))
        is_rev = bool(rng.integers(0, 2))
        nh = int(rng.choice([1, 1, 1, 2, 3, 5]))
        if i % 2 == 0:
            l1 = int(rng.integers(25, 110))
            intr = int(rng.integers(50, 650))
            l2 = int(rng.integers(25, 110))
            cig = [(0, l1), (3, intr), (0, l2)]
            seq = "A" * (l1 + l2)
        else:
            l1 = int(rng.integers(40, 150))
            cig = [(0, l1)]
            seq = "C" * l1
        a = pysam.AlignedSegment()
        a.query_name = f"rnd_{i}"
        a.reference_id = rid
        a.reference_start = p0
        a.cigartuples = cig
        a.query_sequence = seq
        a.flag = 0x10 if is_rev else 0
        a.mapping_quality = 255 if nh == 1 else 10
        a.set_tag("NH", nh)
        a.set_tag("XS", "-" if is_rev else "+")
        recs.append(a)

    rng.shuffle(recs)
    with pysam.AlignmentFile(str(unsorted_p), "wb", header=header) as out_u:
        for r in recs:
            out_u.write(r)

    pysam.sort("-o", str(coord_p), str(unsorted_p))
    pysam.index(str(coord_p))

    # Reference fallback (`_events_to_rle` on unsorted unindexed BAM) vs streaming windows
    ref_dig = build_sample_bam_digest(unsorted_p, sample_id="S", strandedness="forward", threads=1)
    d_w64 = build_sample_bam_digest(coord_p, sample_id="S", strandedness="forward", threads=2, window_bp=64)
    d_w256 = build_sample_bam_digest(coord_p, sample_id="S", strandedness="forward", threads=1, window_bp=256)
    d_def = build_sample_bam_digest(coord_p, sample_id="S", strandedness="forward", threads=2)
    d_no_ends = build_sample_bam_digest(
        coord_p, sample_id="S", strandedness="forward", collect_ends=False, threads=2, window_bp=128
    )

    # Unstranded mode check (exercises simultaneous '+' and '-' 0.5-weight streaming accumulators)
    ref_unst = build_sample_bam_digest(unsorted_p, sample_id="SU", strandedness="unstranded", threads=1)
    d_unst_w64 = build_sample_bam_digest(coord_p, sample_id="SU", strandedness="unstranded", threads=2, window_bp=64)
    for cs in ref_unst.rle_by_cs:
        np.testing.assert_allclose(
            d_unst_w64.dense_coverage_1b(cs[0], cs[1], 1, 5800),
            ref_unst.dense_coverage_1b(cs[0], cs[1], 1, 5800),
            atol=1e-5,
        )

    for cand in (d_w64, d_w256, d_def):
        assert cand.n_primary_reads == ref_dig.n_primary_reads
        assert cand.sj_table == ref_dig.sj_table
        assert set(cand.rle_by_cs.keys()) == set(ref_dig.rle_by_cs.keys())
        for cs, ref_rle in ref_dig.rle_by_cs.items():
            c_rle = cand.rle_by_cs[cs]
            np.testing.assert_array_equal(c_rle[0], ref_rle[0])
            np.testing.assert_array_equal(c_rle[1], ref_rle[1])
            np.testing.assert_allclose(c_rle[2], ref_rle[2], atol=1e-5)
            np.testing.assert_allclose(c_rle[3], ref_rle[3], rtol=1e-6, atol=1e-4)
            np.testing.assert_allclose(
                cand.dense_coverage_1b(cs[0], cs[1], 1, 5800),
                ref_dig.dense_coverage_1b(cs[0], cs[1], 1, 5800),
                atol=1e-5,
            )
        assert set(cand.end5_by_cs.keys()) == set(ref_dig.end5_by_cs.keys())
        for cs in ref_dig.end5_by_cs:
            for k in range(3):
                np.testing.assert_array_equal(cand.end5_by_cs[cs][k], ref_dig.end5_by_cs[cs][k])
        assert set(cand.end3_by_cs.keys()) == set(ref_dig.end3_by_cs.keys())
        for cs in ref_dig.end3_by_cs:
            for k in range(3):
                np.testing.assert_array_equal(cand.end3_by_cs[cs][k], ref_dig.end3_by_cs[cs][k])

    assert d_no_ends.end5_by_cs == {}
    assert d_no_ends.end3_by_cs == {}
    assert d_no_ends.sj_table == ref_dig.sj_table
    for cs, ref_rle in ref_dig.rle_by_cs.items():
        np.testing.assert_array_equal(d_no_ends.rle_by_cs[cs][0], ref_rle[0])
        np.testing.assert_array_equal(d_no_ends.rle_by_cs[cs][1], ref_rle[1])


def test_gtf_to_junc_bed_deduplicates_shared_introns_into_2block_bed12(tmp_path: Path):
    import argparse
    from annotcleaner.cli import cmd_gtf_to_junc_bed

    gtf_p = tmp_path / "catalog.gtf"
    bed_p = tmp_path / "junc.bed"
    gtf_p.write_text(
        # Two + isoforms sharing intron [150, 650) (1-based exons [1..150] and [651..900] vs [50..150] and [651..1200])
        'chr1\tG\texon\t1\t150\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tG\texon\t651\t900\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tG\texon\t50\t150\t.\t+\t.\tgene_id "G1"; transcript_id "T2";\n'
        'chr1\tG\texon\t651\t1200\t.\t+\t.\tgene_id "G1"; transcript_id "T2";\n'
        'chr1\tG\texon\t1501\t1700\t.\t+\t.\tgene_id "G1"; transcript_id "T2";\n'
        # Minus-strand isoform + single-exon isoform (must be omitted)
        'chr1\tG\texon\t2001\t2200\t.\t-\t.\tgene_id "G2"; transcript_id "T3";\n'
        'chr1\tG\texon\t2501\t2700\t.\t-\t.\tgene_id "G2"; transcript_id "T3";\n'
        'chr1\tG\texon\t4000\t4500\t.\t+\t.\tgene_id "G3"; transcript_id "T_MONO";\n',
        encoding="utf-8",
    )
    rc = cmd_gtf_to_junc_bed(argparse.Namespace(gtf=str(gtf_p), output=str(bed_p)))
    assert rc == 0
    lines = [ln.split("\t") for ln in bed_p.read_text(encoding="utf-8").strip().splitlines()]
    # Exactly 3 unique introns: (150..650,+), (1200..1500,+), (2200..2500,-)
    assert len(lines) == 3
    assert lines[0][:3] == ["chr1", "149", "651"]
    assert lines[0][5] == "+" and lines[0][9:] == ["2", "1,1", "0,501"]
    assert lines[1][:3] == ["chr1", "1199", "1501"]
    assert lines[1][5] == "+" and lines[1][9:] == ["2", "1,1", "0,301"]
    assert lines[2][:3] == ["chr1", "2199", "2501"]
    assert lines[2][5] == "-" and lines[2][9:] == ["2", "1,1", "0,301"]


def test_lazy_digest_streaming_legacy_npz_compat_and_streamed_bins_tsv(tmp_path: Path):
    """Verify LazyBamDigest selective loading, legacy sj_chroms npz compatibility, and streamed exon_bins TSV."""
    import json
    import pandas as pd
    from annotcleaner.bam_digest import LazyBamDigest

    gtf_p = tmp_path / "mini.gtf"
    gtf_p.write_text(
        'chr1\tGENCODE\ttranscript\t1001\t3400\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t1001\t1300\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tGENCODE\texon\t2001\t2200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tGENCODE\texon\t3001\t3400\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n',
        encoding="utf-8",
    )
    tg = load_gtf(gtf_p)

    rs = np.array([1000, 2000, 3000], dtype=np.int32)
    re = np.array([1300, 2200, 3400], dtype=np.int32)
    rv = np.array([35.0, 35.0, 35.0], dtype=np.float32)
    rc = np.concatenate(([0.0], np.cumsum((re - rs).astype(np.float64) * rv)))
    dig = SampleBamDigest(
        sample_id="S_LAZY",
        strandedness="reverse",
        is_paired=True,
        mean_read_length=100.0,
        n_primary_reads=300,
        rle_by_cs={
            ("chr1", "+"): (rs, re, rv, rc),
            ("chr2", "+"): (rs, re, rv, rc),
        },
        sj_table={
            ("chr1", 1301, 2000, "+"): (75.0, 2.0),
            ("chr1", 2201, 3000, "+"): (80.0, 0.0),
            ("chr2", 501, 900, "-"): (12.0, 1.0),
        },
        end5_by_cs={},
        end3_by_cs={},
    )
    new_npz = tmp_path / "new.digest.npz"
    dig.save_npz(new_npz)

    # Also write a legacy-format `.digest.npz` (using `sj_chroms`/`sj_starts` instead of `sj_keys`)
    legacy_npz = tmp_path / "legacy.digest.npz"
    sj_items = sorted(dig.sj_table.items())
    legacy_meta = {
        "sample_id": "S_LAZY",
        "strandedness": "reverse",
        "is_paired": True,
        "mean_read_length": 100.0,
        "n_primary_reads": 300,
        "rle_keys": [["chr1", "+"], ["chr2", "+"]],
        "e5_keys": [],
        "e3_keys": [],
        "sj_chroms": [k[0] for k, _ in sj_items],
        "sj_strands": [k[3] for k, _ in sj_items],
    }
    np.savez_compressed(
        legacy_npz,
        rle_s_0=rs,
        rle_e_0=re,
        rle_v_0=rv,
        rle_c_0=rc,
        rle_s_1=rs,
        rle_e_1=re,
        rle_v_1=rv,
        rle_c_1=rc,
        sj_starts=np.array([k[1] for k, _ in sj_items], dtype=np.int32),
        sj_ends=np.array([k[2] for k, _ in sj_items], dtype=np.int32),
        sj_uniq=np.array([v[0] for _, v in sj_items], dtype=np.float64),
        sj_mm=np.array([v[1] for _, v in sj_items], dtype=np.float64),
        meta=np.array([json.dumps(legacy_meta)]),
    )

    for npz_p in (new_npz, legacy_npz):
        lazy = LazyBamDigest(path=npz_p, sample_id="S_LAZY")
        sj_only = lazy.load(load_rle=False, load_sjs=True, load_ends=False)
        assert sj_only.rle_by_cs == {}
        assert sj_only._sj_table is None  # Lazy dict not materialized!
        assert sj_only.get_sj("chr1", 1301, 2000, "+") == (75.0, 2.0)
        assert sj_only.get_sj("chr1", 9999, 10500, "+") == (0.0, 0.0)
        reg_hits = list(sj_only.iter_sjs_in_region("chr1", "+", 1200, 2500))
        assert reg_hits == [(1301, 2000, 75.0, 2.0)]

        chr1_only = lazy.load(load_rle=True, load_sjs=True, load_ends=False, chrom_filter="chr1")
        assert set(chr1_only.rle_by_cs.keys()) == {("chr1", "+")}
        assert set(chr1_only.sj_by_cs.keys()) == {("chr1", "+")}

    # Verify LazyBamDigest + stream_bins_tsv produces exact identical table to in-memory DataFrame
    eb_mem = evaluate_cohort_intronic_background(tg, [dig], {"S_LAZY": "WT"})
    stream_tsv = tmp_path / "streamed_bins.tsv"
    eb_lazy = evaluate_cohort_intronic_background(
        tg,
        [LazyBamDigest(path=legacy_npz, sample_id="S_LAZY")],
        {"S_LAZY": "WT"},
        build_bins_df=False,
        stream_bins_tsv=stream_tsv,
    )
    assert eb_lazy.exon_bins_df.empty
    assert eb_lazy.gene_bins == eb_mem.gene_bins
    df_streamed = pd.read_csv(stream_tsv, sep="\t")
    pd.testing.assert_frame_equal(
        df_streamed,
        eb_mem.exon_bins_df,
        check_dtype=False,
        atol=1e-10,
    )
