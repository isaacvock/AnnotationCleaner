from __future__ import annotations

from pathlib import Path
from typing import List, Tuple

import numpy as np
import pysam

from annotcleaner.bam_digest import SampleBamDigest, build_sample_bam_digest
from annotcleaner.end_attribution import attribute_ends_to_transcriptome
from annotcleaner.end_caller import call_tss_and_cpas_peaks
from annotcleaner.gtf_graph import GeneLocus, TranscriptModel, TranscriptomeGTF


def _write_custom_lr_bam(
    bam_path: Path,
    chrom: str,
    chrom_len: int,
    genome_seq: str,
    records: List[Tuple[str, List[Tuple[int, int]], int, str, int]],
) -> None:
    """Write coordinate-sorted long-read BAM with configurable flag, soft-clip poly(A), and `pt:i:` tag.

    Each tuple in `records` is `(qname, exons_1b, flag, softclip_3p, pt_tag_len)`.
    """
    unsorted = bam_path.with_suffix(".unsorted.bam")
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": chrom, "LN": chrom_len}]}
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out_bam:
        for qname, exons_1b, flag, clip3, pt_len in records:
            cigar: List[Tuple[int, int]] = []
            seq_parts: List[str] = []
            for idx, (s1, e1) in enumerate(exons_1b):
                if idx > 0:
                    prev_e1 = exons_1b[idx - 1][1]
                    cigar.append((3, s1 - prev_e1 - 1))
                cigar.append((0, e1 - s1 + 1))
                seq_parts.append(genome_seq[s1 - 1 : e1])
            if clip3:
                cigar.append((4, len(clip3)))
                seq_parts.append(clip3)
            seq = "".join(seq_parts)

            seg = pysam.AlignedSegment()
            seg.query_name = qname
            seg.reference_id = 0
            seg.reference_start = exons_1b[0][0] - 1
            seg.mapping_quality = 60
            seg.cigar = cigar
            seg.query_sequence = seq
            seg.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            seg.flag = flag
            tags = [("NH", 1), ("NM", 0), ("XS", "+")]
            if pt_len > 0:
                tags.append(("pt", int(pt_len)))
            seg.set_tags(tags)
            out_bam.write(seg)

    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink(missing_ok=True)


def test_long_read_3p_disable_switch_and_supplementary_tag_filtering(tmp_path: Path):
    """Verify `use_long_read_ends=False` completely disables LR end calling, and primary-only + `pt:i:` tag detection work."""
    seq = list("C" * 8000)
    seq[3374:3380] = list("AATAAA")
    genome_seq = "".join(seq)
    fa_p = tmp_path / "genome.fa"
    fa_p.write_text(">chr1\n" + genome_seq + "\n", encoding="utf-8")

    tx = TranscriptModel("TX1", "G1", "chr1", "+", ((1001, 1300), (3001, 3500)))
    gtf = TranscriptomeGTF({"G1": GeneLocus("G1", "chr1", "+", [tx])}, ["chr1"])

    # Build BAM with:
    # - 12 primary reads ending at 3400 carrying Dorado `pt:i:28` tag (no soft-clip needed!)
    # - 20 supplementary (0x800) chimeric split alignments ending at 2500 -> MUST BE IGNORED!
    # - 20 secondary (0x100) alignments ending at 2600 -> MUST BE IGNORED!
    recs: List[Tuple[str, List[Tuple[int, int]], int, str, int]] = []
    for i in range(12):
        recs.append((f"prim_{i}", [(1001, 1300), (3001, 3400)], 0, "", 28))
    for i in range(20):
        recs.append((f"supp_{i}", [(1001, 1300), (2201, 2500)], 0x800, "AAAAAAAAAA", 30))
        recs.append((f"sec_{i}", [(1001, 1300), (2201, 2600)], 0x100, "AAAAAAAAAA", 30))

    bam_p = tmp_path / "lr.bam"
    _write_custom_lr_bam(bam_p, "chr1", len(seq), genome_seq, recs)
    dig_lr = build_sample_bam_digest(bam_p, sample_id="LR1", strandedness="forward", threads=1)

    p3, c3, t3 = dig_lr.end3_by_cs[("chr1", "+")]
    assert list(p3) == [3400]
    assert list(c3) == [12]
    assert list(t3) == [12]  # Dorado pt:i:28 authenticated all 12 primary reads!

    # 1. With `use_long_read_ends=False`: ZERO peaks called from long_rna!
    cat_off = call_tss_and_cpas_peaks(
        gtf=gtf,
        fasta_path=fa_p,
        sample_conditions={"LR1": "WT"},
        long_rna_digests=[dig_lr],
        use_long_read_ends=False,
        direct_link_bams=[(str(bam_p), "long_rna", "forward")],
    )
    assert len(cat_off.cpas_by_gene) == 0
    assert len(cat_off.tss_by_gene) == 0
    assert len(cat_off.direct_chain_links) == 0

    # 2. With `use_long_read_ends=True` (and default `use_long_read_5p_ends=False`):
    #    3' CPAS peak at 3400 IS called, while 5' TSS is NOT called from long_rna!
    cat_on = call_tss_and_cpas_peaks(
        gtf=gtf,
        fasta_path=fa_p,
        sample_conditions={"LR1": "WT"},
        long_rna_digests=[dig_lr],
        use_long_read_ends=True,
        direct_link_bams=[(str(bam_p), "long_rna", "forward")],
    )
    assert len(cat_on.tss_by_gene) == 0
    assert [p.anchor_pos for p in cat_on.cpas_by_gene["G1"]] == [3400]
    assert cat_on.cpas_by_gene["G1"][0].assay_source == "long_rna"


def test_chemistry_specific_isoseq_drna_cdna_rules_and_splicing_conditioned_apa(tmp_path: Path):
    """Verify chemistry-specific PAS/internal-priming rules and splicing-conditioned `(intron_chain <-> CPAS)` attribution."""
    seq = list("C" * 12000)

    def put(p1: int, s: str) -> None:
        seq[p1 - 1 : p1 - 1 + len(s)] = list(s)

    # Shared terminal exon [5001..6500] for Gene G_COUPLED with two splice isoforms:
    # - Chain A: [1001..1200] -> [2001..2150] -> [5001..5520] (terminates at 5520, canonical AATAAA at 5499)
    # - Chain B: [1001..1200] -> [3001..3150] -> [5001..5585] (terminates only 65 bp downstream at 5585, AATAAA at 5564!)
    put(5499, "AATAAA")
    put(5564, "AATAAA")

    # Novel intronic sites inside intron 3151..5000 for testing Iso-Seq vs ONT-cDNA vs ONT-dRNA rules:
    # - Site 3800: followed by genomic AAAAAAAAA (3801..3810), NO PAS -> oligo-dT internal priming artifact!
    put(3801, "AAAAAAAAAA")
    # - Site 4200: followed by genomic AAAAAAAA (4201..4208), WITH canonical AATAAA 21 nt upstream (4179..4184) -> true PAS rescue in Iso-Seq!
    put(4179, "AATAAA")
    put(4201, "AAAAAAAA")
    # - Site 4600: NO genomic A-tract, NO PAS, untagged (`tag=0`) -> internal cDNA truncation (rejected in `ont_cdna`, accepted if tagged in `ont_drna`)!

    genome_seq = "".join(seq)
    fa_p = tmp_path / "genome.fa"
    fa_p.write_text(">chr1\n" + genome_seq + "\n", encoding="utf-8")

    tx_a = TranscriptModel("TX_A", "G_COUPLED", "chr1", "+", ((1001, 1200), (2001, 2150), (5001, 5700)))
    tx_b = TranscriptModel("TX_B", "G_COUPLED", "chr1", "+", ((1001, 1200), (3001, 3150), (5001, 5700)))
    gtf = TranscriptomeGTF({"G_COUPLED": GeneLocus("G_COUPLED", "chr1", "+", [tx_a, tx_b])}, ["chr1"])

    # 1. Test `isoseq` pre-trimmed FLNC (`tag_r == 0` everywhere!):
    #    - 3800 (A10, no PAS) -> rejected!
    #    - 4200 (A8, canonical AATAAA at -21) -> rescued!
    #    - Splicing-conditioned BAM links separate 5520 (Chain A, 8 reads) from 5585 (Chain B, 30 reads) despite 65-bp proximity & dist_3=100!
    recs_iso: List[Tuple[str, List[Tuple[int, int]], int, str, int]] = []
    for i in range(8):
        recs_iso.append((f"chainA_{i}", [(1001, 1200), (2001, 2150), (5001, 5520)], 0, "", 0))
    for i in range(30):
        recs_iso.append((f"chainB_{i}", [(1001, 1200), (3001, 3150), (5001, 5585)], 0, "", 0))
    for i in range(10):
        recs_iso.append((f"iprim_{i}", [(1001, 1200), (3001, 3800)], 0, "", 0))
    for i in range(10):
        recs_iso.append((f"pas_resc_{i}", [(1001, 1200), (3001, 4200)], 0, "", 0))

    iso_bam = tmp_path / "isoseq.bam"
    _write_custom_lr_bam(iso_bam, "chr1", len(seq), genome_seq, recs_iso)
    dig_iso = build_sample_bam_digest(iso_bam, sample_id="ISO1", strandedness="forward", threads=1)

    cat_iso = call_tss_and_cpas_peaks(
        gtf=gtf,
        fasta_path=fa_p,
        sample_conditions={"ISO1": "WT"},
        long_rna_digests=[dig_iso],
        use_long_read_ends=True,
        long_read_chemistry="isoseq",
        three_prime_cfg={"cluster_distance_bp": 100, "min_lr_cluster_reads": 4, "min_fraction_usage": 0.05},
        direct_link_bams=[(str(iso_bam), "long_rna", "forward")],
    )
    iso_anchors = sorted(p.anchor_pos for p in cat_iso.cpas_by_gene["G_COUPLED"])
    assert 3800 not in iso_anchors  # Internal priming vetoed
    assert 4200 in iso_anchors      # Canonical AATAAA rescued true cleavage near A-tract
    assert 5520 in iso_anchors and 5585 in iso_anchors  # Splicing-conditioned clustering resolved both 65-bp-separated peaks!

    # Verify Tier-1 full `direct_chain_links` maps TX_A -> 5520 and TX_B -> 5585 despite identical terminal acceptor 5001!
    attributed = attribute_ends_to_transcriptome(gtf, cat_iso, short_read_utr_guard=False)
    by_tid = {t.transcript_id: t for t in attributed.genes["G_COUPLED"].transcripts}
    assert by_tid["TX_A"].three_prime_coord == 5520
    assert by_tid["TX_B"].three_prime_coord == 5585

    # 2. Test `ont_cdna` vs `ont_drna` on untagged vs poly(A)-tagged novel non-PAS site 4600:
    p_arr = np.array([4600, 5585], dtype=np.int32)
    c_arr = np.array([12, 30], dtype=np.int32)
    dig_cdna_untagged = SampleBamDigest(
        sample_id="CDNA1",
        strandedness="forward",
        is_paired=False,
        mean_read_length=900.0,
        n_primary_reads=42,
        rle_by_cs={},
        sj_table={},
        end5_by_cs={},
        end3_by_cs={("chr1", "+"): (p_arr, c_arr, np.array([0, 25], dtype=np.int32))},
    )
    cat_cdna = call_tss_and_cpas_peaks(
        gtf=gtf,
        fasta_path=fa_p,
        sample_conditions={"CDNA1": "WT"},
        long_rna_digests=[dig_cdna_untagged],
        use_long_read_ends=True,
        long_read_chemistry="ont_cdna",
    )
    assert [p.anchor_pos for p in cat_cdna.cpas_by_gene["G_COUPLED"]] == [5585]

    dig_drna_tagged = SampleBamDigest(
        sample_id="DRNA1",
        strandedness="forward",
        is_paired=False,
        mean_read_length=900.0,
        n_primary_reads=42,
        rle_by_cs={},
        sj_table={},
        end5_by_cs={},
        end3_by_cs={("chr1", "+"): (p_arr, c_arr, np.array([10, 28], dtype=np.int32))},
    )
    cat_drna = call_tss_and_cpas_peaks(
        gtf=gtf,
        fasta_path=fa_p,
        sample_conditions={"DRNA1": "WT"},
        long_rna_digests=[dig_drna_tagged],
        use_long_read_ends=True,
        long_read_chemistry="ont_drna",
    )
    assert sorted(p.anchor_pos for p in cat_drna.cpas_by_gene["G_COUPLED"]) == [4600, 5585]


def test_short_read_3utr_coverage_guard_prevents_pcr_cdna_distal_utr_truncation(tmp_path: Path):
    """Verify long-read length-dropout bias at a proximal 3.4 kb PAS cannot chop off an 8.2 kb short-read-supported 3' UTR."""
    seq = list("C" * 10000)
    seq[3378:3384] = list("AATAAA")
    seq[8178:8184] = list("AATAAA")
    fa_p = tmp_path / "genome.fa"
    fa_p.write_text(">chr1\n" + "".join(seq) + "\n", encoding="utf-8")

    # Neuronal-style transcript with 5.2 kb 3' UTR [3001..8200]
    tx_long = TranscriptModel(
        "ENST_NEURON_DISTAL",
        "G_NEURON",
        "chr1",
        "+",
        ((1001, 1300), (3001, 8200)),
        cds_genomic_range=(1051, 3150),
    )
    gtf = TranscriptomeGTF({"G_NEURON": GeneLocus("G_NEURON", "chr1", "+", [tx_long])}, ["chr1"])

    # PCR-cDNA long-read library only captured the short proximal 3,400 APA isoform (18 reads), missing 8,200 due to length bias!
    dig_lr = SampleBamDigest(
        sample_id="LR_CDNA",
        strandedness="forward",
        is_paired=False,
        mean_read_length=1100.0,
        n_primary_reads=18,
        rle_by_cs={},
        sj_table={},
        end5_by_cs={},
        end3_by_cs={
            ("chr1", "+"): (
                np.array([3400], dtype=np.int32),
                np.array([18], dtype=np.int32),
                np.array([15], dtype=np.int32),
            )
        },
    )

    # Paired short-read RNA-seq shows 40x depth on [3000, 3400] AND sustained 22x depth (0.55x >= 0.35x) across [3400, 8200]!
    r_s = np.array([1000, 3000, 3400], dtype=np.int32)
    r_e = np.array([1300, 3400, 8200], dtype=np.int32)
    r_v = np.array([40.0, 40.0, 22.0], dtype=np.float32)
    a1 = 40.0 * 300.0
    a2 = a1 + 40.0 * 400.0
    a3 = a2 + 22.0 * 4800.0
    r_c = np.array([0.0, a1, a2, a3], dtype=np.float64)
    dig_sr = SampleBamDigest(
        sample_id="SR1",
        strandedness="reverse",
        is_paired=True,
        mean_read_length=100.0,
        n_primary_reads=1500,
        rle_by_cs={("chr1", "+"): (r_s, r_e, r_v, r_c)},
        sj_table={("chr1", 1301, 3000, "+"): (85.0, 0.0)},
        end5_by_cs={},
        end3_by_cs={},
    )

    cat = call_tss_and_cpas_peaks(
        gtf=gtf,
        fasta_path=fa_p,
        sample_conditions={"LR_CDNA": "WT", "SR1": "WT"},
        long_rna_digests=[dig_lr],
        use_long_read_ends=True,
        long_read_chemistry="ont_cdna",
    )
    assert [p.anchor_pos for p in cat.cpas_by_gene["G_NEURON"]] == [3400]

    guarded_gtf = attribute_ends_to_transcriptome(gtf, cat, short_digests=[dig_sr], short_read_utr_guard=True)
    ends = sorted(t.three_prime_coord for t in guarded_gtf.genes["G_NEURON"].transcripts)
    # BOTH the proximal 3,400 APA isoform AND the short-read-sustained distal 8,200 isoform are preserved!
    assert ends == [3400, 8200]
