from __future__ import annotations

from pathlib import Path

import numpy as np

from annotcleaner.bam_digest import SampleBamDigest
from annotcleaner.end_attribution import attribute_ends_to_transcriptome
from annotcleaner.end_caller import call_tss_and_cpas_peaks
from annotcleaner.gtf_graph import load_gtf


def test_symmetric_5p_3p_peak_calling_priming_vetoes_and_4tier_attribution(tmp_path: Path):
    # Synthetic 10 kb genome on chr1
    seq = list("C" * 10000)
    # 1. True annotated TSS at 1050 (TATA box upstream at 1020) and novel upstream TSS at 800
    seq[1019:1025] = list("TATAAA")
    seq[769:775] = list("TATAAA")
    # 2. Bogus internal 5' TSO invasion site at 1800 preceded by genomic GGGG at 1794..1799
    seq[1793:1799] = list("GGGGGG")
    # 3. True proximal 3' CPAS at 3400 (AATAAA at 3375) and true novel distal tandem CPAS at 4100 (AATAAA at 4075)
    seq[3374:3380] = list("AATAAA")
    seq[4074:4080] = list("AATAAA")
    # 4. Bogus unannotated 3' internal priming artifact at 4600 followed immediately by genomic AAAAAAAA at 4601..4610!
    seq[4600:4610] = list("AAAAAAAAAA")
    # 5. True intronic APA site at 2200 (inside intron 1401..2999, with AATAAA at 2175)
    seq[2174:2180] = list("AATAAA")

    fa_p = tmp_path / "genome.fa"
    fa_p.write_text(">chr1\n" + "".join(seq) + "\n", encoding="utf-8")

    # Initial annotation has a single transcript with overextended 3' end at 3700 (true proximal PAS is 3400!)
    gtf_p = tmp_path / "init.gtf"
    gtf_p.write_text(
        'chr1\tREF\ttranscript\t1050\t3700\t.\t+\t.\tgene_id "G1"; transcript_id "TX1"; gene_name "GENE1";\n'
        'chr1\tREF\texon\t1050\t1400\t.\t+\t.\tgene_id "G1"; transcript_id "TX1";\n'
        'chr1\tREF\texon\t3000\t3700\t.\t+\t.\tgene_id "G1"; transcript_id "TX1";\n',
        encoding="utf-8",
    )
    tg = load_gtf(gtf_p)

    # Synthetic SampleBamDigest for 5'-end assay, 3'-end assay, and short-read RNA-seq RLE coverage
    e5_pos = np.array([800, 1050, 1800, 3000], dtype=np.int32)  # 3000 = exact splice acceptor (must be vetoed!)
    e5_cnt = np.array([40, 120, 50, 45], dtype=np.int32)
    e5_tag = np.array([15, 40, 0, 0], dtype=np.int32)
    dig_5p = SampleBamDigest(
        sample_id="S_5P",
        strandedness="forward",
        is_paired=False,
        mean_read_length=75.0,
        n_primary_reads=255,
        rle_by_cs={},
        sj_table={},
        end5_by_cs={("chr1", "+"): (e5_pos, e5_cnt, e5_tag)},
        end3_by_cs={},
    )

    e3_pos = np.array([2200, 3400, 4100, 4600], dtype=np.int32)
    e3_cnt = np.array([35, 150, 70, 60], dtype=np.int32)
    e3_tag = np.array([10, 30, 15, 0], dtype=np.int32)  # 4600 has 0 untemplated polyA tags + downstream A10 -> rejected!
    dig_3p = SampleBamDigest(
        sample_id="S_3P",
        strandedness="forward",
        is_paired=False,
        mean_read_length=75.0,
        n_primary_reads=315,
        rle_by_cs={},
        sj_table={},
        end5_by_cs={},
        end3_by_cs={("chr1", "+"): (e3_pos, e3_cnt, e3_tag)},
    )

    # Short-read RLE coverage spans [790, 2210] and [2999, 4110] continuously
    r_s = np.array([790, 2999], dtype=np.int32)
    r_e = np.array([2210, 4110], dtype=np.int32)
    r_v = np.array([25.0, 30.0], dtype=np.float32)
    r_c = np.array([0.0, 25.0 * (2210 - 790), 25.0 * (2210 - 790) + 30.0 * (4110 - 2999)], dtype=np.float64)
    dig_sr = SampleBamDigest(
        sample_id="S_SR",
        strandedness="reverse",
        is_paired=True,
        mean_read_length=100.0,
        n_primary_reads=500,
        rle_by_cs={("chr1", "+"): (r_s, r_e, r_v, r_c)},
        sj_table={("chr1", 1401, 2999, "+"): (120.0, 0.0)},
        end5_by_cs={},
        end3_by_cs={},
    )

    conds = {"S_5P": "WT", "S_3P": "WT", "S_SR": "WT"}
    cat = call_tss_and_cpas_peaks(
        tg,
        fasta_path=fa_p,
        sample_conditions=conds,
        end_5p_digests=[dig_5p],
        end_3p_digests=[dig_3p],
    )

    tss_coords = sorted(p.summit_pos for p in cat.tss_by_gene["G1"])
    cpas_coords = sorted(p.summit_pos for p in cat.cpas_by_gene["G1"])
    # TSO invasion (1800) and splice acceptor spike (3000) must be filtered out!
    assert tss_coords == [800, 1050]
    # Genomic A10 internal priming site (4600) must be filtered out!
    assert cpas_coords == [2200, 3400, 4100]

    ptf_p = tmp_path / "ends.ptf"
    cat.write_stringtie_ptf(ptf_p)
    ptf_lines = ptf_p.read_text(encoding="utf-8").strip().splitlines()
    assert len(ptf_lines) == 5

    # Attribute ends onto transcriptome
    refined = attribute_ends_to_transcriptome(tg, cat, short_digests=[dig_sr])
    g1_txs = refined.genes["G1"].transcripts
    three_ends = sorted({t.three_prime_coord for t in g1_txs})
    five_ends = sorted({t.five_prime_coord for t in g1_txs})
    # Overextended 3700 was snapped to verified 3400, distal tandem APA 4100 and intronic APA 2200 synthesized,
    # and upstream alternative TSS 800 synthesized!
    assert three_ends == [2200, 3400, 4100]
    assert five_ends == [800, 1050]
