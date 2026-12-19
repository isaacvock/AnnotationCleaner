from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from fastjcc.bias import SPLINE_GRID_SIZE, FragmentBiasModel

from annotcleaner.bam_digest import SampleBamDigest
from annotcleaner.gtf_graph import load_gtf
from annotcleaner.jcc_surgery import (
    find_terminal_changepoint_1b,
    run_jcc_guided_posthoc_surgery,
)
from annotcleaner.prune_engine import prune_transcriptome_against_evidence
from annotcleaner.reporting import summarize_jcc_trajectory


def _uniform_bias_model() -> FragmentBiasModel:
    l_min, l_max = 120, 220
    dens = np.ones(l_max - l_min + 1, dtype=np.float64) / (l_max - l_min + 1)
    r_surv = np.ones(102, dtype=np.float64)
    r_surv[101] = 0.0
    return FragmentBiasModel(
        library_type="ISR",
        is_paired=True,
        strand_specific=True,
        min_frag_len=l_min,
        max_frag_len=l_max,
        mean_frag_len=170.0,
        log_fraglen_prob=np.log(dens),
        read1_survival=r_surv,
        read2_survival=r_surv,
        vlmm_fivep_logratio=np.zeros((21, 3, 64), dtype=np.float64),
        vlmm_threep_logratio=np.zeros((21, 3, 64), dtype=np.float64),
        gc_spline_grid=np.zeros(SPLINE_GRID_SIZE, dtype=np.float64),
        relpos_spline_grid=np.zeros(SPLINE_GRID_SIZE, dtype=np.float64),
        spline_coefs=np.zeros(8, dtype=np.float64),
        train_tx_indices=np.empty(0, dtype=np.int32),
        n_train_fragments=500,
    )


def test_route_a_pruning_unique_sj_ri_subchain_and_unexpressed_policies(tmp_path: Path):
    gtf_p = tmp_path / "comp.gtf"
    gtf_p.write_text(
        # Expressed gene G_EXP:
        # - TX_REAL: 3 exons [1001,1300] -> [2001,2200] -> [3001,3500] (all SJs supported)
        # - TX_GHOST_SJ: 3 exons [1001,1300] -> [2501,2650] -> [3001,3500] (unique SJ 1301..2500 has 0 reads!)
        # - TX_RI: retained intron [1001,2200] -> [3001,3500] (RI region 1301..2000 has 0 reads!)
        # - TX_FRAG: strict 2-exon partial subchain [2020,2200] -> [3001,3480] (must be collapsed!)
        'chr1\tGENCODE\ttranscript\t1001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_REAL"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t1001\t1300\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_REAL";\n'
        'chr1\tGENCODE\texon\t2001\t2200\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_REAL";\n'
        'chr1\tGENCODE\texon\t3001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_REAL";\n'
        'chr1\tGENCODE\ttranscript\t1001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_GHOST_SJ";\n'
        'chr1\tGENCODE\texon\t1001\t1300\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_GHOST_SJ";\n'
        'chr1\tGENCODE\texon\t2501\t2650\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_GHOST_SJ";\n'
        'chr1\tGENCODE\texon\t3001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_GHOST_SJ";\n'
        'chr1\tGENCODE\ttranscript\t1001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_RI"; transcript_type "retained_intron";\n'
        'chr1\tGENCODE\texon\t1001\t2200\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_RI";\n'
        'chr1\tGENCODE\texon\t3001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_RI";\n'
        'chr1\tGENCODE\ttranscript\t2020\t3480\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_FRAG";\n'
        'chr1\tGENCODE\texon\t2020\t2200\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_FRAG";\n'
        'chr1\tGENCODE\texon\t3001\t3480\t.\t+\t.\tgene_id "G_EXP"; transcript_id "TX_FRAG";\n'
        # Unexpressed gene G_SILENT with 2 isoforms (MANE + alt)
        'chr1\tGENCODE\ttranscript\t6001\t7000\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "TX_SIL_MANE"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t6001\t6300\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "TX_SIL_MANE";\n'
        'chr1\tGENCODE\texon\t6701\t7000\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "TX_SIL_MANE";\n'
        'chr1\tGENCODE\ttranscript\t6001\t7000\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "TX_SIL_ALT";\n'
        'chr1\tGENCODE\texon\t6001\t6200\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "TX_SIL_ALT";\n'
        'chr1\tGENCODE\texon\t6701\t7000\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "TX_SIL_ALT";\n',
        encoding="utf-8",
    )
    tg = load_gtf(gtf_p)

    # Coverage only on TX_REAL exons: [1000, 1300), [2000, 2200), [3000, 3500)
    rs = np.array([1000, 2000, 3000], dtype=np.int32)
    re = np.array([1300, 2200, 3500], dtype=np.int32)
    rv = np.array([40.0, 40.0, 40.0], dtype=np.float32)
    rc = np.array([0.0, 12000.0, 20000.0, 40000.0], dtype=np.float64)
    dig = SampleBamDigest(
        sample_id="S1",
        strandedness="reverse",
        is_paired=True,
        mean_read_length=100.0,
        n_primary_reads=400,
        rle_by_cs={("chr1", "+"): (rs, re, rv, rc)},
        sj_table={
            ("chr1", 1301, 2000, "+"): (90.0, 0.0),
            ("chr1", 2201, 3000, "+"): (95.0, 0.0),
        },
        end5_by_cs={},
        end3_by_cs={},
    )

    pruned_canon, audit_df, _ = prune_transcriptome_against_evidence(
        load_gtf(gtf_p),
        [dig],
        {"S1": "WT"},
        unexpressed_genes="keep_canonical",
    )
    assert [t.transcript_id for t in pruned_canon.genes["G_EXP"].transcripts] == ["TX_REAL"]
    assert [t.transcript_id for t in pruned_canon.genes["G_SILENT"].transcripts] == ["TX_SIL_MANE"]

    pruned_drop, _, _ = prune_transcriptome_against_evidence(
        load_gtf(gtf_p),
        [dig],
        {"S1": "WT"},
        unexpressed_genes="drop",
    )
    assert "G_SILENT" not in pruned_drop.genes


def test_pelt_changepoint_and_closed_loop_jcc_surgery_and_reporting(tmp_path: Path):
    # Genome FASTA (8000 bp) with canonical AATAAA at 1-based 3578..3583 -> cleavage ~3600!
    seq = list("G" * 8000)
    seq[3577:3583] = list("AATAAA")
    fa_p = tmp_path / "genome.fa"
    fa_p.write_text(">chr1\n" + "".join(seq) + "\n", encoding="utf-8")

    # 1. Direct test of PELT step-down changepoint when readthrough tail is ABOVE intronic floor (cov=12 vs body=220!)
    cov_vec = np.concatenate([np.full(600, 220.0), np.full(1400, 12.0)])  # Exon [3001, 5000] -> true end ~3600
    import pyfaidx
    with pyfaidx.Fasta(str(fa_p), as_raw=True) as fa:
        cp = find_terminal_changepoint_1b(
            cov_vec, 3001, 5000, strand="+", end_kind="3p", fasta=fa, chrom="chr1"
        )
    assert cp is not None and 3585 <= cp <= 3615

    # 2. Closed-loop Stage-2 JCC surgery on a misallocated 2-isoform locus:
    # TX_ACTIVE has active junction 1301..2000 -> 2201..3000 (150 SJ reads each!), BUT has a truncated stub 3' exon [3001, 3150]!
    # TX_GHOST skips exon 2 (1301..3000, 0 SJ reads -> z_residual = -6.0!), AND has an overextended 3' exon [3001, 5000]
    # stealing all 3' UTR reads [3151, 3600] + readthrough tail [3601, 5000]!
    gtf_p = tmp_path / "stage1.gtf"
    gtf_p.write_text(
        'chr1\tST\ttranscript\t1001\t3150\t.\t+\t.\tgene_id "G_MIS"; transcript_id "TX_ACTIVE";\n'
        'chr1\tST\texon\t1001\t1300\t.\t+\t.\tgene_id "G_MIS"; transcript_id "TX_ACTIVE";\n'
        'chr1\tST\texon\t2001\t2200\t.\t+\t.\tgene_id "G_MIS"; transcript_id "TX_ACTIVE";\n'
        'chr1\tST\texon\t3001\t3150\t.\t+\t.\tgene_id "G_MIS"; transcript_id "TX_ACTIVE";\n'
        'chr1\tST\ttranscript\t1001\t5000\t.\t+\t.\tgene_id "G_MIS"; transcript_id "TX_GHOST";\n'
        'chr1\tST\texon\t1001\t1300\t.\t+\t.\tgene_id "G_MIS"; transcript_id "TX_GHOST";\n'
        'chr1\tST\texon\t3001\t5000\t.\t+\t.\tgene_id "G_MIS"; transcript_id "TX_GHOST";\n',
        encoding="utf-8",
    )
    tg = load_gtf(gtf_p)

    # RLE coverage: [1000, 1300)=200, [2000, 2200)=200, [3000, 3600)=220, [3600, 5000)=10 (readthrough tail)
    rs = np.array([1000, 2000, 3000, 3600], dtype=np.int32)
    re = np.array([1300, 2200, 3600, 5000], dtype=np.int32)
    rv = np.array([200.0, 200.0, 220.0, 10.0], dtype=np.float32)
    areas = (re - rs).astype(np.float64) * rv.astype(np.float64)
    rc = np.concatenate(([0.0], np.cumsum(areas)))
    dig = SampleBamDigest(
        sample_id="S1",
        strandedness="reverse",
        is_paired=True,
        mean_read_length=100.0,
        n_primary_reads=1500,
        rle_by_cs={("chr1", "+"): (rs, re, rv, rc)},
        sj_table={
            ("chr1", 1301, 2000, "+"): (150.0, 0.0),
            ("chr1", 2201, 3000, "+"): (155.0, 0.0),
            ("chr1", 1301, 3000, "+"): (0.0, 0.0),
        },
        end5_by_cs={},
        end3_by_cs={},
    )
    bmod = {"S1": _uniform_bias_model()}

    stage1_coh = pd.DataFrame(
        [
            {
                "gene_id": "G_MIS",
                "gene_name": "G_MIS",
                "systematic_jcc": 0.78,
                "median_jcc_opt": 0.03,
                "median_novel_sj_frac": 0.0,
                "cohort_status": "CONSTITUTIVE_FAIL",
            }
        ]
    )
    stage1_junc = {
        "S1": pd.DataFrame(
            [
                {"gene_id": "G_MIS", "start": 1301, "end": 2000, "z_residual": 4.8},
                {"gene_id": "G_MIS", "start": 2201, "end": 3000, "z_residual": 4.9},
                {"gene_id": "G_MIS", "start": 1301, "end": 3000, "z_residual": -6.2},
            ]
        )
    }

    refined, surg_audit = run_jcc_guided_posthoc_surgery(
        tg,
        fasta_path=fa_p,
        digests=[dig],
        bias_models=bmod,
        stage1_cohort_gene_df=stage1_coh,
        stage1_sample_junc_dfs=stage1_junc,
        sample_conditions={"S1": "WT"},
    )
    assert len(surg_audit) == 1
    assert surg_audit.loc[0, "decision"] == "accepted"
    assert surg_audit.loc[0, "local_jcc_after"] < 0.05
    assert [t.transcript_id for t in refined.genes["G_MIS"].transcripts] == ["TX_ACTIVE"]

    # 3. Verify 3-stage trajectory summary & figure writer
    s0_tsv = tmp_path / "s0.tsv"
    s1_tsv = tmp_path / "s1.tsv"
    s2_tsv = tmp_path / "s2.tsv"
    stage1_coh.assign(systematic_jcc=0.52, median_novel_sj_frac=0.28).to_csv(s0_tsv, sep="\t", index=False)
    stage1_coh.to_csv(s1_tsv, sep="\t", index=False)
    stage1_coh.assign(systematic_jcc=0.04, cohort_status="PASS").to_csv(s2_tsv, sep="\t", index=False)

    out_sum = tmp_path / "traj_sum.tsv"
    out_gene = tmp_path / "traj_gene.tsv"
    out_png = tmp_path / "traj.png"
    sum_df = summarize_jcc_trajectory(
        [
            ("stage0", "Stage 0: Baseline", s0_tsv),
            ("stage1", "Stage 1: Augmented", s1_tsv),
            ("stage2", "Stage 2: JCC-Refined", s2_tsv),
        ],
        {"stage0": (1, 1), "stage1": (1, 2), "stage2": (1, 1)},
        out_sum,
        out_gene,
        out_png,
    )
    assert len(sum_df) == 3
    assert out_png.exists() and out_png.stat().st_size > 1000


def _make_rle(intervals_0b_with_depth: list[tuple[int, int, float]]):
    rs = np.array([x[0] for x in intervals_0b_with_depth], dtype=np.int32)
    re = np.array([x[1] for x in intervals_0b_with_depth], dtype=np.int32)
    rv = np.array([x[2] for x in intervals_0b_with_depth], dtype=np.float32)
    areas = (re - rs).astype(np.float64) * rv.astype(np.float64)
    rc = np.concatenate(([0.0], np.cumsum(areas)))
    return (rs, re, rv, rc)


def test_condition_specific_poison_exon_short_slivers_and_retained_introns(tmp_path: Path):
    """Regression test modeled on SRSF2 (NMD poison cassette exon in SMG1i only) and NFYA (15-bp alt-SS disjoin slivers)."""
    gtf_p = tmp_path / "merged_pre_prune.gtf"
    gtf_p.write_text(
        # --- Locus 1: SRSF2-like minus-strand gene with elevated intronic retention background ---
        # Guide MANE Select (3 exons; retains 3'-UTR intron 1563..2060 in DMSO):
        'chr17\tGENCODE\ttranscript\t1115\t4331\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "ENST_SRSF2_MANE"; cleaner_origin "guide"; tag "MANE_Select";\n'
        'chr17\tGENCODE\texon\t1115\t2158\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "ENST_SRSF2_MANE";\n'
        'chr17\tGENCODE\texon\t3154\t3464\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "ENST_SRSF2_MANE";\n'
        'chr17\tGENCODE\texon\t3799\t4331\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "ENST_SRSF2_MANE";\n'
        # SMG1i-specific 5-exon poison-exon isoform (104-bp cassette exon [2772, 2875] -> split into two 52-bp bins!):
        'chr17\tAC\ttranscript\t1180\t4331\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel1"; cleaner_origin "stringtie_novel";\n'
        'chr17\tAC\texon\t1180\t1562\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel1";\n'
        'chr17\tAC\texon\t2061\t2158\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel1";\n'
        'chr17\tAC\texon\t2772\t2875\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel1";\n'
        'chr17\tAC\texon\t3154\t3464\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel1";\n'
        'chr17\tAC\texon\t3799\t4331\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel1";\n'
        # SMG1i 4-exon 3'-UTR-spliced isoform skipping the poison exon:
        'chr17\tAC\ttranscript\t1180\t4331\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel2"; cleaner_origin "stringtie_novel";\n'
        'chr17\tAC\texon\t1180\t1562\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel2";\n'
        'chr17\tAC\texon\t2061\t2158\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel2";\n'
        'chr17\tAC\texon\t3154\t3464\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel2";\n'
        'chr17\tAC\texon\t3799\t4331\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.novel2";\n'
        # Genuine unspliced retained-intron artifact bridging across CDS intron 3465..3798 at intronic noise depth:
        'chr17\tAC\ttranscript\t1180\t4331\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.bogus_ri"; cleaner_origin "stringtie_novel";\n'
        'chr17\tAC\texon\t1180\t1562\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.bogus_ri";\n'
        'chr17\tAC\texon\t2061\t2158\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.bogus_ri";\n'
        'chr17\tAC\texon\t3154\t4331\t.\t-\t.\tgene_id "G_SRSF2"; transcript_id "G_SRSF2.bogus_ri";\n'
        # --- Locus 2: Low-PSI (4% PSI) poison exon whose base depth (120) is BELOW 2x intronic depth (90),
        #     but confirmed by 80 split reads on BOTH flanking junctions in SMG1i ---
        'chr17\tGENCODE\ttranscript\t10001\t14000\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_GUIDE"; cleaner_origin "guide"; tag "MANE_Select";\n'
        'chr17\tGENCODE\texon\t10001\t10400\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_GUIDE";\n'
        'chr17\tGENCODE\texon\t13601\t14000\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_GUIDE";\n'
        'chr17\tAC\ttranscript\t10001\t14000\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_POISON"; cleaner_origin "stringtie_novel";\n'
        'chr17\tAC\texon\t10001\t10400\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_POISON";\n'
        'chr17\tAC\texon\t11801\t11910\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_POISON";\n'
        'chr17\tAC\texon\t13601\t14000\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_POISON";\n'
        # Cryptic 0.1% splice noise (2 reads vs 2000 gene reads) with intronic-level internal exon -> must be pruned!
        'chr17\tAC\ttranscript\t10001\t14000\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_CRYPTIC"; cleaner_origin "catalog_promoted";\n'
        'chr17\tAC\texon\t10001\t10400\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_CRYPTIC";\n'
        'chr17\tAC\texon\t12501\t12620\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_CRYPTIC";\n'
        'chr17\tAC\texon\t13601\t14000\t.\t+\t.\tgene_id "G_LOWPSI"; transcript_id "TX_LP_CRYPTIC";\n'
        # --- Locus 3: NFYA-like gene with 15-bp disjoin sliver on constitutive internal exon [21001, 21135] ---
        'chr17\tGENCODE\ttranscript\t20001\t25000\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_MANE"; cleaner_origin "guide"; tag "MANE_Select";\n'
        'chr17\tGENCODE\texon\t20001\t20200\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_MANE";\n'
        'chr17\tGENCODE\texon\t21001\t21135\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_MANE";\n'
        'chr17\tGENCODE\texon\t22501\t22600\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_MANE";\n'
        'chr17\tGENCODE\texon\t24501\t25000\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_MANE";\n'
        # Dominant exon-skipping catalog isoform sharing [21001, 21135]:
        'chr17\tGENCODE\ttranscript\t20001\t25000\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_SHORT"; cleaner_origin "catalog_promoted";\n'
        'chr17\tGENCODE\texon\t20001\t20200\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_SHORT";\n'
        'chr17\tGENCODE\texon\t21001\t21135\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_SHORT";\n'
        'chr17\tGENCODE\texon\t24501\t25000\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_SHORT";\n'
        # Unexpressed alt-3'-SS isoform starting at 21016 (creates a 15-bp sliver [21001, 21015]!):
        'chr17\tGENCODE\ttranscript\t20001\t25000\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_UNEXP_ALT"; cleaner_origin "catalog_promoted";\n'
        'chr17\tGENCODE\texon\t20001\t20200\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_UNEXP_ALT";\n'
        'chr17\tGENCODE\texon\t21016\t21135\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_UNEXP_ALT";\n'
        'chr17\tGENCODE\texon\t24501\t25000\t.\t+\t.\tgene_id "G_NFYA"; transcript_id "TX_NFYA_UNEXP_ALT";\n',
        encoding="utf-8",
    )

    # DMSO: poison exon absent (only intronic depth=60 in 2158..3153); 3'-UTR exon 1114..2158 fully covered at 5000
    rle_dmso_minus = _make_rle(
        [
            (1114, 2158, 5000.0),
            (2158, 3153, 80.0),
            (3153, 3464, 5200.0),
            (3464, 3798, 40.0),
            (3798, 4331, 5000.0),
        ]
    )
    # SMG1i: poison exon [2771, 2875) has depth=2800 while flanking 3' intron [2158, 2771) has elevated depth=600
    # (ratio = 4.67x, which previously failed coverage_floor=2.0 due to the 2.59x 52-bp bin penalty!)
    rle_smg1i_minus = _make_rle(
        [
            (1114, 1562, 6500.0),
            (1562, 2060, 1200.0),
            (2060, 2158, 7200.0),
            (2158, 2771, 600.0),
            (2771, 2875, 2800.0),
            (2875, 3153, 500.0),
            (3153, 3464, 9000.0),
            (3464, 3798, 60.0),
            (3798, 4331, 8500.0),
        ]
    )
    rle_plus_common = _make_rle(
        [
            # G_LOWPSI: intronic background = 90, low-PSI poison exon [11800, 11910) = 120 (< 2x!), cryptic [12500, 12620) = 90
            (10000, 10400, 2500.0),
            (10400, 11800, 90.0),
            (11800, 11910, 120.0),
            (11910, 13600, 90.0),
            (13600, 14000, 2500.0),
            # G_NFYA: uniform depth=25 across constitutive exons (including 15-bp sliver [21000, 21015)), intronic=0.2
            (20000, 20200, 25.0),
            (21000, 21135, 25.0),
            (22500, 22600, 10.0),
            (24500, 25000, 25.0),
        ]
    )

    dig_dmso = SampleBamDigest(
        sample_id="DMSO_sr",
        strandedness="reverse",
        is_paired=True,
        mean_read_length=150.0,
        n_primary_reads=100_000,
        rle_by_cs={("chr17", "-"): rle_dmso_minus, ("chr17", "+"): rle_plus_common},
        sj_table={
            ("chr17", 2159, 3153, "-"): (4200.0, 0.0),
            ("chr17", 3465, 3798, "-"): (4300.0, 0.0),
            ("chr17", 10401, 13600, "+"): (2000.0, 0.0),
            ("chr17", 20201, 21000, "+"): (40.0, 0.0),
            ("chr17", 21136, 22500, "+"): (15.0, 0.0),
            ("chr17", 22601, 24500, "+"): (15.0, 0.0),
            ("chr17", 21136, 24500, "+"): (30.0, 0.0),
        },
    )
    dig_smg1i = SampleBamDigest(
        sample_id="SMG1i_sr",
        strandedness="reverse",
        is_paired=True,
        mean_read_length=150.0,
        n_primary_reads=100_000,
        rle_by_cs={("chr17", "-"): rle_smg1i_minus, ("chr17", "+"): rle_plus_common},
        sj_table={
            ("chr17", 1563, 2060, "-"): (4700.0, 0.0),
            ("chr17", 2159, 2771, "-"): (1900.0, 0.0),
            ("chr17", 2876, 3153, "-"): (1850.0, 0.0),
            ("chr17", 2159, 3153, "-"): (2675.0, 0.0),
            ("chr17", 3465, 3798, "-"): (4300.0, 0.0),
            ("chr17", 10401, 13600, "+"): (2000.0, 0.0),
            ("chr17", 10401, 11800, "+"): (80.0, 0.0),
            ("chr17", 11911, 13600, "+"): (82.0, 0.0),
            ("chr17", 10401, 12500, "+"): (2.0, 0.0),
            ("chr17", 12621, 13600, "+"): (2.0, 0.0),
            ("chr17", 20201, 21000, "+"): (45.0, 0.0),
            ("chr17", 21136, 22500, "+"): (18.0, 0.0),
            ("chr17", 22601, 24500, "+"): (18.0, 0.0),
            ("chr17", 21136, 24500, "+"): (35.0, 0.0),
        },
    )

    pruned, audit_df, eb = prune_transcriptome_against_evidence(
        load_gtf(gtf_p),
        [dig_dmso, dig_smg1i],
        {"DMSO_sr": "DMSO", "SMG1i_sr": "SMG1i"},
        protect_guides=True,
        unexpressed_genes="keep_all",
    )

    # 1. SRSF2 poison exon (novel1) + 3'-UTR-spliced (novel2) + guide MUST survive; bogus retained intron MUST be pruned
    srsf2_kept = {t.transcript_id for t in pruned.genes["G_SRSF2"].transcripts}
    assert srsf2_kept == {"ENST_SRSF2_MANE", "G_SRSF2.novel1", "G_SRSF2.novel2"}
    ri_row = audit_df[audit_df["transcript_id"] == "G_SRSF2.bogus_ri"].iloc[0]
    assert ri_row["action"] == "pruned"
    assert ri_row["reason"] == "unsupported_internal_or_retained_intron"

    # 2. Low-PSI (4%) junction-confirmed poison exon survives despite <2x intronic depth; 0.1% cryptic artifact is pruned
    lowpsi_kept = {t.transcript_id for t in pruned.genes["G_LOWPSI"].transcripts}
    assert lowpsi_kept == {"TX_LP_GUIDE", "TX_LP_POISON"}
    cryp_row = audit_df[audit_df["transcript_id"] == "TX_LP_CRYPTIC"].iloc[0]
    assert cryp_row["action"] == "pruned"
    assert cryp_row["reason"] == "unsupported_internal_or_retained_intron"

    # 3. NFYA 15-bp disjoin sliver [21001, 21015] has identical fold-over-intron ratio to [21016, 21135] and is supported!
    nfya_bins = eb.exon_bins_df[eb.exon_bins_df["gene_id"] == "G_NFYA"]
    sliver_bin = nfya_bins[(nfya_bins["start"] == 21001) & (nfya_bins["end"] == 21015)].iloc[0]
    body_bin = nfya_bins[(nfya_bins["start"] == 21016)].iloc[0]
    assert bool(sliver_bin["supported"]) is True
    assert np.isclose(sliver_bin["max_cond_median_ratio"], body_bin["max_cond_median_ratio"], rtol=1e-4)
    nfya_kept = {t.transcript_id for t in pruned.genes["G_NFYA"].transcripts}
    assert nfya_kept == {"TX_NFYA_MANE", "TX_NFYA_SHORT"}
