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
