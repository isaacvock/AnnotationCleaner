from __future__ import annotations

import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import pysam
import yaml

from annotcleaner.bam_digest import SampleBamDigest
from annotcleaner.end_caller import CalledEndPeak, EndPeakCatalog
from annotcleaner.gtf_graph import load_gtf
from annotcleaner.trim_engine import trim_reference_transcriptome
from config import resolve_config
from samples import load_samples
from validation import validate_resolved_config

from test_end_to_end_routes import (
    _build_tool_env,
    _stage_temp_project,
    _write_coordinate_sorted_pe_bam,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
CLEANFLOW_PATH = REPO_ROOT / "config" / "bin" / "cleanflow.py"


def _load_cleanflow():
    spec = importlib.util.spec_from_file_location("cleanflow_rd", CLEANFLOW_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _make_rle(intervals_0b_with_depth: List[Tuple[int, int, float]]):
    ordered = sorted(intervals_0b_with_depth, key=lambda x: x[0])
    rs = np.array([x[0] for x in ordered], dtype=np.int32)
    re = np.array([x[1] for x in ordered], dtype=np.int32)
    rv = np.array([x[2] for x in ordered], dtype=np.float32)
    areas = (re - rs).astype(np.float64) * rv.astype(np.float64)
    rc = np.concatenate(([0.0], np.cumsum(areas)))
    return (rs, re, rv, rc)


def test_cleanflow_and_validation_trim_reference_all_recipes_and_parity(tmp_path: Path):
    """Verify Snakedeploy-isolated `cleanflow.py` and `workflow/lib/validation.py` across all 3 `trim_reference` recipes."""
    ws = tmp_path / "snakedeploy_rd"
    shutil.copytree(REPO_ROOT / "config", ws / "config")
    assert not (ws / "workflow").exists()

    clean_env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}

    def run_cf(*cf_args: str, check: bool = True) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, "config/bin/cleanflow.py", *cf_args],
            cwd=str(ws),
            env=clean_env,
            capture_output=True,
            text=True,
            check=check,
        )

    routes_out = run_cf("list", "routes").stdout
    assert "trim_reference" in routes_out

    recipes_out = run_cf("list", "recipes", "--route", "trim_reference").stdout
    for rec in ("mane_sr", "mane_lr_or_mix", "mane_multimodal"):
        assert rec in recipes_out

    fa = ws / "genome.fa"
    gtf = ws / "mane_select.gtf"
    cat = ws / "gencode_v50.gtf"
    for p in (fa, gtf, cat):
        p.write_text("placeholder\n", encoding="utf-8")

    for rec in ("mane_sr", "mane_lr_or_mix", "mane_multimodal"):
        rname = f"run_{rec}"
        run_cf(
            "init-run",
            "--route",
            "trim_reference",
            "--recipe",
            rec,
            "--genome",
            "hg38",
            "--run-name",
            rname,
            "--overwrite",
        )
        (ws / "config/references/hg38.yaml").write_text(
            yaml.safe_dump(
                {
                    "reference": {
                        "name": "hg38",
                        "fasta": str(fa),
                        "gtf": str(gtf),
                        "catalog_gtf": str(cat),
                        "indexes": {"star": None, "minimap2": None},
                    }
                },
                sort_keys=False,
            ),
            encoding="utf-8",
        )
        (ws / f"config/samples/{rname}.tsv").write_text(
            "sample_id\tcondition\tassay_role\tsra_id\tsra_layout\tstrandedness\n"
            "WT_sr\tWT\tshort_rna\tSRR200001\tpaired\treverse\n"
            "KO_sr\tKO\tshort_rna\tSRR200002\tpaired\treverse\n",
            encoding="utf-8",
        )
        exp = run_cf("explain")
        assert "Route          : trim_reference" in exp.stdout
        assert "terminal_trimming" in exp.stdout
        assert "salmon" in exp.stdout
        val = run_cf("validate")
        assert f"OK: Validated config/runs/{rname}.yaml" in val.stdout

    # Long-read-only and 3'-end-only sample sheets must auto-disable Salmon/JCC cleanly on `mane_multimodal`
    for role_only, aligner_expected in (("long_rna", "minimap2"), ("end_3p", "star")):
        (ws / "config/samples/run_mane_multimodal.tsv").write_text(
            "sample_id\tcondition\tassay_role\tsra_id\tsra_layout\tstrandedness\n"
            f"S1\tWT\t{role_only}\tSRR300001\tsingle\tforward\n",
            encoding="utf-8",
        )
        exp_no_sr = run_cf("explain")
        for line in exp_no_sr.stdout.splitlines():
            if line.startswith("Active tools"):
                assert aligner_expected in line
                assert "salmon" not in line
            if line.startswith("Enabled modules"):
                assert "quantification" not in line
                assert "jcc_evaluation" not in line
        val_no_sr = run_cf("validate")
        assert "OK: Validated" in val_no_sr.stdout

    # Exact validation error parity between self-contained cleanflow.py and workflow/lib/validation.py
    cf = _load_cleanflow()
    cf_res = cf.resolve_config(ws / "config/config.yaml")
    lib_res = resolve_config(ws / "config/config.yaml")
    cf_rows, cf_fields = cf.load_samples(cf_res["samples"], ws)
    lib_rows, lib_fields = load_samples(lib_res["samples"], ws)

    for mutator, expected_msg in (
        (
            lambda d: d["modules"]["terminal_trimming"].__setitem__("enabled", False),
            "Route 'trim_reference' requires modules.terminal_trimming.enabled: true",
        ),
        (
            lambda d: d["modules"]["assembly"].__setitem__("enabled", True),
            "Route 'trim_reference' preserves fixed reference transcripts 1-to-1 and cannot enable modules.assembly",
        ),
        (
            lambda d: d["modules"]["terminal_trimming"].__setitem__("ends", "invalid_end"),
            "terminal_trimming.ends must be one of",
        ),
        (
            lambda d: d["modules"]["end_calling"].__setitem__("enabled", False),
            "Route 'trim_reference' with only end_5p/end_3p samples requires modules.end_calling.enabled: true",
        ),
        (
            lambda d: d["modules"]["quantification"].__setitem__("enabled", True),
            "At least one 'short_rna' sample is required when quantification or jcc_evaluation is enabled",
        ),
    ):
        c_copy = yaml.safe_load(yaml.safe_dump(cf_res))
        l_copy = yaml.safe_load(yaml.safe_dump(lib_res))
        mutator(c_copy)
        mutator(l_copy)
        c_errs, c_warns = cf.validate_resolved_config(c_copy, cf_rows, cf_fields)
        l_errs, l_warns = validate_resolved_config(l_copy, lib_rows, lib_fields)
        assert (c_errs, c_warns) == (l_errs, l_warns)
        assert any(expected_msg in e for e in l_errs)


def test_trim_reference_engine_multimodal_power_gates_apa_and_invariants(tmp_path: Path):
    """Unit-test all 3 evidence tiers, power gates, multi-condition APA, SR distal guard, 5' auto rule, and 1-to-1 CDS invariance."""
    seq = list("G" * 90000)
    # G_HIGH_PELT_PLUS (+): true 3' cleavage ~3600 (AATAAA at 1-based 3578..3583) inside annotated exon [3001, 5000]
    seq[3577:3583] = list("AATAAA")
    # G_HIGH_MINUS_ZERO (-): annotated 3' exon [11001, 13000], true cleavage ~12400 -> RNA AATAAA 22nt upstream on - strand (genomic 12417..12422 = TTTATT)
    seq[12416:12422] = list("TTTATT")

    fa_p = tmp_path / "genome.fa"
    fa_p.write_text(">chr1\n" + "".join(seq) + "\n", encoding="utf-8")

    gtf_p = tmp_path / "mane.gtf"
    gtf_p.write_text(
        # 1. G_HIGH_PELT_PLUS (+): well-powered (150x -> 4x readthrough), CDS ends at 3200, MANE 3' end 5000 -> trim to ~3600!
        'chr1\tGENCODE\ttranscript\t1001\t5000\t.\t+\t.\tgene_id "G_HIGH_PELT_PLUS"; transcript_id "ENST_G1"; gene_name "G1"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t1001\t1400\t.\t+\t.\tgene_id "G_HIGH_PELT_PLUS"; transcript_id "ENST_G1";\n'
        'chr1\tGENCODE\texon\t3001\t5000\t.\t+\t.\tgene_id "G_HIGH_PELT_PLUS"; transcript_id "ENST_G1";\n'
        'chr1\tGENCODE\tCDS\t1151\t1400\t.\t+\t0\tgene_id "G_HIGH_PELT_PLUS"; transcript_id "ENST_G1";\n'
        'chr1\tGENCODE\tCDS\t3001\t3200\t.\t+\t2\tgene_id "G_HIGH_PELT_PLUS"; transcript_id "ENST_G1";\n'
        # 2. G_HIGH_MINUS_ZERO (-): well-powered (120x -> 0x dead tail), CDS stops at 12700, 5' end has 150-bp fragment taper [14851..15000] -> trim 3' to ~12400, keep 5' at 15000!
        'chr1\tGENCODE\ttranscript\t11001\t15000\t.\t-\t.\tgene_id "G_HIGH_MINUS_ZERO"; transcript_id "ENST_G2"; gene_name "G2"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t11001\t13000\t.\t-\t.\tgene_id "G_HIGH_MINUS_ZERO"; transcript_id "ENST_G2";\n'
        'chr1\tGENCODE\texon\t14501\t15000\t.\t-\t.\tgene_id "G_HIGH_MINUS_ZERO"; transcript_id "ENST_G2";\n'
        'chr1\tGENCODE\tCDS\t12701\t13000\t.\t-\t0\tgene_id "G_HIGH_MINUS_ZERO"; transcript_id "ENST_G2";\n'
        'chr1\tGENCODE\tCDS\t14501\t14800\t.\t-\t0\tgene_id "G_HIGH_MINUS_ZERO"; transcript_id "ENST_G2";\n'
        # 3. G_LOW_POWER (+): expressed at 5x depth (< 20x SR threshold) with 0x distal UTR -> MUST stay 100% untouched!
        'chr1\tGENCODE\ttranscript\t20001\t24000\t.\t+\t.\tgene_id "G_LOW_POWER"; transcript_id "ENST_G3"; gene_name "G3"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t20001\t20300\t.\t+\t.\tgene_id "G_LOW_POWER"; transcript_id "ENST_G3";\n'
        'chr1\tGENCODE\texon\t21001\t24000\t.\t+\t.\tgene_id "G_LOW_POWER"; transcript_id "ENST_G3";\n'
        'chr1\tGENCODE\tCDS\t20051\t20300\t.\t+\t0\tgene_id "G_LOW_POWER"; transcript_id "ENST_G3";\n'
        'chr1\tGENCODE\tCDS\t21001\t21200\t.\t+\t1\tgene_id "G_LOW_POWER"; transcript_id "ENST_G3";\n'
        # 4. G_SILENT (+): 0 reads -> MUST stay 100% untouched!
        'chr1\tGENCODE\ttranscript\t26001\t28000\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "ENST_G4"; gene_name "G4"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t26001\t26300\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "ENST_G4";\n'
        'chr1\tGENCODE\texon\t27001\t28000\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "ENST_G4";\n'
        # 5. G_TANDEM_APA (+): CondA stops at 31400; CondB expresses distal APA to 32200 (depth=55 vs 180 proximal = 30.5% >= 15%), while 32201..33500 is 0 in both -> trim ONLY to ~32200!
        'chr1\tGENCODE\ttranscript\t30001\t33500\t.\t+\t.\tgene_id "G_TANDEM_APA"; transcript_id "ENST_G5"; gene_name "G5"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t30001\t30300\t.\t+\t.\tgene_id "G_TANDEM_APA"; transcript_id "ENST_G5";\n'
        'chr1\tGENCODE\texon\t31001\t33500\t.\t+\t.\tgene_id "G_TANDEM_APA"; transcript_id "ENST_G5";\n'
        # 6. G_FULL_LEN (+): sustained 90x depth all the way to 38000 -> MUST stay 100% untouched!
        'chr1\tGENCODE\ttranscript\t36001\t38000\t.\t+\t.\tgene_id "G_FULL_LEN"; transcript_id "ENST_G6"; gene_name "G6"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t36001\t36300\t.\t+\t.\tgene_id "G_FULL_LEN"; transcript_id "ENST_G6";\n'
        'chr1\tGENCODE\texon\t37001\t38000\t.\t+\t.\tgene_id "G_FULL_LEN"; transcript_id "ENST_G6";\n'
        # 7. G_LR_DROPOUT_GUARD (+): cDNA LR peak at 41400 (truncating 1600 bp), but SR sustains 75x depth continuously to 43000 -> guard MUST veto truncation!
        'chr1\tGENCODE\ttranscript\t40001\t43000\t.\t+\t.\tgene_id "G_LR_DROPOUT_GUARD"; transcript_id "ENST_G7"; gene_name "G7"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t40001\t40300\t.\t+\t.\tgene_id "G_LR_DROPOUT_GUARD"; transcript_id "ENST_G7";\n'
        'chr1\tGENCODE\texon\t41001\t43000\t.\t+\t.\tgene_id "G_LR_DROPOUT_GUARD"; transcript_id "ENST_G7";\n'
        # 8. G_ORTHO_5P_AND_3P (+): orthogonal CAGE TSS peak at 50180 (inside 5' UTR before ATG at 50300) + QuantSeq CPAS peak at 52250 (after stop at 51400) -> BOTH trimmed!
        'chr1\tGENCODE\ttranscript\t50001\t53000\t.\t+\t.\tgene_id "G_ORTHO_5P_AND_3P"; transcript_id "ENST_G8"; gene_name "G8"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t50001\t50500\t.\t+\t.\tgene_id "G_ORTHO_5P_AND_3P"; transcript_id "ENST_G8";\n'
        'chr1\tGENCODE\texon\t51201\t53000\t.\t+\t.\tgene_id "G_ORTHO_5P_AND_3P"; transcript_id "ENST_G8";\n'
        'chr1\tGENCODE\tCDS\t50301\t50500\t.\t+\t0\tgene_id "G_ORTHO_5P_AND_3P"; transcript_id "ENST_G8";\n'
        'chr1\tGENCODE\tCDS\t51201\t51400\t.\t+\t1\tgene_id "G_ORTHO_5P_AND_3P"; transcript_id "ENST_G8";\n',
        encoding="utf-8",
    )
    orig_gtf = load_gtf(gtf_p)

    rle_plus_cond_a = _make_rle(
        [
            # G1: 5' taper [1000,1150)=15, body [1150,1400)=150, 3' body [3000,3600)=150, readthrough [3600,5000)=4
            (1000, 1150, 15.0),
            (1150, 1400, 150.0),
            (3000, 3600, 150.0),
            (3600, 5000, 4.0),
            # G3 (low power): 5x body, 0x distal
            (20000, 20300, 5.0),
            (21000, 21500, 5.0),
            # G5 (tandem APA CondA): proximal only [31000, 31400)=180
            (30000, 30300, 180.0),
            (31000, 31400, 180.0),
            # G6 (full length): [37000, 38000)=90
            (36000, 36300, 90.0),
            (37000, 38000, 90.0),
            # G7 (SR sustains full 3' UTR [41000, 43000)=75)
            (40000, 40300, 80.0),
            (41000, 43000, 75.0),
            # G8 (orthogonal CAGE + QuantSeq): continuous coverage [50179, 50500) and [51200, 52250)
            (50179, 50500, 85.0),
            (51200, 52250, 85.0),
        ]
    )
    rle_plus_cond_b = _make_rle(
        [
            (1000, 1150, 15.0),
            (1150, 1400, 150.0),
            (3000, 3600, 150.0),
            (3600, 5000, 4.0),
            (20000, 20300, 5.0),
            (21000, 21500, 5.0),
            # G5 (tandem APA CondB): proximal [31000, 31400)=180 AND distal [31400, 32200)=55, dead [32200, 33500)=0!
            (30000, 30300, 180.0),
            (31000, 31400, 180.0),
            (31400, 32200, 55.0),
            (36000, 36300, 90.0),
            (37000, 38000, 90.0),
            (40000, 40300, 80.0),
            (41000, 43000, 75.0),
            (50179, 50500, 85.0),
            (51200, 52250, 85.0),
        ]
    )
    # Minus strand G2: smooth taper 12420->12380 into dead distal tail [11000, 12380)=0, plus 5' fragment taper [14850, 15000)=12
    rle_minus = _make_rle(
        [
            (12380, 12400, 8.0),
            (12400, 12420, 35.0),
            (12420, 13000, 120.0),
            (14500, 14850, 120.0),
            (14850, 15000, 12.0),
        ]
    )

    dig_a = SampleBamDigest(
        "SR_A", "reverse", True, 150.0, 50_000, {("chr1", "+"): rle_plus_cond_a, ("chr1", "-"): rle_minus}
    )
    dig_b = SampleBamDigest(
        "SR_B", "reverse", True, 150.0, 50_000, {("chr1", "+"): rle_plus_cond_b, ("chr1", "-"): rle_minus}
    )

    peak_cat = EndPeakCatalog(
        tss_by_gene={
            "G_ORTHO_5P_AND_3P": [
                CalledEndPeak(
                    peak_id="TSS_G8_1",
                    gene_id="G_ORTHO_5P_AND_3P",
                    chrom="chr1",
                    strand="+",
                    kind="TSS",
                    cluster_start=50175,
                    cluster_end=50190,
                    summit_pos=50180,
                    anchor_pos=50180,
                    total_reads=45,
                    tagged_reads=20,
                    max_cond_usage=1.0,
                    is_annotated=False,
                    motif_tier=1,
                    false_priming_flag=False,
                    sample_counts={"CAGE_A": 45},
                    assay_source="end_seq",
                    end_seq_reads=45,
                )
            ]
        },
        cpas_by_gene={
            "G_LR_DROPOUT_GUARD": [
                CalledEndPeak(
                    peak_id="CPAS_G7_LR",
                    gene_id="G_LR_DROPOUT_GUARD",
                    chrom="chr1",
                    strand="+",
                    kind="CPAS",
                    cluster_start=41390,
                    cluster_end=41410,
                    summit_pos=41400,
                    anchor_pos=41400,
                    total_reads=18,
                    tagged_reads=18,
                    max_cond_usage=1.0,
                    is_annotated=False,
                    motif_tier=1,
                    false_priming_flag=False,
                    sample_counts={"LR_A": 18},
                    assay_source="long_rna",
                    long_read_reads=18,
                )
            ],
            "G_ORTHO_5P_AND_3P": [
                CalledEndPeak(
                    peak_id="CPAS_G8_1",
                    gene_id="G_ORTHO_5P_AND_3P",
                    chrom="chr1",
                    strand="+",
                    kind="CPAS",
                    cluster_start=52240,
                    cluster_end=52260,
                    summit_pos=52250,
                    anchor_pos=52250,
                    total_reads=55,
                    tagged_reads=30,
                    max_cond_usage=1.0,
                    is_annotated=False,
                    motif_tier=2,
                    false_priming_flag=False,
                    sample_counts={"QSEQ_A": 55},
                    assay_source="end_seq",
                    end_seq_reads=55,
                )
            ],
        },
        direct_intron_links={},
        all_peaks_df=pd.DataFrame(),
    )

    conds = {
        "SR_A": "CondA",
        "SR_B": "CondB",
        "LR_A": "CondA",
        "CAGE_A": "CondA",
        "QSEQ_A": "CondA",
    }

    trimmed, audit_df = trim_reference_transcriptome(
        gtf=load_gtf(gtf_p),
        fasta_path=fa_p,
        sample_conditions=conds,
        short_digests=[dig_a, dig_b],
        peak_catalog=peak_cat,
        end_5p_sample_ids=["CAGE_A"],
        end_3p_sample_ids=["QSEQ_A"],
        long_rna_sample_ids=["LR_A"],
        ends="auto",
        allow_extension=False,
    )

    # Strict 1-to-1 gene, transcript ID, intron-chain, tag, and CDS invariance
    assert list(trimmed.genes.keys()) == list(orig_gtf.genes.keys())
    orig_tx_map = orig_gtf.transcript_map()
    trim_tx_map = trimmed.transcript_map()
    assert list(trim_tx_map.keys()) == list(orig_tx_map.keys())
    for tid, o_tx in orig_tx_map.items():
        t_tx = trim_tx_map[tid]
        assert t_tx.gene_id == o_tx.gene_id
        assert t_tx.introns == o_tx.introns
        assert t_tx.cds_blocks == o_tx.cds_blocks
        assert "MANE_Select" in t_tx.tags

    by_gid = audit_df.set_index("gene_id")

    # G1 (+): PELT + AATAAA snap ~3600; 5' untouched
    assert 3585 <= trim_tx_map["ENST_G1"].three_prime_coord <= 3615
    assert trim_tx_map["ENST_G1"].five_prime_coord == 1001
    assert by_gid.loc["G_HIGH_PELT_PLUS", "tier_3p"] == "tier2_pelt_pas"

    # G2 (-): 3' trimmed inward to ~12395 (AATAAA snap on minus strand); 5' untouched at 15000 despite 5' taper!
    assert 12380 <= trim_tx_map["ENST_G2"].three_prime_coord <= 12415
    assert trim_tx_map["ENST_G2"].five_prime_coord == 15000
    assert by_gid.loc["G_HIGH_MINUS_ZERO", "status_5p"] == "untouched_no_orthogonal_5p_evidence"

    # G3 (low power 5x) and G4 (silent 0x): 100% untouched
    assert trim_tx_map["ENST_G3"].exons == orig_tx_map["ENST_G3"].exons
    assert by_gid.loc["G_LOW_POWER", "status_3p"] == "untouched_low_power"
    assert trim_tx_map["ENST_G4"].exons == orig_tx_map["ENST_G4"].exons
    assert by_gid.loc["G_SILENT", "status_3p"] == "untouched_low_power"

    # G5 (2-condition tandem APA): preserves CondB's distal 32200 UTR while trimming dead 32201..33500!
    assert 32180 <= trim_tx_map["ENST_G5"].three_prime_coord <= 32220

    # G6 (full length supported) and G7 (cDNA LR peak vetoed by continuous SR distal coverage): 100% untouched!
    assert trim_tx_map["ENST_G6"].exons == orig_tx_map["ENST_G6"].exons
    assert by_gid.loc["G_FULL_LEN", "status_3p"] == "untouched_full_length_supported"
    assert trim_tx_map["ENST_G7"].exons == orig_tx_map["ENST_G7"].exons
    assert by_gid.loc["G_LR_DROPOUT_GUARD", "status_3p"] == "untouched_full_length_supported"

    # G8 (orthogonal CAGE 5' peak + QuantSeq 3' peak): BOTH 5' and 3' trimmed cleanly outside intact CDS!
    assert trim_tx_map["ENST_G8"].five_prime_coord == 50180
    assert trim_tx_map["ENST_G8"].three_prime_coord == 52250
    assert str(by_gid.loc["G_ORTHO_5P_AND_3P", "tier_5p"]).startswith("tier1_end_peak")
    assert str(by_gid.loc["G_ORTHO_5P_AND_3P", "tier_3p"]).startswith("tier1_end_peak")


def _write_polya_long_read_bam(
    bam_path: Path,
    chrom: str,
    chrom_len: int,
    genome_seq: str,
    tx_specs: List[Tuple[List[Tuple[int, int]], int]],
) -> None:
    """Write coordinate-sorted spliced long reads with 8-A soft-clipped 3' poly(A) tails."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": chrom_len}]}
    recs = []
    q_idx = 0
    for exons, count in tx_specs:
        cigar: List[Tuple[int, int]] = []
        seq_parts: List[str] = []
        for idx_e, (es, ee) in enumerate(exons):
            if idx_e > 0:
                prev_ee = exons[idx_e - 1][1]
                cigar.append((3, es - prev_ee - 1))
            cigar.append((0, ee - es + 1))
            seq_parts.append(genome_seq[es - 1 : ee])
        cigar.append((4, 8))
        full_seq = "".join(seq_parts) + ("A" * 8)
        for _ in range(count):
            q_idx += 1
            a = pysam.AlignedSegment()
            a.query_name = f"lr_{q_idx}"
            a.reference_id = 0
            a.reference_start = exons[0][0] - 1
            a.cigartuples = cigar
            a.query_sequence = full_seq
            a.flag = 0
            a.mapping_quality = 60
            a.set_tag("NH", 1)
            a.set_tag("XS", "+")
            recs.append(a)
    recs.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out_b:
        for r in recs:
            out_b.write(r)
    pysam.index(str(bam_path))


def test_live_snakemake_trim_reference_sr_2stage_jcc_and_lr_only_auto_no_jcc(tmp_path: Path):
    """Execute live Snakemake `trim_reference` runs for (1) short-read + 2-stage fastJCC and (2) long-read-only without Salmon/JCC."""
    env, bins = _build_tool_env()
    data_dir = tmp_path / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    chrom = "chr1"
    chrom_len = 55000
    rng = np.random.default_rng(91)
    bases = np.array(["A", "C", "G", "T"])
    seq_arr = list(bases[rng.integers(0, 4, size=chrom_len)])

    def stamp(pos1: int, motif: str) -> None:
        seq_arr[pos1 - 1 : pos1 - 1 + len(motif)] = list(motif)

    def make_canonical_intron(is1: int, ie1: int) -> None:
        stamp(is1, "GT")
        stamp(ie1 - 1, "AG")

    for is1, ie1 in ((1301, 2000), (2241, 3000), (6301, 6800), (9301, 9800)):
        make_canonical_intron(is1, ie1)
    stamp(3578, "AATAAA")

    bg_genes = []
    for idx in range(4):
        base = 14000 + idx * 7500
        e1 = (base + 1, base + 350)
        e2 = (base + 1201, base + 1550)
        e3 = (base + 2401, base + 3000)
        make_canonical_intron(e1[1] + 1, e2[0] - 1)
        make_canonical_intron(e2[1] + 1, e3[0] - 1)
        bg_genes.append((f"G_BG{idx+1}", f"TX_BG{idx+1}", [e1, e2, e3]))

    genome_seq = "".join(seq_arr)
    fasta_p = data_dir / "genome.fa"
    fasta_p.write_text(f">{chrom}\n{genome_seq}\n", encoding="utf-8")
    pysam.faidx(str(fasta_p))

    def fmt_tx_gtf(
        gid: str,
        tid: str,
        exons: List[Tuple[int, int]],
        cds_segs: Optional[List[Tuple[int, int]]] = None,
    ) -> str:
        attrs = f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}"; tag "MANE_Select"; gene_type "protein_coding"; transcript_type "protein_coding";'
        lines = [f"{chrom}\tGENCODE\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t+\t.\t{attrs}"]
        for s, e in exons:
            lines.append(f"{chrom}\tGENCODE\texon\t{s}\t{e}\t.\t+\t.\t{attrs}")
        if cds_segs:
            cum = 0
            for s, e in cds_segs:
                frame = (3 - (cum % 3)) % 3
                lines.append(f"{chrom}\tGENCODE\tCDS\t{s}\t{e}\t.\t+\t{frame}\t{attrs}")
                cum += e - s + 1
        return "\n".join(lines) + "\n"

    # MANE reference: G_TRIM has an overextended 3' exon [3001, 5200] (true end = 3600);
    # G_LOW has low expression (only 3 reads -> must NOT be trimmed!); G_SILENT has 0 reads.
    mane_gtf_p = data_dir / "mane_select.gtf"
    mane_gtf_p.write_text(
        fmt_tx_gtf(
            "G_TRIM",
            "ENST_TRIM",
            [(1001, 1300), (2001, 2240), (3001, 5200)],
            cds_segs=[(1101, 1300), (2001, 2240), (3001, 3199)],
        )
        + fmt_tx_gtf("G_LOW", "ENST_LOW", [(6001, 6300), (6801, 8500)])
        + fmt_tx_gtf("G_SILENT", "ENST_SILENT", [(9001, 9300), (9801, 11200)])
        + "".join(fmt_tx_gtf(gid, tid, exs) for gid, tid, exs in bg_genes),
        encoding="utf-8",
    )

    # Catalog GTF with extra isoforms -> MUST NOT leak any extra isoforms into trim_reference output!
    catalog_gtf_p = data_dir / "catalog_extra.gtf"
    catalog_gtf_p.write_text(
        mane_gtf_p.read_text(encoding="utf-8")
        + fmt_tx_gtf("G_TRIM", "ENST_TRIM_EXTRA_ISO", [(1001, 1300), (3001, 5200)]),
        encoding="utf-8",
    )

    # --- Live Run 1: `mane_sr` (short-read BAMs + 2-stage Stage 0 -> Final JCC trajectory) ---
    sr_bam_1 = data_dir / "sr_1.bam"
    sr_bam_2 = data_dir / "sr_2.bam"
    for idx_s, bp in enumerate((sr_bam_1, sr_bam_2), 1):
        _write_coordinate_sorted_pe_bam(
            bp,
            chrom,
            chrom_len,
            genome_seq,
            [
                ([(1001, 1300), (2001, 2240), (3001, 3600)], "+", 320),
                ([(6001, 6300), (6801, 7400)], "+", 4),  # Low coverage (< 20x) -> must stay untouched!
                *[(exs, "+", 220) for _, _, exs in bg_genes],
            ],
            seed=700 + idx_s,
        )

    proj_sr = _stage_temp_project(tmp_path / "run_sr")
    subprocess.run(
        [
            sys.executable,
            str(proj_sr / "config/bin/cleanflow.py"),
            "init-run",
            "--route",
            "trim_reference",
            "--recipe",
            "mane_sr",
            "--genome",
            "hg38",
            "--run-name",
            "live_trim_sr",
            "--overwrite",
        ],
        cwd=str(proj_sr),
        env=env,
        check=True,
    )
    (proj_sr / "config/references/hg38.yaml").write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(fasta_p),
                    "gtf": str(mane_gtf_p),
                    "catalog_gtf": str(catalog_gtf_p),
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    (proj_sr / "config/samples/live_trim_sr.tsv").write_text(
        "sample_id\tcondition\tassay_role\tbam\tstrandedness\n"
        f"SR_1\tWT\tshort_rna\t{sr_bam_1}\treverse\n"
        f"SR_2\tWT\tshort_rna\t{sr_bam_2}\treverse\n",
        encoding="utf-8",
    )

    subprocess.run(
        [bins["snakemake"], "--cores", "2", "--show-failed-logs"],
        cwd=str(proj_sr),
        env=env,
        check=True,
    )

    res_sr = proj_sr / "results/live_trim_sr"
    g0_sr = load_gtf(res_sr / "annotations/stage0_reference.gtf")
    gf_sr = load_gtf(res_sr / "annotations/final_cleaned.gtf")
    assert gf_sr.n_genes == g0_sr.n_genes
    assert gf_sr.n_transcripts == g0_sr.n_transcripts
    assert not (res_sr / "jcc/stage1").exists()  # Intermediate stage1 Salmon/JCC cleanly skipped!

    tx_map_sr = gf_sr.transcript_map()
    assert 3570 <= tx_map_sr["ENST_TRIM"].three_prime_coord <= 3625
    assert tx_map_sr["ENST_TRIM"].cds_blocks == g0_sr.transcript_map()["ENST_TRIM"].cds_blocks
    assert tx_map_sr["ENST_LOW"].exons == g0_sr.transcript_map()["ENST_LOW"].exons
    assert tx_map_sr["ENST_SILENT"].exons == g0_sr.transcript_map()["ENST_SILENT"].exons

    jcc_sum = pd.read_csv(res_sr / "jcc/jcc_trajectory_summary.tsv", sep="\t")
    assert list(jcc_sum["stage"]) == ["stage0", "stage2"]
    assert (res_sr / "jcc/jcc_trajectory_overview.png").stat().st_size > 5000

    # --- Live Run 2: `mane_lr_or_mix` with ONLY `long_rna` BAM (no `short_rna`, no Salmon/fastJCC) ---
    lr_bam = data_dir / "isoseq_flnc.bam"
    _write_polya_long_read_bam(
        lr_bam,
        chrom,
        chrom_len,
        genome_seq,
        [
            ([(1001, 1300), (2001, 2240), (3001, 3600)], 25),  # High-power poly(A) LR -> trim 5200 -> 3600!
            ([(6001, 6300), (6801, 7400)], 2),                 # Under-powered (< 10 LR reads) -> untouched!
        ],
    )

    proj_lr = _stage_temp_project(tmp_path / "run_lr")
    subprocess.run(
        [
            sys.executable,
            str(proj_lr / "config/bin/cleanflow.py"),
            "init-run",
            "--route",
            "trim_reference",
            "--recipe",
            "mane_lr_or_mix",
            "--genome",
            "hg38",
            "--run-name",
            "live_trim_lr_only",
            "--overwrite",
        ],
        cwd=str(proj_lr),
        env=env,
        check=True,
    )
    (proj_lr / "config/references/hg38.yaml").write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(fasta_p),
                    "gtf": str(mane_gtf_p),
                    "catalog_gtf": "",
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    (proj_lr / "config/samples/live_trim_lr_only.tsv").write_text(
        "sample_id\tcondition\tassay_role\tbam\tstrandedness\tlong_read_preset\n"
        f"LR_1\tWT\tlong_rna\t{lr_bam}\tforward\tsplice:hq\n",
        encoding="utf-8",
    )

    subprocess.run(
        [bins["snakemake"], "--cores", "2", "--show-failed-logs"],
        cwd=str(proj_lr),
        env=env,
        check=True,
    )

    res_lr = proj_lr / "results/live_trim_lr_only"
    gf_lr = load_gtf(res_lr / "annotations/final_cleaned.gtf")
    assert gf_lr.n_genes == g0_sr.n_genes
    assert gf_lr.n_transcripts == g0_sr.n_transcripts
    assert not (res_lr / "jcc").exists()  # Cleanly skipped Salmon + fastJCC on long-read-only cohort!

    tx_map_lr = gf_lr.transcript_map()
    assert tx_map_lr["ENST_TRIM"].three_prime_coord == 3600
    assert tx_map_lr["ENST_TRIM"].five_prime_coord == 1001
    assert tx_map_lr["ENST_LOW"].exons == g0_sr.transcript_map()["ENST_LOW"].exons
    assert tx_map_lr["ENST_SILENT"].exons == g0_sr.transcript_map()["ENST_SILENT"].exons
