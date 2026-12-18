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
import pytest
import yaml

from annotcleaner.bam_digest import SampleBamDigest
from annotcleaner.gtf_graph import load_gtf
from annotcleaner.merge_engine import merge_sample_assemblies
from annotcleaner.prune_engine import prune_transcriptome_against_evidence
from config import resolve_config
from refs import catalog_gtf_path, primary_gtf_path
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
    spec = importlib.util.spec_from_file_location("cleanflow_rc", CLEANFLOW_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_cleanflow_and_validation_prune_then_augment_all_recipes_and_parity(tmp_path: Path):
    """Verify Snakedeploy-mode `cleanflow.py` and `workflow/lib/validation.py` across all 3 Route C recipes."""
    ws = tmp_path / "snakedeploy_rc"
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
    assert "prune_then_augment" in routes_out

    recipes_out = run_cf("list", "recipes", "--route", "prune_then_augment").stdout
    for rec in ("prune_augment_sr", "prune_augment_lr_or_mix", "prune_augment_multimodal"):
        assert rec in recipes_out

    fa = ws / "genome.fa"
    gtf = ws / "gencode_v50.gtf"
    explicit_cat = ws / "gencode_full_catalog.gtf"
    for p in (fa, gtf, explicit_cat):
        p.write_text("placeholder\n", encoding="utf-8")

    for rec in ("prune_augment_sr", "prune_augment_lr_or_mix", "prune_augment_multimodal"):
        rname = f"run_{rec}"
        run_cf(
            "init-run",
            "--route",
            "prune_then_augment",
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
                        "catalog_gtf": "",
                        "indexes": {"star": None, "minimap2": None},
                    }
                },
                sort_keys=False,
            ),
            encoding="utf-8",
        )
        (ws / f"config/samples/{rname}.tsv").write_text(
            "sample_id\tcondition\tassay_role\tpair_group\tsra_id\tsra_layout\tstrandedness\n"
            "WT_sr\tWT\tshort_rna\tWT\tSRR100001\tpaired\treverse\n"
            "KO_sr\tKO\tshort_rna\tKO\tSRR100002\tpaired\treverse\n"
            "WT_lr\tWT\tlong_rna\tWT\tSRR100003\tsingle\tforward\n",
            encoding="utf-8",
        )
        exp = run_cf("explain")
        assert "Route          : prune_then_augment" in exp.stdout
        assert "stringtie" in exp.stdout
        val = run_cf("validate")
        assert f"OK: Validated config/runs/{rname}.yaml" in val.stdout

    # Check catalog_gtf_path auto-fallback to primary_gtf_path on prune_then_augment
    resolved = resolve_config(ws / "config/config.yaml")
    assert catalog_gtf_path(resolved) == primary_gtf_path(resolved)
    resolved["reference"]["catalog_gtf"] = str(explicit_cat)
    assert catalog_gtf_path(resolved) == explicit_cat.resolve().as_posix()
    resolved["reference"]["catalog_gtf"] = ""

    # Parity check on failure modes between cleanflow.py and workflow/lib/validation.py
    cf = _load_cleanflow()
    cf_res = cf.resolve_config(ws / "config/config.yaml")
    lib_res = resolve_config(ws / "config/config.yaml")
    cf_rows, cf_fields = cf.load_samples(cf_res["samples"], ws)
    lib_rows, lib_fields = load_samples(lib_res["samples"], ws)

    for mutator, expected_msg in (
        (
            lambda d: d["modules"]["pruning"].__setitem__("enabled", False),
            "Route 'prune_then_augment' requires modules.pruning.enabled: true",
        ),
        (
            lambda d: d["modules"]["assembly"].__setitem__("enabled", False),
            "Route 'prune_then_augment' requires modules.assembly.enabled: true",
        ),
        (
            lambda d: d["modules"]["jcc_evaluation"].__setitem__("score_pruned_stage", "not_a_bool"),
            "jcc_evaluation.score_pruned_stage must be true or false",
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


def test_stage1a_longread_survival_active_guide_and_stage1b_catalog_promotion(tmp_path: Path):
    """Verify Stage 1a LR survival, silent-gene active-guide exclusion, no dead resurrection, and catalog promotion."""
    fa_p = tmp_path / "genome.fa"
    seq = list("G" * 12000)
    # Stamp canonical GT..AG splice sites and an in-frame 3-exon CDS on ENST_REASSEMBLED
    for js, je in ((1301, 2000), (2241, 3000), (1301, 2400), (2551, 3000), (1301, 2700), (2851, 3000), (6301, 6800), (6201, 6800)):
        seq[js - 1 : js + 1] = list("GT")
        seq[je - 2 : je] = list("AG")
    orf = "ATG" + ("GCT" * 131) + "TAA"  # 399 nt = 133 codons
    seq[1100:1300] = list(orf[:200])
    seq[2700:2850] = list(orf[200:350])
    seq[3000:3049] = list(orf[350:399])
    fa_p.write_text(">chr1\n" + "".join(seq) + "\n", encoding="utf-8")

    stage0_p = tmp_path / "stage0_gencode.gtf"
    stage0_p.write_text(
        # 1. ENST_SR_MAIN: expressed in short_rna
        'chr1\tGENCODE\ttranscript\t1001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_SR_MAIN"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t1001\t1300\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_SR_MAIN";\n'
        'chr1\tGENCODE\texon\t2001\t2240\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_SR_MAIN";\n'
        'chr1\tGENCODE\texon\t3001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_SR_MAIN";\n'
        # 2. ENST_LR_ONLY: 0 short_rna reads on cassette exon [2401,2550], but supported by 2 FLNC long reads!
        'chr1\tGENCODE\ttranscript\t1001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_LR_ONLY";\n'
        'chr1\tGENCODE\texon\t1001\t1300\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_LR_ONLY";\n'
        'chr1\tGENCODE\texon\t2401\t2550\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_LR_ONLY";\n'
        'chr1\tGENCODE\texon\t3001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_LR_ONLY";\n'
        # 3. ENST_RI_BOGUS: retained intron [1001,2240]->[3001,3500]; flanking intron 2241..3000 has reads, RI 1301..2000 has 0!
        'chr1\tGENCODE\ttranscript\t1001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_RI_BOGUS"; transcript_type "retained_intron";\n'
        'chr1\tGENCODE\texon\t1001\t2240\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_RI_BOGUS";\n'
        'chr1\tGENCODE\texon\t3001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_RI_BOGUS";\n'
        # 4. ENST_DEAD_SJ: 0 reads in SR and LR (must be pruned and NEVER resurrected!)
        'chr1\tGENCODE\ttranscript\t1001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_DEAD_SJ";\n'
        'chr1\tGENCODE\texon\t1001\t1300\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_DEAD_SJ";\n'
        'chr1\tGENCODE\texon\t2601\t2660\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_DEAD_SJ";\n'
        'chr1\tGENCODE\texon\t3001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_DEAD_SJ";\n'
        # 5. ENST_REASSEMBLED: coding GENCODE isoform with 1 weak SR SJ read (pruned in Stage 1a),
        #    then independently re-assembled by StringTie in Stage 1b -> must be promoted back with verified CDS!
        'chr1\tGENCODE\ttranscript\t1001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_REASSEMBLED"; transcript_type "protein_coding";\n'
        'chr1\tGENCODE\texon\t1001\t1300\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_REASSEMBLED";\n'
        'chr1\tGENCODE\texon\t2701\t2850\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_REASSEMBLED";\n'
        'chr1\tGENCODE\texon\t3001\t3500\t.\t+\t.\tgene_id "G_EXP"; transcript_id "ENST_REASSEMBLED";\n'
        'chr1\tGENCODE\tCDS\t1101\t1300\t.\t+\t0\tgene_id "G_EXP"; transcript_id "ENST_REASSEMBLED";\n'
        'chr1\tGENCODE\tCDS\t2701\t2850\t.\t+\t1\tgene_id "G_EXP"; transcript_id "ENST_REASSEMBLED";\n'
        'chr1\tGENCODE\tCDS\t3001\t3046\t.\t+\t1\tgene_id "G_EXP"; transcript_id "ENST_REASSEMBLED";\n'
        # 6. Silent gene G_SILENT (2 isoforms, 0 SR/LR reads)
        'chr1\tGENCODE\ttranscript\t6001\t7200\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "ENST_SIL_MANE"; tag "MANE_Select";\n'
        'chr1\tGENCODE\texon\t6001\t6300\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "ENST_SIL_MANE";\n'
        'chr1\tGENCODE\texon\t6801\t7200\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "ENST_SIL_MANE";\n'
        'chr1\tGENCODE\ttranscript\t6001\t7200\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "ENST_SIL_ALT";\n'
        'chr1\tGENCODE\texon\t6001\t6200\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "ENST_SIL_ALT";\n'
        'chr1\tGENCODE\texon\t6801\t7200\t.\t+\t.\tgene_id "G_SILENT"; transcript_id "ENST_SIL_ALT";\n',
        encoding="utf-8",
    )
    stage0_gtf = load_gtf(stage0_p)

    # Short-read digest: covers ENST_SR_MAIN exons at depth 40
    sr_rs = np.array([1000, 2000, 3000], dtype=np.int32)
    sr_re = np.array([1300, 2240, 3500], dtype=np.int32)
    sr_rv = np.array([40.0, 40.0, 40.0], dtype=np.float32)
    sr_rc = np.concatenate(([0.0], np.cumsum((sr_re - sr_rs).astype(np.float64) * sr_rv)))
    sr_dig = SampleBamDigest(
        sample_id="SR1",
        strandedness="reverse",
        is_paired=True,
        mean_read_length=100.0,
        n_primary_reads=500,
        rle_by_cs={("chr1", "+"): (sr_rs, sr_re, sr_rv, sr_rc)},
        sj_table={
            ("chr1", 1301, 2000, "+"): (85.0, 0.0),
            ("chr1", 2241, 3000, "+"): (88.0, 0.0),
            ("chr1", 1301, 2700, "+"): (1.0, 0.0),  # Below min_unique_sj_reads=2 -> pruned in Stage 1a!
        },
        end5_by_cs={},
        end3_by_cs={},
    )

    # Long-read digest (mean_read_length = 1200 bp >> 100 bp exon bins!):
    # 2 FLNC reads spanning ENST_LR_ONLY: [1000,1300), [2400,2550), [3000,3500)
    lr_rs = np.array([1000, 2400, 3000], dtype=np.int32)
    lr_re = np.array([1300, 2550, 3500], dtype=np.int32)
    lr_rv = np.array([2.0, 2.0, 2.0], dtype=np.float32)
    lr_rc = np.concatenate(([0.0], np.cumsum((lr_re - lr_rs).astype(np.float64) * lr_rv)))
    lr_dig = SampleBamDigest(
        sample_id="LR1",
        strandedness="forward",
        is_paired=False,
        mean_read_length=1200.0,
        n_primary_reads=2,
        rle_by_cs={("chr1", "+"): (lr_rs, lr_re, lr_rv, lr_rc)},
        sj_table={
            ("chr1", 1301, 2400, "+"): (2.0, 0.0),
            ("chr1", 2551, 3000, "+"): (2.0, 0.0),
        },
        end5_by_cs={},
        end3_by_cs={},
    )

    active_gids: set[str] = set()
    pruned_1a, _, _ = prune_transcriptome_against_evidence(
        gtf=load_gtf(stage0_p),
        digests=[sr_dig],
        sample_conditions={"SR1": "WT", "LR1": "WT"},
        unexpressed_genes="keep_canonical",
        long_digests=[lr_dig],
        out_active_gene_ids=active_gids,
    )

    exp_1a_tids = {t.transcript_id for t in pruned_1a.genes["G_EXP"].transcripts}
    assert exp_1a_tids == {"ENST_SR_MAIN", "ENST_LR_ONLY"}
    assert [t.transcript_id for t in pruned_1a.genes["G_SILENT"].transcripts] == ["ENST_SIL_MANE"]
    assert active_gids == {"G_EXP"}  # G_SILENT excluded from StringTie -G active guide!

    # Now simulate Stage 1b StringTie unit assembly that re-assembled ENST_REASSEMBLED + a novel exon-skipping chain
    st_unit_p = tmp_path / "unit1.gtf"
    st_unit_p.write_text(
        'chr1\tStringTie\ttranscript\t1001\t3500\t1000\t+\t.\tgene_id "MSTRG.1"; transcript_id "MSTRG.1.1";\n'
        'chr1\tStringTie\texon\t1001\t1300\t1000\t+\t.\tgene_id "MSTRG.1"; transcript_id "MSTRG.1.1";\n'
        'chr1\tStringTie\texon\t2701\t2850\t1000\t+\t.\tgene_id "MSTRG.1"; transcript_id "MSTRG.1.1";\n'
        'chr1\tStringTie\texon\t3001\t3500\t1000\t+\t.\tgene_id "MSTRG.1"; transcript_id "MSTRG.1.1";\n'
        'chr1\tStringTie\ttranscript\t1001\t3500\t1000\t+\t.\tgene_id "MSTRG.1"; transcript_id "MSTRG.1.2";\n'
        'chr1\tStringTie\texon\t1001\t1300\t1000\t+\t.\tgene_id "MSTRG.1"; transcript_id "MSTRG.1.2";\n'
        'chr1\tStringTie\texon\t3001\t3500\t1000\t+\t.\tgene_id "MSTRG.1"; transcript_id "MSTRG.1.2";\n',
        encoding="utf-8",
    )

    merged_1b, _ = merge_sample_assemblies(
        sample_gtfs=[("unit1", st_unit_p)],
        guide_gtf=pruned_1a,
        catalog_gtf=stage0_gtf,
        fasta_path=fa_p,
        short_digests=[sr_dig],
        all_digests=[sr_dig, lr_dig],
        promote_from_catalog=True,
        rescue_catalog_loci=False,
    )

    final_exp_tids = {t.transcript_id for t in merged_1b.genes["G_EXP"].transcripts}
    assert "ENST_SR_MAIN" in final_exp_tids
    assert "ENST_LR_ONLY" in final_exp_tids
    assert "ENST_REASSEMBLED" in final_exp_tids  # Promoted back from full Stage-0 catalog with CDS!
    assert "G_EXP.novel1" in final_exp_tids      # Truly novel exon-skipping isoform added!
    assert "ENST_DEAD_SJ" not in final_exp_tids  # Pruned isoform stays pruned!
    assert "ENST_RI_BOGUS" not in final_exp_tids
    assert [t.transcript_id for t in merged_1b.genes["G_SILENT"].transcripts] == ["ENST_SIL_MANE"]

    re_tx = next(
        t for t in merged_1b.genes["G_EXP"].transcripts if t.transcript_id == "ENST_REASSEMBLED"
    )
    assert len(re_tx.cds_blocks) == 3


def test_snakemake_dryrun_prune_then_augment_3stage_and_4stage(tmp_path: Path):
    env, bins = _build_tool_env()
    if not bins["snakemake"]:
        pytest.skip("snakemake binary not available in test environment")

    proj = _stage_temp_project(tmp_path)
    dummy_fa = proj / "dummy.fa"
    dummy_gtf = proj / "dummy.gtf"
    dummy_bam = proj / "dummy.bam"
    for p in (dummy_fa, dummy_gtf, dummy_bam):
        p.write_text("placeholder\n", encoding="utf-8")

    for rec in ("prune_augment_sr", "prune_augment_lr_or_mix", "prune_augment_multimodal"):
        rname = f"dry_{rec}"
        subprocess.run(
            [
                sys.executable,
                str(proj / "config/bin/cleanflow.py"),
                "init-run",
                "--route",
                "prune_then_augment",
                "--recipe",
                rec,
                "--genome",
                "hg38",
                "--run-name",
                rname,
                "--overwrite",
            ],
            cwd=str(proj),
            env=env,
            check=True,
        )
        ref_p = proj / "config/references/hg38.yaml"
        ref_p.write_text(
            yaml.safe_dump(
                {
                    "reference": {
                        "name": "hg38",
                        "fasta": str(dummy_fa),
                        "gtf": str(dummy_gtf),
                        "catalog_gtf": "",
                    }
                },
                sort_keys=False,
            ),
            encoding="utf-8",
        )
        rows = [
            "sample_id\tcondition\tassay_role\tbam\tstrandedness\tpair_group",
            f"sr1\tWT\tshort_rna\t{dummy_bam}\treverse\tg1",
            f"sr2\tKO\tshort_rna\t{dummy_bam}\treverse\tg2",
        ]
        if rec != "prune_augment_sr":
            rows.append(f"lr1\tWT\tlong_rna\t{dummy_bam}\tforward\tg1")
            rows.append(f"e3\tWT\tend_3p\t{dummy_bam}\tforward\t")
        (proj / f"config/samples/{rname}.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")

        res_3 = subprocess.run(
            [bins["snakemake"], "--dry-run", "--cores", "2"],
            cwd=str(proj),
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        assert "route_c_prune_reference_stage1a" in res_3.stdout
        assert "stringtie_assemble_unit" in res_3.stdout
        assert "jcc/stage1a/cohort.gene_jcc.tsv" not in res_3.stdout

    # Flip score_pruned_stage: true on the last run -> verify 4-stage JCC DAG activates!
    run_cfg_p = proj / "config/runs/dry_prune_augment_multimodal.yaml"
    rc = yaml.safe_load(run_cfg_p.read_text(encoding="utf-8"))
    rc["modules"]["jcc_evaluation"]["score_pruned_stage"] = True
    run_cfg_p.write_text(yaml.safe_dump(rc, sort_keys=False), encoding="utf-8")

    res_4 = subprocess.run(
        [bins["snakemake"], "--dry-run", "-p", "--cores", "2"],
        cwd=str(proj),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "jcc/stage1a/cohort.gene_jcc.tsv" in res_4.stdout


def test_live_snakemake_route_c_prune_then_augment_4stage_end_to_end(tmp_path: Path):
    """End-to-end live Snakemake execution of Route C (`prune_then_augment`) with `score_pruned_stage: true`:
    - Starts from a bloated YET incomplete comprehensive GTF:
      * `G_TARGET` has expressed `TX_SKIP`, bogus unexpressed `TX_DEAD_SJ`, and is MISSING the dominant
        expressed 3-exon cassette isoform `[(1001,1300), (2001,2240), (3001,3600)]`!
      * `G_SILENT` has 2 unexpressed isoforms (`TX_SIL_MANE` + `TX_SIL_ALT`).
    - Verifies Stage 1a prunes `TX_DEAD_SJ` and `TX_SIL_ALT` and excludes `G_SILENT` from `stage1a_active_guide.gtf`,
      Stage 1b StringTie3 discovers the novel 3-exon isoform without resurrecting `TX_DEAD_SJ`,
      Stage 2 assigns its 3-exon CDS and drives JCC novel splice leakage from >50% -> 0.0 (`PASS`),
      and the 4-stage trajectory summary (`stage0`, `stage1a`, `stage1`, `stage2`) & PNG are written cleanly.
    """
    env, bins = _build_tool_env()
    missing = [k for k in ("snakemake", "salmon", "stringtie", "samtools") if not bins[k]]
    if missing:
        pytest.skip(f"Missing live bioinformatics tools for Route C E2E execution: {missing}")

    data_dir = tmp_path / "rc_synth"
    data_dir.mkdir(parents=True, exist_ok=True)
    chrom = "chrTest"
    chrom_len = 48000

    rng = np.random.default_rng(2027)
    bases = np.array(list("ACGT"))
    seq_arr = bases[rng.integers(0, 4, size=chrom_len)]

    def stamp(pos_1b: int, motif: str) -> None:
        seq_arr[pos_1b - 1 : pos_1b - 1 + len(motif)] = list(motif)

    def make_canonical_intron(is1: int, ie1: int) -> None:
        stamp(is1, "GT")
        stamp(ie1 - 1, "AG")

    for is1, ie1 in ((1301, 2000), (2241, 3000), (1301, 3000), (1301, 2550), (2701, 3000), (6301, 6800), (6201, 6800)):
        make_canonical_intron(is1, ie1)
    stamp(3576, "AATAAA")
    stamp(3601, "CGTACGTACGTACGTACGTA")

    sense_codons = ["GCT", "GCC", "GCA", "CGT", "CGC", "AAC", "GAC", "TGC", "CAG", "GAA", "GGT", "CAT", "ATC", "CTG", "AAG", "TTC"]
    orf_full = "ATG" + "".join(sense_codons[i % len(sense_codons)] for i in range(211)) + "TAA"
    stamp(1101, orf_full[:200])
    stamp(2001, orf_full[200:440])
    stamp(3001, orf_full[440:639])

    bg_genes = []
    for idx in range(4):
        base = 10000 + idx * 7500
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
        extra_attrs: str = "",
    ) -> str:
        attrs = f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}"; {extra_attrs}'.strip()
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

    bloated_incomplete_gtf = data_dir / "bloated_incomplete.gtf"
    bloated_incomplete_gtf.write_text(
        fmt_tx_gtf(
            "G_TARGET",
            "TX_SKIP",
            [(1001, 1300), (3001, 3600)],
            cds_segs=[(1101, 1300), (3001, 3196)],
            extra_attrs='tag "MANE_Select"; gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + fmt_tx_gtf(
            "G_TARGET",
            "TX_DEAD_SJ",
            [(1001, 1300), (2551, 2700), (3001, 3600)],
            extra_attrs='gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + fmt_tx_gtf(
            "G_SILENT",
            "TX_SIL_MANE",
            [(6001, 6300), (6801, 7200)],
            extra_attrs='tag "MANE_Select"; gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + fmt_tx_gtf(
            "G_SILENT",
            "TX_SIL_ALT",
            [(6001, 6200), (6801, 7200)],
            extra_attrs='gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + "".join(
            fmt_tx_gtf(gid, tid, exs, extra_attrs='gene_type "protein_coding"; transcript_type "protein_coding";')
            for gid, tid, exs in bg_genes
        ),
        encoding="utf-8",
    )

    true_inc_exons = [(1001, 1300), (2001, 2240), (3001, 3600)]
    true_skip_exons = [(1001, 1300), (3001, 3600)]
    bams: Dict[str, Path] = {}
    for sid, _, n_inc, n_skip, rseed in [
        ("condA_1", "condA", 260, 110, 201),
        ("condA_2", "condA", 250, 115, 202),
        ("condB_1", "condB", 185, 180, 203),
        ("condB_2", "condB", 190, 175, 204),
    ]:
        bp = data_dir / f"{sid}.bam"
        specs = [
            (true_inc_exons, "+", n_inc),
            (true_skip_exons, "+", n_skip),
            *[(exs, "+", 220) for _, _, exs in bg_genes],
        ]
        _write_coordinate_sorted_pe_bam(bp, chrom, chrom_len, genome_seq, specs, seed=rseed)
        bams[sid] = bp

    proj = _stage_temp_project(tmp_path)
    subprocess.run(
        [
            sys.executable,
            str(proj / "config/bin/cleanflow.py"),
            "init-run",
            "--route",
            "prune_then_augment",
            "--recipe",
            "prune_augment_sr",
            "--genome",
            "hg38",
            "--run-name",
            "live_route_c",
            "--overwrite",
        ],
        cwd=str(proj),
        env=env,
        check=True,
    )
    (proj / "config/references/hg38.yaml").write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(fasta_p),
                    "gtf": str(bloated_incomplete_gtf),
                    "catalog_gtf": "",  # Blank -> automatic fallback to starting GTF!
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    (proj / "config/samples/live_route_c.tsv").write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tbam\tstrandedness",
                f"condA_1\tcondA\tshort_rna\t{bams['condA_1']}\treverse",
                f"condA_2\tcondA\tshort_rna\t{bams['condA_2']}\treverse",
                f"condB_1\tcondB\tshort_rna\t{bams['condB_1']}\treverse",
                f"condB_2\tcondB\tshort_rna\t{bams['condB_2']}\treverse",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    rc_cfg_p = proj / "config/runs/live_route_c.yaml"
    rc_cfg = yaml.safe_load(rc_cfg_p.read_text(encoding="utf-8"))
    rc_cfg["modules"]["jcc_evaluation"]["score_pruned_stage"] = True
    rc_cfg_p.write_text(yaml.safe_dump(rc_cfg, sort_keys=False), encoding="utf-8")

    subprocess.run(
        [bins["snakemake"], "--cores", "2", "--show-failed-logs"],
        cwd=str(proj),
        env=env,
        check=True,
    )

    rc_res = proj / "results/live_route_c"
    g_1a_pruned = load_gtf(rc_res / "annotations/stage1a_pruned.gtf")
    g_1a_active = load_gtf(rc_res / "annotations/stage1a_active_guide.gtf")
    g_final = load_gtf(rc_res / "annotations/final_cleaned.gtf")

    # 1. Stage 1a pruned TX_DEAD_SJ and TX_SIL_ALT, and omitted G_SILENT from active StringTie guide
    assert [t.transcript_id for t in g_1a_pruned.genes["G_TARGET"].transcripts] == ["TX_SKIP"]
    assert [t.transcript_id for t in g_1a_pruned.genes["G_SILENT"].transcripts] == ["TX_SIL_MANE"]
    assert "G_SILENT" not in g_1a_active.genes
    assert "G_TARGET" in g_1a_active.genes

    # 2. Final GTF contains TX_SKIP + newly assembled 3-exon cassette isoform (with 3-block CDS!),
    #    does NOT resurrect TX_DEAD_SJ, and preserves 1 canonical placeholder on G_SILENT
    final_target_txs = g_final.genes["G_TARGET"].transcripts
    final_tids = {t.transcript_id for t in final_target_txs}
    assert "TX_DEAD_SJ" not in final_tids
    assert "TX_SKIP" in final_tids
    novel_inc = [t for t in final_target_txs if len(t.exons) == 3]
    assert len(novel_inc) == 1
    assert novel_inc[0].introns == ((1301, 2000), (2241, 3000))
    assert len(novel_inc[0].cds_blocks) == 3
    assert [t.transcript_id for t in g_final.genes["G_SILENT"].transcripts] == ["TX_SIL_MANE"]

    # 3. Verify 4-stage JCC summary & trajectory metrics
    sum_df = pd.read_csv(rc_res / "jcc/jcc_trajectory_summary.tsv", sep="\t")
    assert list(sum_df["stage"]) == ["stage0", "stage1a", "stage1", "stage2"]

    traj_df = pd.read_csv(rc_res / "jcc/jcc_gene_trajectories.tsv", sep="\t")
    assert "delta_jcc_stage1a_minus_stage0" in traj_df.columns
    assert "delta_jcc_stage1_minus_stage1a" in traj_df.columns
    g_row = traj_df[traj_df["gene_id"] == "G_TARGET"].iloc[0]
    assert float(g_row["weighted_novel_sj_frac_stage0"]) > 0.50
    assert float(g_row["weighted_novel_sj_frac_stage1a"]) > 0.50
    assert float(g_row["weighted_novel_sj_frac_stage1"]) == pytest.approx(0.0, abs=1e-4)
    assert float(g_row["weighted_novel_sj_frac_stage2"]) == pytest.approx(0.0, abs=1e-4)
    assert float(g_row["systematic_jcc_stage2"]) < 0.20
    assert str(g_row["cohort_status_stage2"]) == "PASS"
    assert (rc_res / "jcc/jcc_trajectory_overview.png").stat().st_size > 5000
