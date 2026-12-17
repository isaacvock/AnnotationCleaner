from __future__ import annotations

import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Dict, Optional, Tuple

import pandas as pd
import pytest

from annotcleaner.gtf_graph import load_gtf

REPO_ROOT = Path(__file__).resolve().parents[1]


def _build_tool_env() -> Tuple[Dict[str, str], Dict[str, Optional[str]]]:
    env = os.environ.copy()
    extra_bins = [
        str(Path(sys.executable).resolve().parent),
        "/home/isaac/.cache/annotcleaner_test_envs/stringtie/bin",
        "/home/isaac/miniforge3/envs/snakeverse-dev/bin",
    ]
    existing = [p for p in extra_bins if Path(p).is_dir()]
    env["PATH"] = ":".join(existing + [env.get("PATH", "")])
    env["FASTJCC_ROOT"] = str((REPO_ROOT.parent / "fastJCC").resolve())

    bins = {
        name: shutil.which(name, path=env["PATH"])
        for name in ("snakemake", "salmon", "stringtie", "samtools")
    }
    return env, bins


def _stage_chr21_workspace(tmp_path: Path) -> Path:
    """Create an isolated workspace with symlinks to `.test/data` so Snakemake lockfiles stay in tmp_path."""
    ws = tmp_path / "chr21_ws"
    ws.mkdir(parents=True, exist_ok=True)
    shutil.copytree(REPO_ROOT / "config", ws / "config")
    shutil.copytree(REPO_ROOT / "workflow", ws / "workflow")
    shutil.copytree(REPO_ROOT / ".test" / "configs", ws / ".test" / "configs")
    os.symlink(REPO_ROOT / ".test" / "data", ws / ".test" / "data")
    return ws


def test_chr21_prune_reference_workflow(tmp_path: Path):
    """End-to-end chr21 K562 Route A (`prune_reference`) test on real STAR BAMs and 287-isoform GTF."""
    env, bins = _build_tool_env()
    missing = [k for k in ("snakemake", "salmon", "samtools") if not bins[k]]
    if missing:
        pytest.skip(f"Missing bioinformatics tools for chr21 Route A test: {missing}")

    ws = _stage_chr21_workspace(tmp_path)
    cfg_rel = ".test/configs/chr21_prune.yaml"

    subprocess.run(
        [sys.executable, "config/bin/cleanflow.py", "validate", "--configfile", cfg_rel],
        cwd=str(ws),
        env=env,
        check=True,
    )

    subprocess.run(
        [
            bins["snakemake"],
            "--snakefile",
            "workflow/Snakefile",
            "--configfile",
            cfg_rel,
            "--cores",
            "2",
            "--show-failed-logs",
        ],
        cwd=str(ws),
        env=env,
        check=True,
    )

    res_dir = ws / ".test/results/chr21_prune"
    stage0_gtf = load_gtf(res_dir / "annotations/stage0_reference.gtf")
    final_gtf = load_gtf(res_dir / "annotations/final_cleaned.gtf")

    # Route A keep_canonical preserves all 173 chr21 genes while pruning unsupported secondary isoforms
    assert stage0_gtf.n_genes == 173
    assert stage0_gtf.n_transcripts == 287
    assert final_gtf.n_genes == 173
    assert 173 <= final_gtf.n_transcripts < stage0_gtf.n_transcripts

    summary_df = pd.read_csv(res_dir / "jcc/jcc_trajectory_summary.tsv", sep="\t")
    assert list(summary_df["stage"]) == ["stage0", "stage1", "stage2"]
    # Pruning + Stage-2 JCC surgery should maintain or improve cohort median systematic JCC on real chr21 data
    assert float(summary_df.loc[2, "median_systematic_jcc"]) <= float(summary_df.loc[0, "median_systematic_jcc"]) + 0.02
    assert (res_dir / "jcc/jcc_trajectory_overview.png").stat().st_size > 5000
    assert (res_dir / "audit/stage1_pruning_audit.tsv").stat().st_size > 100


def test_chr21_augment_reference_with_3pseq_and_catalog_workflow(tmp_path: Path):
    """End-to-end chr21 K562 Route B (`augment_reference`) test with StringTie3, catalog_gtf, and Muhar 3'-seq BAMs."""
    env, bins = _build_tool_env()
    missing = [k for k in ("snakemake", "salmon", "stringtie", "samtools") if not bins[k]]
    if missing:
        pytest.skip(f"Missing bioinformatics tools for chr21 Route B test: {missing}")

    ws = _stage_chr21_workspace(tmp_path)
    cfg_rel = ".test/configs/chr21_augment_3p.yaml"

    subprocess.run(
        [sys.executable, "config/bin/cleanflow.py", "validate", "--configfile", cfg_rel],
        cwd=str(ws),
        env=env,
        check=True,
    )

    subprocess.run(
        [
            bins["snakemake"],
            "--snakefile",
            "workflow/Snakefile",
            "--configfile",
            cfg_rel,
            "--cores",
            "2",
            "--show-failed-logs",
        ],
        cwd=str(ws),
        env=env,
        check=True,
    )

    res_dir = ws / ".test/results/chr21_augment_3p"
    stage0_gtf = load_gtf(res_dir / "annotations/stage0_reference.gtf")
    final_gtf = load_gtf(res_dir / "annotations/final_cleaned.gtf")

    # Starting minimal guide has 173 single-isoform genes; StringTie3 + barrier merge augments expressed chr21 loci
    assert stage0_gtf.n_genes == 173
    assert stage0_gtf.n_transcripts == 173
    assert final_gtf.n_transcripts > stage0_gtf.n_transcripts

    # Real Muhar K562 QuantSeq 3'-seq BAMs must yield called CPAS peaks and 3UTR end features on chr21
    peaks_df = pd.read_csv(res_dir / "audit/end_peaks_called.tsv", sep="\t")
    assert len(peaks_df) > 0
    assert (peaks_df["kind"] == "CPAS").any()
    assert (res_dir / "annotations/end_features.gtf").stat().st_size > 100

    summary_df = pd.read_csv(res_dir / "jcc/jcc_trajectory_summary.tsv", sep="\t")
    assert list(summary_df["stage"]) == ["stage0", "stage1", "stage2"]
    assert (res_dir / "jcc/jcc_trajectory_overview.png").stat().st_size > 5000
    assert (res_dir / "audit/stage1_merge_report.tsv").stat().st_size > 50
