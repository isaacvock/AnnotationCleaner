"""Three-stage fastJCC trajectory summary tables and publication-ready multi-panel comparison figures."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


STAGE_COLORS = {
    "stage0": "#64748B",   # Slate baseline
    "stage1a": "#2563EB",  # Royal blue intermediate pruned guide (Route C 4-stage)
    "stage1": "#D97706",   # Amber intermediate (pruned or StringTie augmented)
    "stage2": "#059669",   # Emerald final JCC-refined
}


def summarize_jcc_trajectory(
    stage_cohort_tsvs: Sequence[Tuple[str, str, str | Path]],
    stage_gtf_counts: Dict[str, Tuple[int, int]],
    output_summary_tsv: str | Path,
    output_gene_trajectory_tsv: str | Path,
    output_plot_png: str | Path | None = None,
) -> pd.DataFrame:
    """Compile cross-stage cohort JCC summary metrics, per-gene trajectories, and a 4-panel overview PNG.

    `stage_cohort_tsvs`: sequence of `(stage_key, stage_label, path_to_cohort.gene_jcc.tsv)`.
    `stage_gtf_counts`: `stage_key -> (n_genes_in_gtf, n_transcripts_in_gtf)`.
    """
    summary_rows: List[Dict[str, object]] = []
    dfs_by_stage: Dict[str, pd.DataFrame] = {}
    labels_by_stage: Dict[str, str] = {}

    for skey, slabel, tsv_p in stage_cohort_tsvs:
        df = pd.read_csv(tsv_p, sep="\t")
        dfs_by_stage[skey] = df
        labels_by_stage[skey] = slabel

        valid = df.dropna(subset=["systematic_jcc"])
        nov_col = (
            "weighted_novel_sj_frac"
            if "weighted_novel_sj_frac" in df.columns
            else ("median_novel_sj_frac" if "median_novel_sj_frac" in df.columns else None)
        )
        opt_col = (
            "weighted_jcc_opt"
            if "weighted_jcc_opt" in df.columns
            else ("median_jcc_opt" if "median_jcc_opt" in df.columns else None)
        )
        nov = df[nov_col].dropna() if nov_col else pd.Series(dtype=float)
        statuses = df["cohort_status"].value_counts().to_dict() if "cohort_status" in df.columns else {}
        n_g, n_tx = stage_gtf_counts.get(skey, (len(df), 0))

        summary_rows.append(
            {
                "stage": skey,
                "label": slabel,
                "gtf_genes": n_g,
                "gtf_transcripts": n_tx,
                "evaluated_multi_exon_genes": len(valid),
                "median_systematic_jcc": float(valid["systematic_jcc"].median()) if len(valid) else np.nan,
                "mean_systematic_jcc": float(valid["systematic_jcc"].mean()) if len(valid) else np.nan,
                "q90_systematic_jcc": float(valid["systematic_jcc"].quantile(0.90)) if len(valid) else np.nan,
                "median_jcc_opt": float(valid[opt_col].dropna().median()) if (opt_col and len(valid[opt_col].dropna())) else np.nan,
                "mean_novel_sj_frac": float(nov.mean()) if len(nov) else np.nan,
                "genes_novel_sj_ge_0.15": int((nov >= 0.15).sum()) if len(nov) else 0,
                "n_PASS": int(statuses.get("PASS", 0)),
                "n_CONSTITUTIVE_WARN": int(statuses.get("CONSTITUTIVE_WARN", 0)),
                "n_CONSTITUTIVE_FAIL": int(statuses.get("CONSTITUTIVE_FAIL", 0)),
                "n_CONDITION_SPECIFIC_FLAG": int(statuses.get("CONDITION_SPECIFIC_FLAG", 0)),
            }
        )

    sum_df = pd.DataFrame(summary_rows)
    Path(output_summary_tsv).parent.mkdir(parents=True, exist_ok=True)
    sum_df.to_csv(output_summary_tsv, sep="\t", index=False, float_format="%.5g")

    # Build wide per-gene trajectory table across stages
    merged_gene_df: pd.DataFrame | None = None
    for skey, _, _ in stage_cohort_tsvs:
        df = dfs_by_stage[skey]
        keep_cols = [
            c
            for c in (
                "gene_id",
                "gene_name",
                "systematic_jcc",
                "weighted_jcc_locus",
                "weighted_jcc_opt",
                "median_jcc_opt",
                "weighted_novel_sj_frac",
                "median_novel_sj_frac",
                "cohort_status",
            )
            if c in df.columns
        ]
        sub = df[keep_cols].copy()
        rename_map = {
            c: f"{c}_{skey}" for c in keep_cols if c not in ("gene_id", "gene_name")
        }
        sub = sub.rename(columns=rename_map)
        if merged_gene_df is None:
            merged_gene_df = sub
        else:
            drop_gname = [c for c in ("gene_name",) if c in sub.columns and c in merged_gene_df.columns]
            merged_gene_df = pd.merge(
                merged_gene_df, sub.drop(columns=drop_gname), on="gene_id", how="outer"
            )

    if merged_gene_df is not None:
        if "systematic_jcc_stage0" in merged_gene_df.columns and "systematic_jcc_stage2" in merged_gene_df.columns:
            merged_gene_df["delta_jcc_stage2_minus_stage0"] = (
                merged_gene_df["systematic_jcc_stage2"] - merged_gene_df["systematic_jcc_stage0"]
            )
        if "systematic_jcc_stage0" in merged_gene_df.columns and "systematic_jcc_stage1a" in merged_gene_df.columns:
            merged_gene_df["delta_jcc_stage1a_minus_stage0"] = (
                merged_gene_df["systematic_jcc_stage1a"] - merged_gene_df["systematic_jcc_stage0"]
            )
        if "systematic_jcc_stage1a" in merged_gene_df.columns and "systematic_jcc_stage1" in merged_gene_df.columns:
            merged_gene_df["delta_jcc_stage1_minus_stage1a"] = (
                merged_gene_df["systematic_jcc_stage1"] - merged_gene_df["systematic_jcc_stage1a"]
            )
        if "systematic_jcc_stage1" in merged_gene_df.columns and "systematic_jcc_stage2" in merged_gene_df.columns:
            merged_gene_df["delta_jcc_stage2_minus_stage1"] = (
                merged_gene_df["systematic_jcc_stage2"] - merged_gene_df["systematic_jcc_stage1"]
            )
        merged_gene_df.to_csv(
            output_gene_trajectory_tsv, sep="\t", index=False, float_format="%.5g"
        )

    if output_plot_png is not None and len(stage_cohort_tsvs) >= 2:
        _plot_trajectory_figure(
            stage_cohort_tsvs, dfs_by_stage, labels_by_stage, sum_df, merged_gene_df, Path(output_plot_png)
        )

    return sum_df


def _plot_trajectory_figure(
    stage_cohort_tsvs: Sequence[Tuple[str, str, str | Path]],
    dfs_by_stage: Dict[str, pd.DataFrame],
    labels_by_stage: Dict[str, str],
    sum_df: pd.DataFrame,
    merged_gene_df: pd.DataFrame | None,
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5), dpi=160)
    ax_ecdf, ax_bars, ax_nov, ax_sc = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # Panel A: Empirical CDF of systematic_jcc across stages
    for skey, slabel, _ in stage_cohort_tsvs:
        vals = np.sort(dfs_by_stage[skey]["systematic_jcc"].dropna().to_numpy())
        if len(vals) == 0:
            continue
        y = np.arange(1, len(vals) + 1, dtype=np.float64) / float(len(vals))
        med = float(np.median(vals))
        ax_ecdf.plot(
            vals,
            y,
            lw=2.2,
            color=STAGE_COLORS.get(skey, "#2563EB"),
            label=f"{slabel} (median={med:.3f})",
        )
    ax_ecdf.axvline(0.20, color="#94A3B8", ls="--", lw=1.0)
    ax_ecdf.axvline(0.40, color="#EF4444", ls=":", lw=1.0)
    ax_ecdf.set_xlim(0.0, 1.05)
    ax_ecdf.set_ylim(0.0, 1.02)
    ax_ecdf.set_xlabel("Cohort Systematic JCC (lower = better compatibility)")
    ax_ecdf.set_ylabel("Cumulative Fraction of Expressed Spliced Genes")
    ax_ecdf.set_title("A. Multi-Stage Cohort JCC Distribution")
    ax_ecdf.legend(frameon=True, fontsize=8.5, loc="lower right")
    ax_ecdf.grid(alpha=0.2)

    # Panel B: Cohort Status Counts (WARN + FAIL reduction)
    x_pos = np.arange(len(sum_df))
    w = 0.25
    ax_bars.bar(
        x_pos - w,
        sum_df["n_CONSTITUTIVE_WARN"],
        width=w,
        color="#F59E0B",
        label="Constitutive WARN",
    )
    ax_bars.bar(
        x_pos,
        sum_df["n_CONSTITUTIVE_FAIL"],
        width=w,
        color="#DC2626",
        label="Constitutive FAIL",
    )
    ax_bars.bar(
        x_pos + w,
        sum_df["genes_novel_sj_ge_0.15"],
        width=w,
        color="#7C3AED",
        label="Unannotated SJ >= 15%",
    )
    ax_bars.set_xticks(x_pos)
    ax_bars.set_xticklabels(sum_df["label"], rotation=12, ha="right", fontsize=8.5)
    ax_bars.set_ylabel("Number of Flagged Gene Loci")
    ax_bars.set_title("B. Problematic Loci & Novel Splice Leakage by Stage")
    ax_bars.legend(frameon=True, fontsize=8.5)
    ax_bars.grid(axis="y", alpha=0.2)

    # Panel C: Novel Splice-Site Leakage Tail (1 - ECDF of novel_sj_frac > 0)
    for skey, slabel, _ in stage_cohort_tsvs:
        df = dfs_by_stage[skey]
        ncol = (
            "weighted_novel_sj_frac"
            if "weighted_novel_sj_frac" in df.columns
            else ("median_novel_sj_frac" if "median_novel_sj_frac" in df.columns else None)
        )
        if not ncol:
            continue
        vals = np.sort(df[ncol].dropna().to_numpy())
        if len(vals) == 0:
            continue
        ccdf = 1.0 - (np.arange(len(vals), dtype=np.float64) / float(len(vals)))
        ax_nov.plot(
            vals,
            ccdf,
            lw=2.2,
            color=STAGE_COLORS.get(skey, "#2563EB"),
            label=f"{slabel} (mean={float(np.mean(vals)):.3f})",
        )
    ax_nov.set_xlim(0.0, 1.0)
    ax_nov.set_yscale("log")
    ax_nov.set_xlabel("Median Unannotated Splice-Junction Fraction")
    ax_nov.set_ylabel("Fraction of Genes Exceeding X (log scale)")
    ax_nov.set_title("C. Unannotated Splice-Junction Leakage Tail")
    ax_nov.legend(frameon=True, fontsize=8.5)
    ax_nov.grid(alpha=0.2)

    # Panel D: Per-Gene Stage 1 -> Stage 2 JCC Surgery Scatter
    s_prev = "stage1" if "stage1" in dfs_by_stage else stage_cohort_tsvs[0][0]
    s_last = stage_cohort_tsvs[-1][0]
    c_prev = f"systematic_jcc_{s_prev}"
    c_last = f"systematic_jcc_{s_last}"
    if merged_gene_df is not None and c_prev in merged_gene_df.columns and c_last in merged_gene_df.columns:
        paired = merged_gene_df.dropna(subset=[c_prev, c_last])
        x_v = paired[c_prev].to_numpy()
        y_v = paired[c_last].to_numpy()
        improved = y_v < (x_v - 0.02)
        ax_sc.scatter(
            x_v[~improved],
            y_v[~improved],
            s=10,
            alpha=0.25,
            color="#94A3B8",
            label=f"Unchanged / stable ({int(np.sum(~improved))})",
        )
        ax_sc.scatter(
            x_v[improved],
            y_v[improved],
            s=14,
            alpha=0.65,
            color="#059669",
            label=f"Improved Delta JCC < -0.02 ({int(np.sum(improved))})",
        )
        ax_sc.plot([0, 1.05], [0, 1.05], color="#0F172A", ls="--", lw=1.0)
        ax_sc.set_xlim(0.0, 1.05)
        ax_sc.set_ylim(0.0, 1.05)
        ax_sc.set_xlabel(f"Systematic JCC ({labels_by_stage[s_prev]})")
        ax_sc.set_ylabel(f"Systematic JCC ({labels_by_stage[s_last]})")
        ax_sc.set_title("D. Closed-Loop Post-Hoc Surgery Locus Improvements")
        ax_sc.legend(frameon=True, fontsize=8.5, loc="upper left")
        ax_sc.grid(alpha=0.2)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=160)
    plt.close(fig)
