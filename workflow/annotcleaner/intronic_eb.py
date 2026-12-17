"""Vectorized cohort Empirical Bayes intronic RPK background model and condition-concordant exonic bin testing."""

from __future__ import annotations

import collections
from dataclasses import dataclass
import math
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy.stats import chi2, nbinom

from .bam_digest import SampleBamDigest
from .gtf_graph import GeneLocus, TranscriptomeGTF, merge_closed_intervals


def _benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    if n == 0:
        return np.empty(0, dtype=np.float64)
    p = np.clip(np.nan_to_num(pvals, nan=1.0), 0.0, 1.0)
    order = np.argsort(p)
    ranked = p[order]
    ranks = np.arange(1, n + 1, dtype=np.float64)
    q_ord = np.minimum.accumulate((ranked * n / ranks)[::-1])[::-1]
    q_ord = np.clip(q_ord, 0.0, 1.0)
    out = np.empty(n, dtype=np.float64)
    out[order] = q_ord
    return out


def _subdivide_interval(start_1b: int, end_1b: int, max_size: int) -> List[Tuple[int, int]]:
    width = end_1b - start_1b + 1
    if width <= max_size or max_size <= 0:
        return [(start_1b, end_1b)]
    n_bins = int(math.ceil(width / float(max_size)))
    edges = np.linspace(start_1b, end_1b + 1, n_bins + 1)
    bins: List[Tuple[int, int]] = []
    for i in range(n_bins):
        bs = int(round(edges[i]))
        be = int(round(edges[i + 1])) - 1
        if i > 0:
            bs = bins[-1][1] + 1
        if i == n_bins - 1:
            be = end_1b
        if be >= bs:
            bins.append((bs, be))
    return bins


def _subtract_intervals(
    span_start: int, span_end: int, masks: Sequence[Tuple[int, int]]
) -> List[Tuple[int, int]]:
    if span_end < span_start:
        return []
    merged_m = merge_closed_intervals(masks, merge_abutting=True)
    cur = span_start
    out: List[Tuple[int, int]] = []
    for ms, me in merged_m:
        if me < cur:
            continue
        if ms > span_end:
            break
        if ms > cur:
            out.append((cur, min(span_end, ms - 1)))
        cur = max(cur, me + 1)
        if cur > span_end:
            break
    if cur <= span_end:
        out.append((cur, span_end))
    return out


def _disjoin_gene_exons(
    gene: GeneLocus, max_bin_size: int
) -> List[Tuple[int, int, Tuple[str, ...]]]:
    """Disjoin all transcripts of `gene` into non-overlapping exonic sub-bins `(start_1b, end_1b, tx_ids_tuple)`."""
    # Convert 1-based closed `[s, e]` into 0-based half-open `[s-1, e)`
    starts_at: Dict[int, List[str]] = collections.defaultdict(list)
    ends_at: Dict[int, List[str]] = collections.defaultdict(list)
    coords_set: Set[int] = set()

    for tx in gene.transcripts:
        for s1, e1 in tx.exons:
            s0 = s1 - 1
            e0 = e1
            starts_at[s0].append(tx.transcript_id)
            ends_at[e0].append(tx.transcript_id)
            coords_set.add(s0)
            coords_set.add(e0)

    coords = sorted(coords_set)
    active: collections.Counter[str] = collections.Counter()
    raw_parts: List[Tuple[int, int, Tuple[str, ...]]] = []

    for i in range(len(coords) - 1):
        p = coords[i]
        nxt = coords[i + 1]
        for tid in ends_at.get(p, ()):
            active[tid] -= 1
            if active[tid] <= 0:
                del active[tid]
        for tid in starts_at.get(p, ()):
            active[tid] += 1
        if active and nxt > p:
            tx_tup = tuple(sorted(active.keys()))
            s1 = p + 1
            e1 = nxt
            if raw_parts and raw_parts[-1][1] + 1 == s1 and raw_parts[-1][2] == tx_tup:
                raw_parts[-1] = (raw_parts[-1][0], e1, tx_tup)
            else:
                raw_parts.append((s1, e1, tx_tup))

    sub_bins: List[Tuple[int, int, Tuple[str, ...]]] = []
    for s1, e1, tx_tup in raw_parts:
        for bs, be in _subdivide_interval(s1, e1, max_bin_size):
            sub_bins.append((bs, be, tx_tup))
    return sub_bins


@dataclass
class ExonBinSupportResult:
    """Per-gene intronic posteriors and per-exonic-sub-bin cohort support calls."""

    # DataFrame with columns: bin_id, gene_id, chrom, strand, start, end, width, transcripts_str,
    # max_ratio_over_intron, min_cond_qval, supported
    exon_bins_df: pd.DataFrame
    # Mapping gene_id -> list of (bin_idx_in_gene, start_1b, end_1b, tx_set, is_supported)
    gene_bins: Dict[str, List[Tuple[int, int, int, frozenset[str], bool]]]
    # Per-(sample_id, gene_id) posterior intronic RPK
    intronic_rpk_post: Dict[Tuple[str, str], float]


def evaluate_cohort_intronic_background(
    gtf: TranscriptomeGTF,
    digests: Sequence[SampleBamDigest],
    sample_conditions: Dict[str, str],
    exon_bin_size_bp: int = 100,
    intron_bin_size_bp: int = 300,
    fdr: float = 0.05,
    coverage_floor: float = 2.0,
    intronic_mad_factor: float = 1.5,
    prior_var: float = 2.0,
    disp_slope: float = 5.0,
    disp_intercept: float = 0.01,
    min_condition_replicate_frac: float = 0.50,
) -> ExonBinSupportResult:
    """Score all exonic sub-bins of `gtf` against an Empirical Bayes intronic RPK background model across conditions."""
    if not digests or gtf.n_genes == 0:
        return ExonBinSupportResult(
            exon_bins_df=pd.DataFrame(),
            gene_bins={},
            intronic_rpk_post={},
        )

    # Index all exonic spans per (chrom, strand) so cross-gene overlaps are excluded from intronic background
    exons_by_cs: Dict[Tuple[str, str], List[Tuple[int, int, str]]] = collections.defaultdict(list)
    for g in gtf.genes.values():
        g_ex = merge_closed_intervals([ex for t in g.transcripts for ex in t.exons], merge_abutting=True)
        for s1, e1 in g_ex:
            exons_by_cs[(g.chrom, g.strand)].append((s1, e1, g.gene_id))

    for cs in exons_by_cs:
        exons_by_cs[cs].sort()

    # Build exonic and clean intronic sub-bin tables
    e_records: List[Tuple[str, str, str, int, int, Tuple[str, ...], int]] = []
    i_records: List[Tuple[str, str, str, int, int]] = []
    gene_intron_len: Dict[str, int] = {}

    # Pre-build start array per (chrom, strand) for fast overlap lookup
    cs_starts_idx = {
        cs: np.array([x[0] for x in lst], dtype=np.int32)
        for cs, lst in exons_by_cs.items()
    }

    for gid, gene in gtf.genes.items():
        ebins = _disjoin_gene_exons(gene, exon_bin_size_bp)
        for b_i, (bs, be, tx_tup) in enumerate(ebins):
            e_records.append((gid, gene.chrom, gene.strand, bs, be, tx_tup, b_i))

        # Mask own exons (+ 4bp splice site buffer) AND any overlapping other-gene same-strand exons
        g_start = gene.start
        g_end = gene.end
        cs_list = exons_by_cs[(gene.chrom, gene.strand)]
        s_arr = cs_starts_idx[(gene.chrom, gene.strand)]
        hi = int(np.searchsorted(s_arr, g_end, side="right"))
        masks: List[Tuple[int, int]] = []
        for s1, e1, _ in cs_list[:hi]:
            if e1 + 4 >= g_start and s1 - 4 <= g_end:
                masks.append((max(1, s1 - 4), e1 + 4))

        clean_introns = _subtract_intervals(g_start, g_end, masks)
        tot_ilen = 0
        for is1, ie1 in clean_introns:
            if ie1 - is1 + 1 < 15:
                continue
            tot_ilen += ie1 - is1 + 1
            for ibs, ibe in _subdivide_interval(is1, ie1, intron_bin_size_bp):
                i_records.append((gid, gene.chrom, gene.strand, ibs, ibe))
        gene_intron_len[gid] = tot_ilen

    n_ebins = len(e_records)
    n_ibins = len(i_records)
    n_samples = len(digests)

    e_genes = [r[0] for r in e_records]
    e_widths = np.array([r[4] - r[3] + 1 for r in e_records], dtype=np.float64)
    i_widths = np.array([r[4] - r[3] + 1 for r in i_records], dtype=np.float64) if n_ibins > 0 else np.empty(0)

    gene_list = sorted(gtf.genes.keys())
    gene_to_idx = {g: idx for idx, g in enumerate(gene_list)}
    n_genes = len(gene_list)
    e_gene_idx = np.array([gene_to_idx[g] for g in e_genes], dtype=np.int32)
    i_gene_idx = (
        np.array([gene_to_idx[r[0]] for r in i_records], dtype=np.int32)
        if n_ibins > 0
        else np.empty(0, dtype=np.int32)
    )
    g_intron_len_arr = np.array([gene_intron_len[g] for g in gene_list], dtype=np.float64)

    # Group bin indices by (chrom, strand) for single-call vectorized RLE querying
    e_by_cs: Dict[Tuple[str, str], List[int]] = collections.defaultdict(list)
    for idx, r in enumerate(e_records):
        e_by_cs[(r[1], r[2])].append(idx)
    i_by_cs: Dict[Tuple[str, str], List[int]] = collections.defaultdict(list)
    for idx, r in enumerate(i_records):
        i_by_cs[(r[1], r[2])].append(idx)

    e_starts_all = np.array([r[3] for r in e_records], dtype=np.int32)
    e_ends_all = np.array([r[4] for r in e_records], dtype=np.int32)
    i_starts_all = np.array([r[3] for r in i_records], dtype=np.int32) if n_ibins > 0 else np.empty(0, dtype=np.int32)
    i_ends_all = np.array([r[4] for r in i_records], dtype=np.int32) if n_ibins > 0 else np.empty(0, dtype=np.int32)

    # Pre-group intron bin indices per gene for robust median + ifactor*MAD calculation
    if n_ibins > 0:
        i_order = np.argsort(i_gene_idx, kind="mergesort")
        i_sorted_g = i_gene_idx[i_order]
        i_bounds = np.searchsorted(i_sorted_g, np.arange(n_genes + 1))
    else:
        i_order = np.empty(0, dtype=np.int32)
        i_bounds = np.zeros(n_genes + 1, dtype=np.int32)

    e_order = np.argsort(e_gene_idx, kind="mergesort")
    e_sorted_g = e_gene_idx[e_order]
    e_bounds = np.searchsorted(e_sorted_g, np.arange(n_genes + 1))

    sample_pvals = np.ones((n_samples, n_ebins), dtype=np.float64)
    sample_ratios = np.zeros((n_samples, n_ebins), dtype=np.float64)
    intronic_rpk_post_map: Dict[Tuple[str, str], float] = {}

    ln10_sq = math.log(10.0) ** 2

    for s_idx, dig in enumerate(digests):
        rlen = max(35.0, float(dig.mean_read_length))

        # 1. Query exonic bin counts & RPKs
        e_reads = np.zeros(n_ebins, dtype=np.float64)
        for (chrom, strand), idxs in e_by_cs.items():
            idx_arr = np.asarray(idxs, dtype=np.int32)
            e_reads[idx_arr] = dig.query_intervals_read_counts(
                chrom, strand, e_starts_all[idx_arr], e_ends_all[idx_arr]
            )
        e_eff_kb = (e_widths + (rlen - 1.0)) / 1000.0
        e_rpk = e_reads / np.maximum(1e-6, e_eff_kb)

        # Max exonic RPK per gene
        g_exon_max = np.zeros(n_genes, dtype=np.float64)
        for gi in range(n_genes):
            b0, b1 = int(e_bounds[gi]), int(e_bounds[gi + 1])
            if b1 > b0:
                g_exon_max[gi] = float(np.max(e_rpk[e_order[b0:b1]]))

        # 2. Query intronic bin counts & compute robust median + ifactor * log-MAD intronic RPK per gene
        g_intron_raw = np.zeros(n_genes, dtype=np.float64)
        if n_ibins > 0:
            i_reads = np.zeros(n_ibins, dtype=np.float64)
            for (chrom, strand), idxs in i_by_cs.items():
                idx_arr = np.asarray(idxs, dtype=np.int32)
                i_reads[idx_arr] = dig.query_intervals_read_counts(
                    chrom, strand, i_starts_all[idx_arr], i_ends_all[idx_arr]
                )
            i_eff_kb = (i_widths + (rlen - 1.0)) / 1000.0
            # +0.5 pseudocount stabilizes log-scale median/MAD on sparse introns
            i_rpk = (i_reads + 0.5) / np.maximum(1e-6, i_eff_kb)

            for gi in range(n_genes):
                b0, b1 = int(i_bounds[gi]), int(i_bounds[gi + 1])
                if b1 <= b0:
                    continue
                vals = i_rpk[i_order[b0:b1]]
                if len(vals) == 1:
                    g_intron_raw[gi] = float(vals[0])
                else:
                    lvals = np.log(np.maximum(1e-8, vals))
                    med_l = float(np.median(lvals))
                    mad_l = 1.4826 * float(np.median(np.abs(lvals - med_l)))
                    est = math.exp(med_l + intronic_mad_factor * mad_l)
                    g_intron_raw[gi] = min(float(np.max(vals)), est)

        # 3. Fit sample-level log10(intronic_RPK) ~ slope * log10(exonic_max_RPK) + intercept
        valid_trend = (g_intron_len_arr > 0) & (g_intron_raw > 0) & (g_exon_max > 1.0)
        if int(np.sum(valid_trend)) >= 10:
            x_tr = np.log10(g_exon_max[valid_trend])
            y_tr = np.log10(g_intron_raw[valid_trend])
            x_mean = float(np.mean(x_tr))
            y_mean = float(np.mean(y_tr))
            denom = float(np.sum((x_tr - x_mean) ** 2))
            slope = float(np.sum((x_tr - x_mean) * (y_tr - y_mean)) / denom) if denom > 1e-8 else 0.5
            slope = float(np.clip(slope, 0.05, 1.5))
            intercept = y_mean - slope * x_mean
        else:
            # Conservative fallback prior when few multi-exon genes exist (e.g. tiny synthetic test GTF)
            slope = 0.65
            intercept = -1.70

        # 4. Empirical Bayes posterior intronic RPK per gene
        prior_log10 = slope * np.log10(np.maximum(1e-3, g_exon_max)) + intercept
        mu_i = np.maximum(1e-4, g_intron_raw * ((g_intron_len_arr + (rlen - 1.0)) / 1000.0))
        sig2 = (1.0 / (mu_i * ln10_sq)) + (
            1.0 / (ln10_sq * ((disp_slope / mu_i) + disp_intercept))
        )
        has_intron = (g_intron_len_arr > 0) & (g_intron_raw > 0)
        mean_sig2 = float(np.mean(sig2[has_intron])) if np.any(has_intron) else 1.0
        prior_prec = 1.0 / max(1e-6, prior_var)
        data_prec = 1.0 / np.maximum(1e-6, sig2)

        post_log10 = np.where(
            has_intron,
            (data_prec * np.log10(np.maximum(1e-8, g_intron_raw)) + prior_prec * prior_log10)
            / (data_prec + prior_prec),
            prior_log10,
        )
        g_rpk_post = np.maximum(g_intron_raw, np.power(10.0, post_log10))
        g_rpk_post = np.maximum(1e-4, g_rpk_post)

        for gi, gid in enumerate(gene_list):
            intronic_rpk_post_map[(dig.sample_id, gid)] = float(g_rpk_post[gi])

        # 5. Per-exonic-bin NB upper-tail p-value and fold-over-intron ratio
        bin_rpk_post = g_rpk_post[e_gene_idx]
        mu_bin = np.maximum(1e-6, bin_rpk_post * e_eff_kb)
        size_bin = 1.0 / ((disp_slope / mu_bin) + disp_intercept)
        prob_bin = size_bin / (size_bin + mu_bin)

        # Upper-tail P(X > floor(reads)) = sf(floor(reads)) for discrete count comparison
        q_counts = np.floor(e_reads)
        pvals = nbinom.sf(q_counts - 1.0, size_bin, prob_bin)
        pvals = np.where(e_reads <= 0.0, 1.0, np.clip(pvals, 1e-300, 1.0))

        sample_pvals[s_idx, :] = pvals
        sample_ratios[s_idx, :] = e_rpk / np.maximum(1e-6, bin_rpk_post)

    # 6. Condition-concordant aggregation (union across conditions of replicate-consistent calls)
    cond_to_sidxs: Dict[str, List[int]] = collections.defaultdict(list)
    for s_idx, dig in enumerate(digests):
        c = sample_conditions.get(dig.sample_id, "cohort")
        cond_to_sidxs[c].append(s_idx)

    supported = np.zeros(n_ebins, dtype=bool)
    min_cond_qval = np.ones(n_ebins, dtype=np.float64)
    max_cond_ratio = np.zeros(n_ebins, dtype=np.float64)

    for cond, s_idxs in cond_to_sidxs.items():
        k_reps = len(s_idxs)
        sub_p = sample_pvals[s_idxs, :]
        sub_r = sample_ratios[s_idxs, :]

        if k_reps == 1:
            comb_p = sub_p[0]
        else:
            # Fisher's combined test across biological replicates of this condition
            stat = -2.0 * np.sum(np.log(np.clip(sub_p, 1e-300, 1.0)), axis=0)
            comb_p = chi2.sf(stat, df=2 * k_reps)

        q_cond = _benjamini_hochberg(comb_p)
        min_cond_qval = np.minimum(min_cond_qval, q_cond)

        req_reps = max(1, int(math.ceil(min_condition_replicate_frac * k_reps)))
        n_above_floor = np.sum(sub_r >= coverage_floor, axis=0)
        med_ratio = np.median(sub_r, axis=0)
        max_cond_ratio = np.maximum(max_cond_ratio, med_ratio)

        cond_pass = (q_cond < fdr) & (n_above_floor >= req_reps)
        supported |= cond_pass

    rows_out = []
    gene_bins_map: Dict[str, List[Tuple[int, int, int, frozenset[str], bool]]] = (
        collections.defaultdict(list)
    )
    for idx, (gid, chrom, strand, bs, be, tx_tup, b_i) in enumerate(e_records):
        is_sup = bool(supported[idx])
        gene_bins_map[gid].append((b_i, bs, be, frozenset(tx_tup), is_sup))
        rows_out.append(
            {
                "bin_id": f"E_{gid}_{b_i:04d}",
                "gene_id": gid,
                "chrom": chrom,
                "strand": strand,
                "start": bs,
                "end": be,
                "width": be - bs + 1,
                "transcripts": "+".join(tx_tup),
                "max_cond_median_ratio": float(max_cond_ratio[idx]),
                "min_cond_qval": float(min_cond_qval[idx]),
                "supported": is_sup,
            }
        )

    return ExonBinSupportResult(
        exon_bins_df=pd.DataFrame(rows_out),
        gene_bins=dict(gene_bins_map),
        intronic_rpk_post=intronic_rpk_post_map,
    )
