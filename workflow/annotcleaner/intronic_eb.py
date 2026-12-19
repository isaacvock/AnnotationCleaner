"""Vectorized cohort Empirical Bayes intronic RPK background model and condition-concordant exonic bin testing."""

from __future__ import annotations

import array
import collections
from dataclasses import dataclass
import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy.stats import chi2, nbinom

from .bam_digest import DigestInput, open_digest
from .gtf_graph import GeneLocus, TranscriptomeGTF, merge_closed_intervals

_INT32_CODE = "i" if array.array("i").itemsize == 4 else "l"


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


def _disjoin_gene_raw_parts(
    gene: GeneLocus,
) -> List[Tuple[int, int, Tuple[str, ...]]]:
    """Disjoin all transcripts of `gene` into maximal non-overlapping exonic parts `(start_1b, end_1b, tx_ids_tuple)`."""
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
    return raw_parts


def _disjoin_gene_exons(
    gene: GeneLocus, max_bin_size: int
) -> List[Tuple[int, int, Tuple[str, ...]]]:
    """Disjoin all transcripts of `gene` into non-overlapping exonic sub-bins `(start_1b, end_1b, tx_ids_tuple)`."""
    raw_parts = _disjoin_gene_raw_parts(gene)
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
    digests: Sequence[DigestInput],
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
    *,
    build_bins_df: bool = True,
    stream_bins_tsv: Optional[str | Path] = None,
) -> ExonBinSupportResult:
    """Score all exonic sub-bins of `gtf` against an Empirical Bayes intronic RPK background model across conditions."""
    if not digests or gtf.n_genes == 0:
        if stream_bins_tsv is not None:
            out_p = Path(stream_bins_tsv)
            out_p.parent.mkdir(parents=True, exist_ok=True)
            out_p.write_text(
                "bin_id\tgene_id\tchrom\tstrand\tstart\tend\twidth\ttranscripts\t"
                "max_cond_median_ratio\tmin_cond_qval\tsupported\n",
                encoding="utf-8",
            )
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

    cs_starts_idx = {
        cs: np.array([x[0] for x in lst], dtype=np.int32)
        for cs, lst in exons_by_cs.items()
    }

    gene_list = sorted(gtf.genes.keys())
    n_genes = len(gene_list)
    need_tx_strings = bool(build_bins_df or stream_bins_tsv is not None)

    # Compact flat C int32 buffers instead of multi-million Python tuple lists
    e_starts_buf = array.array(_INT32_CODE)
    e_ends_buf = array.array(_INT32_CODE)
    e_gidx_buf = array.array(_INT32_CODE)
    e_pidx_buf = array.array(_INT32_CODE)
    e_bi_buf = array.array(_INT32_CODE)
    e_bounds = np.zeros(n_genes + 1, dtype=np.int32)

    i_starts_buf = array.array(_INT32_CODE)
    i_ends_buf = array.array(_INT32_CODE)
    i_bounds = np.zeros(n_genes + 1, dtype=np.int32)
    g_intron_len_arr = np.zeros(n_genes, dtype=np.float64)

    e_by_cs_buf: Dict[Tuple[str, str], array.array] = {}
    i_by_cs_buf: Dict[Tuple[str, str], array.array] = {}

    # Share one `frozenset` (and optional `"+"`-joined string) per disjoined exon part rather than per 100-bp sub-bin
    part_fsets: List[frozenset[str]] = []
    part_joined: List[str] = []

    for gi, gid in enumerate(gene_list):
        gene = gtf.genes[gid]
        cs = (gene.chrom, gene.strand)
        eb_cs = e_by_cs_buf.get(cs)
        if eb_cs is None:
            eb_cs = array.array(_INT32_CODE)
            e_by_cs_buf[cs] = eb_cs

        raw_parts = _disjoin_gene_raw_parts(gene)
        b_i = 0
        for ps1, pe1, tx_tup in raw_parts:
            pidx = len(part_fsets)
            part_fsets.append(frozenset(tx_tup))
            if need_tx_strings:
                part_joined.append("+".join(tx_tup))
            for bs, be in _subdivide_interval(ps1, pe1, exon_bin_size_bp):
                eb_cs.append(len(e_starts_buf))
                e_starts_buf.append(bs)
                e_ends_buf.append(be)
                e_gidx_buf.append(gi)
                e_pidx_buf.append(pidx)
                e_bi_buf.append(b_i)
                b_i += 1
        e_bounds[gi + 1] = len(e_starts_buf)

        # Mask own exons (+ 4bp splice site buffer) AND any overlapping other-gene same-strand exons
        g_start = gene.start
        g_end = gene.end
        cs_list = exons_by_cs[cs]
        s_arr = cs_starts_idx[cs]
        hi = int(np.searchsorted(s_arr, g_end, side="right"))
        masks: List[Tuple[int, int]] = []
        for s1, e1, _ in cs_list[:hi]:
            if e1 + 4 >= g_start and s1 - 4 <= g_end:
                masks.append((max(1, s1 - 4), e1 + 4))

        clean_introns = _subtract_intervals(g_start, g_end, masks)
        tot_ilen = 0
        if clean_introns:
            ib_cs = i_by_cs_buf.get(cs)
            if ib_cs is None:
                ib_cs = array.array(_INT32_CODE)
                i_by_cs_buf[cs] = ib_cs
            for is1, ie1 in clean_introns:
                if ie1 - is1 + 1 < 15:
                    continue
                tot_ilen += ie1 - is1 + 1
                for ibs, ibe in _subdivide_interval(is1, ie1, intron_bin_size_bp):
                    ib_cs.append(len(i_starts_buf))
                    i_starts_buf.append(ibs)
                    i_ends_buf.append(ibe)
        i_bounds[gi + 1] = len(i_starts_buf)
        g_intron_len_arr[gi] = float(tot_ilen)

    del exons_by_cs, cs_starts_idx

    n_ebins = len(e_starts_buf)
    n_ibins = len(i_starts_buf)
    n_samples = len(digests)

    e_starts_all = np.frombuffer(e_starts_buf, dtype=np.int32).copy()
    e_ends_all = np.frombuffer(e_ends_buf, dtype=np.int32).copy()
    e_gene_idx = np.frombuffer(e_gidx_buf, dtype=np.int32).copy()
    e_pidx_all = np.frombuffer(e_pidx_buf, dtype=np.int32).copy()
    e_bi_all = np.frombuffer(e_bi_buf, dtype=np.int32).copy()
    del e_starts_buf, e_ends_buf, e_gidx_buf, e_pidx_buf, e_bi_buf

    i_starts_all = (
        np.frombuffer(i_starts_buf, dtype=np.int32).copy()
        if n_ibins > 0
        else np.empty(0, dtype=np.int32)
    )
    i_ends_all = (
        np.frombuffer(i_ends_buf, dtype=np.int32).copy()
        if n_ibins > 0
        else np.empty(0, dtype=np.int32)
    )
    del i_starts_buf, i_ends_buf

    e_by_cs = {cs: np.frombuffer(buf, dtype=np.int32).copy() for cs, buf in e_by_cs_buf.items()}
    i_by_cs = {cs: np.frombuffer(buf, dtype=np.int32).copy() for cs, buf in i_by_cs_buf.items()}
    del e_by_cs_buf, i_by_cs_buf

    e_widths = (e_ends_all - e_starts_all + 1).astype(np.float64)
    i_widths = (
        (i_ends_all - i_starts_all + 1).astype(np.float64)
        if n_ibins > 0
        else np.empty(0, dtype=np.float64)
    )

    sample_pvals = np.ones((n_samples, n_ebins), dtype=np.float64)
    sample_ratios = np.zeros((n_samples, n_ebins), dtype=np.float64)
    intronic_rpk_post_map: Dict[Tuple[str, str], float] = {}
    sample_ids_seen: List[str] = []

    ln10_sq = math.log(10.0) ** 2

    # Stream one sample digest at a time (`load_rle=True, load_sjs=False, load_ends=False`)
    for s_idx, dig_ref in enumerate(digests):
        dig = open_digest(dig_ref, load_rle=True, load_sjs=False, load_ends=False)
        sample_ids_seen.append(dig.sample_id)
        rlen = max(35.0, float(dig.mean_read_length))

        # 1. Query exonic bin counts & width-unbiased RPKs (`e_reads = area / rlen` is already proportional to `e_widths`)
        e_reads = np.zeros(n_ebins, dtype=np.float64)
        for (chrom, strand), idx_arr in e_by_cs.items():
            e_reads[idx_arr] = dig.query_intervals_read_counts(
                chrom, strand, e_starts_all[idx_arr], e_ends_all[idx_arr]
            )
        e_kb = np.maximum(1e-6, e_widths / 1000.0)
        e_rpk = e_reads / e_kb

        # Max exonic RPK per gene (bins for gene `gi` are already contiguous at `[e_bounds[gi]:e_bounds[gi+1]]`)
        g_exon_max = np.zeros(n_genes, dtype=np.float64)
        for gi in range(n_genes):
            b0, b1 = int(e_bounds[gi]), int(e_bounds[gi + 1])
            if b1 > b0:
                g_exon_max[gi] = float(np.max(e_rpk[b0:b1]))

        # 2. Query intronic bin counts & compute robust median + ifactor * log-MAD intronic RPK per gene
        g_intron_raw = np.zeros(n_genes, dtype=np.float64)
        if n_ibins > 0:
            i_reads = np.zeros(n_ibins, dtype=np.float64)
            for (chrom, strand), idx_arr in i_by_cs.items():
                i_reads[idx_arr] = dig.query_intervals_read_counts(
                    chrom, strand, i_starts_all[idx_arr], i_ends_all[idx_arr]
                )
            i_kb = np.maximum(1e-6, i_widths / 1000.0)
            # Width-scaled pseudocount stabilizes log-scale median/MAD on sparse introns without inflating tiny <rlen introns
            i_pseudo = 0.5 * (i_widths / np.maximum(i_widths, rlen))
            i_rpk = (i_reads + i_pseudo) / i_kb
            del i_reads, i_pseudo

            for gi in range(n_genes):
                b0, b1 = int(i_bounds[gi]), int(i_bounds[gi + 1])
                if b1 <= b0:
                    continue
                vals = i_rpk[b0:b1]
                if len(vals) == 1:
                    g_intron_raw[gi] = float(vals[0])
                else:
                    lvals = np.log(np.maximum(1e-8, vals))
                    med_l = float(np.median(lvals))
                    mad_l = 1.4826 * float(np.median(np.abs(lvals - med_l)))
                    est = math.exp(med_l + intronic_mad_factor * mad_l)
                    g_intron_raw[gi] = min(float(np.max(vals)), est)
            del i_rpk

        # Release this sample's RLE coverage arrays immediately before statistical updates / next sample
        sid_cur = dig.sample_id
        del dig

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
        mu_i = np.maximum(1e-4, g_intron_raw * (g_intron_len_arr / 1000.0))
        sig2 = (((1.0 + disp_slope) / mu_i) + disp_intercept) / ln10_sq
        has_intron = (g_intron_len_arr > 0) & (g_intron_raw > 0)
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
            intronic_rpk_post_map[(sid_cur, gid)] = float(g_rpk_post[gi])

        # 5. Per-exonic-bin NB upper-tail p-value and fold-over-intron ratio
        # On short bins (`width < rlen`, e.g. cassette sub-bins or alt-splice disjoin slivers), each overlapping read
        # contributes at most `width` bases, so effective distinct read count is `area / min(width, rlen)`.
        eff_read_scale = rlen / np.maximum(1.0, np.minimum(e_widths, rlen))
        e_obs_counts = e_reads * eff_read_scale
        bin_rpk_post = g_rpk_post[e_gene_idx]
        mu_bin = np.maximum(1e-6, bin_rpk_post * e_kb * eff_read_scale)
        size_bin = 1.0 / ((disp_slope / mu_bin) + disp_intercept)
        prob_bin = size_bin / (size_bin + mu_bin)

        # Upper-tail P(X > floor(obs_counts)) = sf(floor(obs_counts) - 1) for discrete count comparison
        q_counts = np.floor(e_obs_counts)
        pvals = nbinom.sf(q_counts - 1.0, size_bin, prob_bin)
        pvals = np.where(q_counts <= 0.0, 1.0, np.clip(pvals, 1e-300, 1.0))

        sample_pvals[s_idx, :] = pvals
        sample_ratios[s_idx, :] = e_rpk / np.maximum(1e-6, bin_rpk_post)

    # Free all intronic bin structures now that per-sample intronic posteriors are computed
    del i_starts_all, i_ends_all, i_widths, i_by_cs, i_bounds, e_by_cs

    # 6. Condition-concordant aggregation (union across conditions of replicate-consistent calls)
    cond_to_sidxs: Dict[str, List[int]] = collections.defaultdict(list)
    for s_idx, sid_cur in enumerate(sample_ids_seen):
        c = sample_conditions.get(sid_cur, "cohort")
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

    del sample_pvals, sample_ratios

    gene_bins_map: Dict[str, List[Tuple[int, int, int, frozenset[str], bool]]] = {}
    s_list = e_starts_all.tolist()
    e_list = e_ends_all.tolist()
    p_list = e_pidx_all.tolist()
    bi_list = e_bi_all.tolist()
    sup_list = supported.tolist()

    for gi, gid in enumerate(gene_list):
        b0, b1 = int(e_bounds[gi]), int(e_bounds[gi + 1])
        if b1 > b0:
            gene_bins_map[gid] = [
                (bi_list[k], s_list[k], e_list[k], part_fsets[p_list[k]], sup_list[k])
                for k in range(b0, b1)
            ]

    if stream_bins_tsv is not None:
        out_p = Path(stream_bins_tsv)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        rat_list = max_cond_ratio.tolist()
        qv_list = min_cond_qval.tolist()
        with open(out_p, "w", encoding="utf-8", newline="\n", buffering=8 * 1024 * 1024) as fh:
            fh.write(
                "bin_id\tgene_id\tchrom\tstrand\tstart\tend\twidth\ttranscripts\t"
                "max_cond_median_ratio\tmin_cond_qval\tsupported\n"
            )
            for gi, gid in enumerate(gene_list):
                b0, b1 = int(e_bounds[gi]), int(e_bounds[gi + 1])
                if b1 <= b0:
                    continue
                gene = gtf.genes[gid]
                chrom = gene.chrom
                strand = gene.strand
                for k in range(b0, b1):
                    bs = s_list[k]
                    be = e_list[k]
                    fh.write(
                        f"E_{gid}_{bi_list[k]:04d}\t{gid}\t{chrom}\t{strand}\t{bs}\t{be}\t"
                        f"{be - bs + 1}\t{part_joined[p_list[k]]}\t{rat_list[k]}\t{qv_list[k]}\t{sup_list[k]}\n"
                    )

    if build_bins_df:
        bin_ids: List[str] = []
        gids_col: List[str] = []
        chroms_col: List[str] = []
        strands_col: List[str] = []
        txs_col: List[str] = []
        for gi, gid in enumerate(gene_list):
            b0, b1 = int(e_bounds[gi]), int(e_bounds[gi + 1])
            if b1 <= b0:
                continue
            gene = gtf.genes[gid]
            cnt = b1 - b0
            gids_col.extend([gid] * cnt)
            chroms_col.extend([gene.chrom] * cnt)
            strands_col.extend([gene.strand] * cnt)
            for k in range(b0, b1):
                bin_ids.append(f"E_{gid}_{bi_list[k]:04d}")
                txs_col.append(part_joined[p_list[k]])
        exon_bins_df = pd.DataFrame(
            {
                "bin_id": bin_ids,
                "gene_id": gids_col,
                "chrom": chroms_col,
                "strand": strands_col,
                "start": e_starts_all,
                "end": e_ends_all,
                "width": (e_ends_all - e_starts_all + 1),
                "transcripts": txs_col,
                "max_cond_median_ratio": max_cond_ratio,
                "min_cond_qval": min_cond_qval,
                "supported": supported,
            }
        )
    else:
        exon_bins_df = pd.DataFrame()

    return ExonBinSupportResult(
        exon_bins_df=exon_bins_df,
        gene_bins=gene_bins_map,
        intronic_rpk_post=intronic_rpk_post_map,
    )
