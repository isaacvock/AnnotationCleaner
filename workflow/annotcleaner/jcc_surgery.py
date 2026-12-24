"""Stage-2 closed-loop fastJCC-guided post-hoc transcriptome surgery with monotonic locus checkpointing."""

from __future__ import annotations

import collections
from dataclasses import dataclass
import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numba as nb
import numpy as np
import pandas as pd
import pyfaidx

from fastjcc.annotation import ReferenceAnnotation, load_annotation
from fastjcc.bias import FragmentBiasModel
from fastjcc.predict import (
    aggregate_predicted_junction_counts,
    predict_junction_probabilities,
)
from fastjcc.stats import _solve_interval_jcc_1d

from .bam_digest import DigestInput, LazyBamDigest, SampleBamDigest, open_digest
from .end_caller import CANONICAL_CPA_MOTIFS, EndPeakCatalog
from .gtf_graph import GeneLocus, TranscriptModel, TranscriptomeGTF
from .intronic_eb import _disjoin_gene_exons


RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@nb.njit(cache=True)
def _detect_stepdown_bin_numba(
    binned_cov: np.ndarray,
    min_body_bins: int,
    min_tail_bins: int,
    min_drop_ratio: float,
    penalty_scale: float,
) -> Tuple[int, float, float]:
    """Locate the optimal 5'->3' Poisson/quasi-Poisson step-down cliff index in 10-bp binned terminal coverage.

    Returns `(best_split_bin, drop_ratio, deviance_gain)` or `(-1, 1.0, 0.0)` when no significant cliff exists.
    """
    n = len(binned_cov)
    if n < min_body_bins + min_tail_bins:
        return -1, 1.0, 0.0

    # Estimate local quasi-Poisson overdispersion from first differences so smooth GC waves don't over-trigger
    mean_all = 0.0
    for i in range(n):
        mean_all += binned_cov[i]
    mean_all /= float(n)
    if mean_all < 1.0:
        return -1, 1.0, 0.0

    diffs = np.empty(n - 1, dtype=np.float64)
    for i in range(n - 1):
        d = binned_cov[i + 1] - binned_cov[i]
        diffs[i] = d * d
    med_d2 = np.median(diffs)
    phi = max(1.0, med_d2 / max(1e-3, 2.0 * mean_all))

    pref = np.zeros(n + 1, dtype=np.float64)
    for i in range(n):
        pref[i + 1] = pref[i] + max(0.0, binned_cov[i])

    tot = pref[n]
    mu_null = max(1e-6, tot / float(n))
    ll_null = tot * math.log(mu_null)

    best_k = -1
    best_gain = 0.0
    best_ratio = 1.0
    req_gain = penalty_scale * phi

    for k in range(min_body_bins, n - min_tail_bins + 1):
        s_left = pref[k]
        s_right = tot - s_left
        mu_l = max(1e-6, s_left / float(k))
        mu_r = max(1e-6, s_right / float(n - k))
        ratio = mu_l / max(0.25, mu_r)
        if ratio < min_drop_ratio:
            continue
        ll_split = 0.0
        if s_left > 0:
            ll_split += s_left * math.log(mu_l)
        if s_right > 0:
            ll_split += s_right * math.log(mu_r)
        dev_gain = 2.0 * (ll_split - ll_null)
        if dev_gain >= req_gain and dev_gain > best_gain:
            best_gain = dev_gain
            best_k = k
            best_ratio = ratio

    return best_k, best_ratio, best_gain


def find_terminal_changepoint_1b(
    cov_genomic_1b: np.ndarray,
    exon_start_1b: int,
    exon_end_1b: int,
    strand: str,
    end_kind: str,  # '3p' or '5p'
    fasta: Optional[pyfaidx.Fasta] = None,
    chrom: str = "",
    called_peaks: Sequence[int] = (),
    bin_bp: int = 10,
    min_body_bp: int = 50,
    min_tail_trim_bp: int = 75,
    min_step_drop_ratio: float = 4.0,
    pelt_penalty: float = 12.0,
) -> Optional[int]:
    """Detect a terminal readthrough overextension cliff on `[exon_start_1b, exon_end_1b]` and return the trimmed 1-based coordinate."""
    width = exon_end_1b - exon_start_1b + 1
    if width < min_body_bp + min_tail_trim_bp or len(cov_genomic_1b) != width:
        return None

    # Orient coverage array from internal splice site -> distal terminal end
    # For 3' end on + strand (or 5' end on - strand): splice site is at left (index 0), distal end is right (index width-1)
    # For 3' end on - strand (or 5' end on + strand): splice site is at right (index width-1), distal end is left (index 0)
    forward_distal = (strand == "+" and end_kind == "3p") or (
        strand == "-" and end_kind == "5p"
    )
    oriented = cov_genomic_1b if forward_distal else cov_genomic_1b[::-1]

    n_bins = width // bin_bp
    if n_bins < 8:
        return None
    binned = np.mean(oriented[: n_bins * bin_bp].reshape(n_bins, bin_bp), axis=1)
    min_b_bins = max(3, min_body_bp // bin_bp)
    min_t_bins = max(3, min_tail_trim_bp // bin_bp)

    k_bin, _, _ = _detect_stepdown_bin_numba(
        binned,
        min_body_bins=min_b_bins,
        min_tail_bins=min_t_bins,
        min_drop_ratio=min_step_drop_ratio,
        penalty_scale=pelt_penalty,
    )
    if k_bin < 0:
        return None

    # Refine 10-bp bin split to sharpest 1-bp derivative within +-bin_bp
    approx_off = k_bin * bin_bp
    lo_off = max(min_body_bp, approx_off - bin_bp)
    hi_off = min(width - min_tail_trim_bp, approx_off + bin_bp)
    best_off = approx_off
    if hi_off > lo_off:
        best_drop = -1.0
        for off in range(lo_off, hi_off + 1):
            l_m = float(np.mean(oriented[max(0, off - 25) : off]))
            r_m = float(np.mean(oriented[off : min(width, off + 25)]))
            if l_m - r_m > best_drop:
                best_drop = l_m - r_m
                best_off = off

    # Convert 0-based `best_off` (number of retained bases from splice boundary) back to 1-based genomic coordinate
    if forward_distal:
        raw_coord_1b = exon_start_1b + best_off - 1
    else:
        raw_coord_1b = exon_end_1b - best_off + 1

    # Snap within +-50 bp to a called 5'/3' end peak if available
    if called_peaks:
        near_pks = [p for p in called_peaks if abs(p - raw_coord_1b) <= 60]
        if near_pks:
            return min(near_pks, key=lambda p: abs(p - raw_coord_1b))

    # For 3' ends without dedicated 3'-seq peaks, check if a canonical AATAAA/ATTAAA hexamer lies ~15-30 bp upstream
    # of a sharp cleavage drop within [raw_coord_1b - 40, raw_coord_1b + 40]
    if end_kind == "3p" and fasta is not None and chrom:
        fa_c = chrom if chrom in fasta else (chrom[3:] if chrom.startswith("chr") else f"chr{chrom}")
        if fa_c in fasta:
            c_len = len(fasta[fa_c])
            w_lo = max(exon_start_1b + min_body_bp, raw_coord_1b - 45)
            w_hi = min(exon_end_1b - 20, min(c_len, raw_coord_1b + 45))
            if w_hi > w_lo + 25:
                if strand == "+":
                    sub = str(fasta[fa_c][max(0, w_lo - 35) : w_hi]).upper()
                    for motif in CANONICAL_CPA_MOTIFS:
                        pos_m = sub.rfind(motif)
                        if pos_m >= 0:
                            # Canonical cleavage occurs ~18-24 nt downstream of AATAAA start
                            cleav_1b = max(1, w_lo - 35 + 1) + pos_m + 22
                            if abs(cleav_1b - raw_coord_1b) <= 45 and exon_start_1b < cleav_1b < exon_end_1b:
                                return cleav_1b
                else:
                    sub_raw = str(fasta[fa_c][w_lo - 1 : min(c_len, w_hi + 35)]).upper()
                    sub_rc = sub_raw.translate(RC_TABLE)[::-1]
                    for motif in CANONICAL_CPA_MOTIFS:
                        pos_m = sub_rc.rfind(motif)
                        if pos_m >= 0:
                            cleav_1b = min(c_len, w_hi + 35) - (pos_m + 22)
                            if abs(cleav_1b - raw_coord_1b) <= 45 and exon_start_1b < cleav_1b < exon_end_1b:
                                return cleav_1b

    return raw_coord_1b


def _build_mini_fastjcc_annotation(
    gene: GeneLocus, fasta: pyfaidx.Fasta
) -> Optional[ReferenceAnnotation]:
    """Construct an in-memory 1-gene `fastjcc.annotation.ReferenceAnnotation` in <0.5 ms for exact local JCC checks."""
    txs = gene.transcripts
    if not txs:
        return None

    fa_c = gene.chrom
    if fa_c not in fasta:
        alt = fa_c[3:] if fa_c.startswith("chr") else f"chr{fa_c}"
        if alt not in fasta:
            return None
        fa_c = alt

    base_lut = np.full(256, 4, dtype=np.uint8)
    base_lut[ord("A")] = 0
    base_lut[ord("C")] = 1
    base_lut[ord("G")] = 2
    base_lut[ord("T")] = 3

    st_code = 1 if gene.strand == "+" else -1
    n_tx = len(txs)
    tx_ids = [t.transcript_id for t in txs]
    tx_gene_idx = np.zeros(n_tx, dtype=np.int32)
    tx_strands = np.full(n_tx, st_code, dtype=np.int8)
    tx_lengths = np.array([t.spliced_length for t in txs], dtype=np.int32)

    ex_s_list: List[int] = []
    ex_e_list: List[int] = []
    tx_exon_indptr = np.zeros(n_tx + 1, dtype=np.int32)

    junc_map: Dict[Tuple[int, int], int] = {}
    junc_starts_l: List[int] = []
    junc_ends_l: List[int] = []

    tx_j_indptr = np.zeros(n_tx + 1, dtype=np.int32)
    tx_j_indices: List[int] = []
    tx_j_pos: List[int] = []

    seq_chunks: List[np.ndarray] = []
    tx_seq_indptr = np.zeros(n_tx + 1, dtype=np.int64)

    for ti, tx in enumerate(txs):
        for es, ee in tx.exons:
            ex_s_list.append(es)
            ex_e_list.append(ee)
        tx_exon_indptr[ti + 1] = len(ex_s_list)

        # RNA-ordered junction offsets (0-based position of donor base in 5'->3' spliced transcript)
        L_t = int(tx_lengths[ti])
        cum_g = 0
        j_pairs: List[Tuple[int, int]] = []
        for k_e in range(len(tx.exons) - 1):
            es, ee = tx.exons[k_e]
            cum_g += ee - es + 1
            js1 = ee + 1
            je1 = tx.exons[k_e + 1][0] - 1
            j_idx = junc_map.get((js1, je1))
            if j_idx is None:
                j_idx = len(junc_starts_l)
                junc_map[(js1, je1)] = j_idx
                junc_starts_l.append(js1)
                junc_ends_l.append(je1)
            rna_pos = (cum_g - 1) if st_code > 0 else (L_t - cum_g - 1)
            j_pairs.append((rna_pos, j_idx))
        j_pairs.sort()
        for r_p, j_i in j_pairs:
            tx_j_indices.append(j_i)
            tx_j_pos.append(r_p)
        tx_j_indptr[ti + 1] = len(tx_j_indices)

        raw_s = "".join(str(fasta[fa_c][es - 1 : ee]) for es, ee in tx.exons).upper()
        if st_code < 0:
            raw_s = raw_s.translate(RC_TABLE)[::-1]
        arr_u8 = base_lut[np.frombuffer(raw_s.encode("ascii", errors="replace"), dtype=np.uint8)]
        seq_chunks.append(arr_u8)
        tx_seq_indptr[ti + 1] = tx_seq_indptr[ti] + len(arr_u8)

    n_junc = len(junc_starts_l)
    stranded_junc_map = {(gene.chrom, junc_starts_l[i], junc_ends_l[i], st_code): i for i in range(n_junc)}
    unstranded_junc_map = {(gene.chrom, junc_starts_l[i], junc_ends_l[i]): [i] for i in range(n_junc)}

    st_sites: Dict[Tuple[str, int, int], Tuple[int, ...]] = {}
    un_sites: Dict[Tuple[str, int], Tuple[int, ...]] = {}
    for js1, je1 in zip(junc_starts_l, junc_ends_l):
        st_sites[(gene.chrom, st_code, js1)] = (0,)
        st_sites[(gene.chrom, st_code, je1)] = (0,)
        un_sites[(gene.chrom, js1)] = (0,)
        un_sites[(gene.chrom, je1)] = (0,)

    junc_owners: List[List[str]] = []
    for i in range(n_junc):
        pair = (junc_starts_l[i], junc_ends_l[i])
        junc_owners.append([t.transcript_id for t in txs if pair in t.introns])

    return ReferenceAnnotation(
        gene_ids=[gene.gene_id],
        gene_names=[gene.gene_name or gene.gene_id],
        gene_types=[gene.gene_biotype or "protein_coding"],
        gene_chroms=[gene.chrom],
        gene_strands=[gene.strand],
        gene_id_to_idx={gene.gene_id: 0},
        gene_base_to_idx={gene.gene_id.split(".")[0]: 0},
        tx_ids=tx_ids,
        tx_gene_idx=tx_gene_idx,
        tx_chroms=[gene.chrom] * n_tx,
        tx_strands=tx_strands,
        tx_lengths=tx_lengths,
        tx_genomic_start=np.array([t.start for t in txs], dtype=np.int32),
        tx_genomic_end=np.array([t.end for t in txs], dtype=np.int32),
        tx_id_to_idx={tid: i for i, tid in enumerate(tx_ids)},
        tx_base_to_idx={tid.split(".")[0]: i for i, tid in enumerate(tx_ids)},
        tx_exon_indptr=tx_exon_indptr,
        exon_starts=np.asarray(ex_s_list, dtype=np.int32),
        exon_ends=np.asarray(ex_e_list, dtype=np.int32),
        gene_tx_indptr=np.array([0, n_tx], dtype=np.int32),
        gene_tx_indices=np.arange(n_tx, dtype=np.int32),
        junc_chroms=[gene.chrom] * n_junc,
        junc_starts=np.asarray(junc_starts_l, dtype=np.int32),
        junc_ends=np.asarray(junc_ends_l, dtype=np.int32),
        junc_strands=np.full(n_junc, st_code, dtype=np.int8),
        stranded_junc_map=stranded_junc_map,
        unstranded_junc_map=unstranded_junc_map,
        tx_junc_indptr=tx_j_indptr,
        tx_junc_indices=np.asarray(tx_j_indices, dtype=np.int32),
        tx_junc_pos=np.asarray(tx_j_pos, dtype=np.int32),
        gene_junc_indptr=np.array([0, n_junc], dtype=np.int32),
        gene_junc_indices=np.arange(n_junc, dtype=np.int32),
        gene_junc_labels=[f"J{i + 1}" for i in range(n_junc)],
        gene_junc_tx_strs=[",".join(junc_owners[i]) for i in range(n_junc)],
        stranded_site_to_genes=st_sites,
        unstranded_site_to_genes=un_sites,
        seq_flat=np.concatenate(seq_chunks) if seq_chunks else np.empty(0, dtype=np.uint8),
        tx_seq_indptr=tx_seq_indptr,
    )


def _local_gene_em_counts(
    gene: GeneLocus,
    ann: ReferenceAnnotation,
    tx_junc_probs: np.ndarray,
    dig: SampleBamDigest,
    mean_frag_len: float,
    max_iter: int = 40,
) -> np.ndarray:
    """Fast local EM predicting relative transcript abundances from disjoint exonic sub-bins + splice-junction observations."""
    n_tx = len(gene.transcripts)
    if n_tx == 1:
        return np.array([100.0], dtype=np.float64)

    # Disjoin gene into disjoint exonic parts (max_bin_size=250)
    parts = _disjoin_gene_exons(gene, max_bin_size=250)
    if not parts:
        return np.ones(n_tx, dtype=np.float64)

    b_starts = np.array([p[0] for p in parts], dtype=np.int32)
    b_ends = np.array([p[1] for p in parts], dtype=np.int32)
    b_widths = (b_ends - b_starts + 1).astype(np.float64)
    obs_bins = dig.query_intervals_read_counts(gene.chrom, gene.strand, b_starts, b_ends)

    tid_to_i = {t.transcript_id: i for i, t in enumerate(gene.transcripts)}
    eff_tx_lens = np.maximum(25.0, ann.tx_lengths.astype(np.float64) - mean_frag_len + 1.0)

    # Feature-by-transcript rate matrix A[f, t]: probability that a fragment from transcript t lands in feature f
    n_b = len(parts)
    n_j = ann.n_junc
    A = np.zeros((n_b + n_j, n_tx), dtype=np.float64)
    y = np.zeros(n_b + n_j, dtype=np.float64)
    y[:n_b] = obs_bins

    for b_i, (_, _, tx_tup) in enumerate(parts):
        w_b = b_widths[b_i]
        for tid in tx_tup:
            ti = tid_to_i[tid]
            A[b_i, ti] = w_b / max(float(ann.tx_lengths[ti]), 1.0)

    for j_i in range(n_j):
        js1 = int(ann.junc_starts[j_i])
        je1 = int(ann.junc_ends[j_i])
        u_c, m_c = dig.sj_table.get((gene.chrom, js1, je1, gene.strand), (0.0, 0.0))
        y[n_b + j_i] = u_c + 0.5 * m_c

    for ti in range(n_tx):
        p0 = int(ann.tx_junc_indptr[ti])
        p1 = int(ann.tx_junc_indptr[ti + 1])
        for ptr in range(p0, p1):
            j_i = int(ann.tx_junc_indices[ptr])
            A[n_b + j_i, ti] = float(tx_junc_probs[ptr])

    tot_y = float(np.sum(y))
    if tot_y <= 0:
        return np.ones(n_tx, dtype=np.float64)

    # Scale columns by 1 / eff_tx_len so unspliced terminal readthrough length inflates/redistributes EM mass
    # identically to Salmon/RSEM's generative transcript-abundance likelihood!
    col_norms = np.maximum(1e-8, np.sum(A, axis=0))
    # Weight per molecule proportional to eff_tx_len
    theta = np.ones(n_tx, dtype=np.float64) / float(n_tx)
    W = A * (eff_tx_lens[None, :] / np.maximum(1.0, ann.tx_lengths.astype(np.float64))[None, :])
    denom_t = np.maximum(1e-8, np.sum(W, axis=0))

    for _ in range(max_iter):
        pred_f = W @ theta
        ratio_f = np.where(pred_f > 1e-12, y / pred_f, 0.0)
        theta_new = theta * (W.T @ ratio_f) / denom_t
        s_new = float(np.sum(theta_new))
        if s_new <= 0:
            break
        theta_new /= s_new
        if float(np.max(np.abs(theta_new - theta))) < 1e-6:
            theta = theta_new
            break
        theta = theta_new

    # Expected fragment count per transcript = theta_t * eff_len_t (rescaled to total observed reads)
    frag_weights = theta * eff_tx_lens
    fw_sum = float(np.sum(frag_weights))
    return (frag_weights * (tot_y / fw_sum)) if fw_sum > 0 else np.ones(n_tx, dtype=np.float64)


def evaluate_local_locus_jcc(
    gene: GeneLocus,
    fasta: pyfaidx.Fasta,
    digests: Sequence[SampleBamDigest],
    bias_models: Dict[str, FragmentBiasModel],
    min_overhang: int = 3,
    block_size: int = 4,
) -> Tuple[float, float]:
    """Score `(median_jcc_interval, median_novel_sj_frac)` for candidate `gene` across cohort samples in milliseconds."""
    ann = _build_mini_fastjcc_annotation(gene, fasta)
    if ann is None or ann.n_junc == 0:
        return 0.0, 0.0

    g_start = gene.start
    g_end = gene.end
    annot_jset = {
        (int(ann.junc_starts[i]), int(ann.junc_ends[i])) for i in range(ann.n_junc)
    }
    annot_sites = {s for pair in annot_jset for s in pair}

    jcc_vals: List[float] = []
    novel_fracs: List[float] = []

    for dig in digests:
        bmod = bias_models.get(dig.sample_id)
        if bmod is None:
            continue
        R = np.zeros(ann.n_junc, dtype=np.float64)
        M = np.zeros(ann.n_junc, dtype=np.float64)
        for j_i in range(ann.n_junc):
            js1 = int(ann.junc_starts[j_i])
            je1 = int(ann.junc_ends[j_i])
            u_c, m_c = dig.get_sj(gene.chrom, js1, je1, gene.strand)
            R[j_i] = u_c
            M[j_i] = m_c

        tot_r = float(np.sum(R))
        if tot_r < 5.0:
            continue

        novel_u = 0.0
        for js1, je1, u_c, _ in dig.iter_sjs_in_region(
            gene.chrom, gene.strand, g_start, g_end
        ):
            if (js1, je1) not in annot_jset and (js1 in annot_sites or je1 in annot_sites):
                novel_u += u_c

        tx_probs = predict_junction_probabilities(
            ann, bmod, min_overhang=min_overhang, block_size=block_size, threads=1
        )
        tx_counts = _local_gene_em_counts(
            gene, ann, tx_probs, dig, bmod.mean_frag_len
        )
        pred_j = aggregate_predicted_junction_counts(
            ann, tx_probs, tx_counts, strand_specific=bmod.strand_specific
        )
        if float(np.sum(pred_j)) <= 1e-9:
            jcc_v = 1.0
        else:
            jcc_v, _ = _solve_interval_jcc_1d(R, M, pred_j)
        jcc_vals.append(float(jcc_v))
        novel_fracs.append(float(novel_u / max(1.0, tot_r + novel_u)))

    if not jcc_vals:
        return 0.0, 0.0
    return float(np.median(jcc_vals)), float(np.median(novel_fracs))


def run_jcc_guided_posthoc_surgery(
    gtf: TranscriptomeGTF,
    fasta_path: str | Path,
    digests: Sequence[DigestInput],
    bias_models: Dict[str, FragmentBiasModel],
    stage1_cohort_gene_df: pd.DataFrame,
    stage1_sample_junc_dfs: Dict[str, pd.DataFrame],
    sample_conditions: Dict[str, str],
    peak_catalog: Optional[EndPeakCatalog] = None,
    catalog_gtf: Optional[TranscriptomeGTF] = None,
    jcc_trigger_threshold: float = 0.20,
    quant_gap_threshold: float = 0.12,
    pelt_penalty: float = 12.0,
    min_step_drop_ratio: float = 4.0,
    min_tail_trim_bp: int = 75,
    ghost_junc_z_cutoff: float = -3.0,
    starved_junc_z_cutoff: float = 3.0,
    defuse_readthrough: bool = True,
    rescue_missing_catalog_sjs: bool = True,
    novel_sj_rescue_frac: float = 0.15,
    require_monotonic_jcc: bool = True,
) -> Tuple[TranscriptomeGTF, pd.DataFrame]:
    """Execute Stage-2 closed-loop JCC-guided surgical operators across flagged loci."""
    if stage1_cohort_gene_df.empty or gtf.n_genes == 0:
        return gtf, pd.DataFrame()

    # Index junction z-residuals per (gene_id, j_start, j_end) across conditions
    # Keep max(z) and median(z) per condition so condition-specific junctions aren't treated as constitutively ghost!
    junc_cond_z: Dict[Tuple[str, int, int], Dict[str, List[float]]] = collections.defaultdict(
        lambda: collections.defaultdict(list)
    )
    for sid, jdf in stage1_sample_junc_dfs.items():
        if jdf.empty or "z_residual" not in jdf.columns:
            continue
        cond = sample_conditions.get(sid, "cohort")
        valid_j = jdf.dropna(subset=["z_residual"])
        for row in valid_j.itertuples(index=False):
            junc_cond_z[(str(row.gene_id), int(row.start), int(row.end))][cond].append(
                float(row.z_residual)
            )

    # Index optional catalog_gtf transcripts by individual intron for missing-SJ rescue
    cat_txs_by_intron: Dict[Tuple[str, str, int, int], List[TranscriptModel]] = (
        collections.defaultdict(list)
    )
    if catalog_gtf is not None and rescue_missing_catalog_sjs:
        for ct in catalog_gtf.iter_transcripts():
            for js1, je1 in ct.introns:
                cat_txs_by_intron[(ct.chrom, ct.strand, js1, je1)].append(ct)

    used_tx_ids: Set[str] = {t.transcript_id for t in gtf.iter_transcripts()}
    fa = pyfaidx.Fasta(str(fasta_path), as_raw=True, sequence_always_upper=True)
    audit_rows: List[Dict[str, object]] = []

    try:
        coh_by_gene = stage1_cohort_gene_df.set_index("gene_id")
        has_lazy = any(isinstance(d, LazyBamDigest) for d in digests)
        gids_by_chrom: Dict[str, List[str]] = collections.defaultdict(list)
        for gid in gtf.genes:
            if gid in coh_by_gene.index:
                gids_by_chrom[gtf.genes[gid].chrom].append(gid)

        for chrom_cur, chrom_gids in gids_by_chrom.items():
            active_digests: List[SampleBamDigest] = (
                [
                    open_digest(
                        d,
                        load_rle=True,
                        load_sjs=True,
                        load_ends=False,
                        chrom_filter=chrom_cur,
                    )
                    for d in digests
                ]
                if has_lazy
                else [d for d in digests if isinstance(d, SampleBamDigest)]
            )

            for gid in chrom_gids:
                gloc = gtf.genes[gid]
                grow = coh_by_gene.loc[gid]
                sys_jcc = float(grow.get("systematic_jcc", np.nan))
                if math.isnan(sys_jcc):
                    sys_jcc = float(grow.get("weighted_jcc_locus", np.nan))
                med_opt = float(
                    grow.get("weighted_jcc_opt", grow.get("median_jcc_opt", np.nan))
                )
                raw_nov = grow.get(
                    "weighted_novel_sj_frac", grow.get("median_novel_sj_frac", 0.0)
                )
                nov_frac = 0.0 if pd.isna(raw_nov) else float(raw_nov)
                coh_status = str(grow.get("cohort_status", "PASS"))
                is_cond_spec = coh_status == "CONDITION_SPECIFIC_FLAG"

                has_novel_tx = any(
                    "novel" in str(t.extra_attrs.get("cleaner_origin", ""))
                    for t in gloc.transcripts
                )
                has_readthrough = any("readthrough_transcript" in t.tags for t in gloc.transcripts)

                needs_attention = (
                    (not math.isnan(sys_jcc) and sys_jcc >= jcc_trigger_threshold)
                    or (nov_frac >= novel_sj_rescue_frac)
                    or coh_status in ("CONSTITUTIVE_FAIL", "CONSTITUTIVE_WARN")
                    or (defuse_readthrough and has_readthrough)
                    or has_novel_tx
                )
                if not needs_attention:
                    continue

                base_jcc, base_nov = evaluate_local_locus_jcc(
                    gloc, fa, active_digests, bias_models
                )
                working_txs = list(gloc.transcripts)
                applied_ops: List[str] = []

                # --- Operator A: Readthrough Chimera De-Fusion ---
                if defuse_readthrough and len(working_txs) > 1:
                    non_rt = [
                        t for t in working_txs if "readthrough_transcript" not in t.tags
                    ]
                    if 0 < len(non_rt) < len(working_txs):
                        working_txs = non_rt
                        applied_ops.append("defuse_readthrough")

                # --- Operator B (Step 1): PELT Changepoint + PAS-Snapped Terminal Exon Trimming ---
                # Run BEFORE sibling harmonization & ghost pruning so overextended siblings are first
                # trimmed to their true cleavage cliff, allowing truncated active siblings to inherit
                # the verified 3'-UTR boundary before any ghost sibling is removed!
                cpas_anchors = (
                    [p.anchor_pos for p in peak_catalog.cpas_by_gene.get(gid, [])]
                    if peak_catalog is not None
                    else []
                )
                tss_anchors = (
                    [p.anchor_pos for p in peak_catalog.tss_by_gene.get(gid, [])]
                    if peak_catalog is not None
                    else []
                )

                g_span_s = min(t.start for t in working_txs)
                g_span_e = max(t.end for t in working_txs)
                sum_cov = np.zeros(g_span_e - g_span_s + 1, dtype=np.float64)
                for dig in active_digests:
                    sum_cov += dig.dense_coverage_1b(gloc.chrom, gloc.strand, g_span_s, g_span_e)

                trimmed_list: List[TranscriptModel] = []
                did_pelt_trim = False
                for tx in working_txs:
                    ex3 = tx.exons[-1] if tx.strand == "+" else tx.exons[0]
                    sub3 = sum_cov[ex3[0] - g_span_s : ex3[1] - g_span_s + 1]
                    new_3p = find_terminal_changepoint_1b(
                        sub3,
                        ex3[0],
                        ex3[1],
                        tx.strand,
                        end_kind="3p",
                        fasta=fa,
                        chrom=tx.chrom,
                        called_peaks=cpas_anchors,
                        min_tail_trim_bp=min_tail_trim_bp,
                        min_step_drop_ratio=min_step_drop_ratio,
                        pelt_penalty=pelt_penalty,
                    )
                    if new_3p is not None and tx.cds_genomic_range is not None:
                        if tx.strand == "+" and new_3p < tx.cds_genomic_range[1]:
                            new_3p = None
                        elif tx.strand == "-" and new_3p > tx.cds_genomic_range[0]:
                            new_3p = None

                    new_5p = None
                    if "MANE_Select" not in tx.tags:
                        ex5 = tx.exons[0] if tx.strand == "+" else tx.exons[-1]
                        sub5 = sum_cov[ex5[0] - g_span_s : ex5[1] - g_span_s + 1]
                        new_5p = find_terminal_changepoint_1b(
                            sub5,
                            ex5[0],
                            ex5[1],
                            tx.strand,
                            end_kind="5p",
                            fasta=fa,
                            chrom=tx.chrom,
                            called_peaks=tss_anchors,
                            min_tail_trim_bp=min_tail_trim_bp,
                            min_step_drop_ratio=min_step_drop_ratio,
                            pelt_penalty=pelt_penalty * 1.25,
                        )
                        if new_5p is not None and tx.cds_genomic_range is not None:
                            if tx.strand == "+" and new_5p > tx.cds_genomic_range[0]:
                                new_5p = None
                            elif tx.strand == "-" and new_5p < tx.cds_genomic_range[1]:
                                new_5p = None

                    if new_3p is not None or new_5p is not None:
                        tx = tx.with_updated_ends(
                            new_five_prime=new_5p,
                            new_three_prime=new_3p,
                            extra_updates={"jcc_pelt_trimmed": "true"},
                        )
                        did_pelt_trim = True
                    trimmed_list.append(tx)

                if did_pelt_trim:
                    working_txs = trimmed_list
                    applied_ops.append("pelt_terminal_changepoint_trim")

                # --- Operator C (Step 2): Sibling Terminal-Exon Harmonization ---
                quant_gap = (
                    (sys_jcc - med_opt)
                    if (not math.isnan(sys_jcc) and not math.isnan(med_opt))
                    else 0.0
                )
                if len(working_txs) > 1 and quant_gap >= quant_gap_threshold:
                    by_last_acc: Dict[int, List[int]] = collections.defaultdict(list)
                    for idx_t, tx in enumerate(working_txs):
                        acc = tx.last_splice_acceptor
                        if acc is not None:
                            by_last_acc[acc].append(idx_t)

                    did_harmonize = False
                    for acc, idxs in by_last_acc.items():
                        if len(idxs) < 2:
                            continue
                        if gloc.strand == "+":
                            distal_3p = max(working_txs[i].three_prime_coord for i in idxs)
                            for i in idxs:
                                cur_3p = working_txs[i].three_prime_coord
                                if distal_3p - cur_3p >= 150:
                                    tail_cov = sum_cov[
                                        max(0, cur_3p - g_span_s) : min(len(sum_cov), distal_3p - g_span_s + 1)
                                    ]
                                    if len(tail_cov) > 0 and float(np.mean(tail_cov)) >= 2.0:
                                        working_txs[i] = working_txs[i].with_updated_ends(
                                            new_three_prime=distal_3p,
                                            extra_updates={"jcc_utr_harmonized": "3p"},
                                        )
                                        did_harmonize = True
                        else:
                            distal_3p = min(working_txs[i].three_prime_coord for i in idxs)
                            for i in idxs:
                                cur_3p = working_txs[i].three_prime_coord
                                if cur_3p - distal_3p >= 150:
                                    tail_cov = sum_cov[
                                        max(0, distal_3p - g_span_s) : min(len(sum_cov), cur_3p - g_span_s + 1)
                                    ]
                                    if len(tail_cov) > 0 and float(np.mean(tail_cov)) >= 2.0:
                                        working_txs[i] = working_txs[i].with_updated_ends(
                                            new_three_prime=distal_3p,
                                            extra_updates={"jcc_utr_harmonized": "3p"},
                                        )
                                        did_harmonize = True
                    if did_harmonize:
                        applied_ops.append("harmonize_sibling_3utr")

                # --- Operator D (Step 3): Ghost & Parasitic Novel/RI Isoform Elimination ---
                if len(working_txs) > 1 and not math.isnan(sys_jcc) and sys_jcc >= jcc_trigger_threshold:
                    ghost_introns: Set[Tuple[int, int]] = set()
                    for intr in {it for t in working_txs for it in t.introns}:
                        cond_map = junc_cond_z.get((gid, intr[0], intr[1]), {})
                        if not cond_map:
                            continue
                        cond_meds = [float(np.median(zs)) for zs in cond_map.values() if zs]
                        if cond_meds and max(cond_meds) <= ghost_junc_z_cutoff:
                            ghost_introns.add(intr)

                    if ghost_introns and not is_cond_spec:
                        filtered_ghost = [
                            t
                            for t in working_txs
                            if (
                                "MANE_Select" in t.tags
                                or not any(intr in ghost_introns for intr in t.introns)
                            )
                        ]
                        if 0 < len(filtered_ghost) < len(working_txs):
                            working_txs = filtered_ghost
                            applied_ops.append("prune_ghost_junction_isoform")

                    if len(working_txs) > 1:
                        spliced_sibs = [t for t in working_txs if t.is_multi_exon]
                        if spliced_sibs:
                            no_parasitic_set = [
                                t
                                for t in working_txs
                                if t.is_multi_exon or ("MANE_Select" in t.tags) or (t.cds_length > 0)
                            ]
                            if 0 < len(no_parasitic_set) < len(working_txs):
                                cand_g = GeneLocus(
                                    gene_id=gid,
                                    chrom=gloc.chrom,
                                    strand=gloc.strand,
                                    transcripts=no_parasitic_set,
                                    gene_name=gloc.gene_name,
                                    gene_biotype=gloc.gene_biotype,
                                )
                                c_jcc, _ = evaluate_local_locus_jcc(cand_g, fa, active_digests, bias_models)
                                if c_jcc + 0.03 < base_jcc:
                                    working_txs = no_parasitic_set
                                    applied_ops.append("prune_parasitic_unspliced_isoform")

                # --- Operator E: Targeted Missing-Junction Rescue from catalog_gtf ---
                if (
                    rescue_missing_catalog_sjs
                    and catalog_gtf is not None
                    and (nov_frac >= novel_sj_rescue_frac or (not math.isnan(med_opt) and med_opt >= 0.35))
                ):
                    existing_introns = {intr for t in working_txs for intr in t.introns}
                    obs_novel_introns: List[Tuple[int, int, float]] = []
                    agg_novel: Dict[Tuple[int, int], float] = collections.defaultdict(float)
                    reg_s = max(1, gloc.start - 5000)
                    reg_e = gloc.end + 5000
                    for dig in active_digests:
                        for js1, je1, u_c, _ in dig.iter_sjs_in_region(
                            gloc.chrom, gloc.strand, reg_s, reg_e
                        ):
                            if (js1, je1) not in existing_introns and u_c >= 3.0:
                                agg_novel[(js1, je1)] += u_c
                    obs_novel_introns = [
                        (js1, je1, cnt)
                        for (js1, je1), cnt in sorted(
                            agg_novel.items(), key=lambda kv: kv[1], reverse=True
                        )
                        if cnt >= 5.0
                    ]

                    rescued_any = False
                    for js1, je1, _ in obs_novel_introns[:3]:
                        cands_cat = cat_txs_by_intron.get((gloc.chrom, gloc.strand, js1, je1), [])
                        # Require every intron of the catalog candidate to have observed spliced reads!
                        valid_cat = []
                        for ct in cands_cat:
                            if all(
                                any(
                                    d.get_sj(ct.chrom, i_s, i_e, ct.strand)[0] >= 2.0
                                    for d in active_digests
                                )
                                for i_s, i_e in ct.introns
                            ):
                                valid_cat.append(ct)
                        if valid_cat:
                            best_ct = max(valid_cat, key=lambda t: t.canonical_priority_key())
                            if best_ct.struct_hash not in {t.struct_hash for t in working_txs}:
                                rtid = best_ct.transcript_id
                                if rtid in used_tx_ids:
                                    k_i = 2
                                    while f"{rtid}_resc{k_i}" in used_tx_ids:
                                        k_i += 1
                                    rtid = f"{rtid}_resc{k_i}"
                                used_tx_ids.add(rtid)
                                resc_tx = best_ct.with_updated_ends(
                                    new_id=rtid,
                                    extra_updates={"cleaner_origin": "jcc_catalog_rescued"},
                                )
                                resc_tx.gene_id = gid
                                working_txs.append(resc_tx)
                                existing_introns.update(resc_tx.introns)
                                rescued_any = True
                    if rescued_any:
                        applied_ops.append("rescue_missing_catalog_isoform")

                if not applied_ops:
                    continue

                # Deduplicate structures after edits
                seen_h: Set[int] = set()
                dedup_txs: List[TranscriptModel] = []
                for t in working_txs:
                    h = t.struct_hash
                    if h not in seen_h:
                        seen_h.add(h)
                        dedup_txs.append(t)

                cand_locus = GeneLocus(
                    gene_id=gid,
                    chrom=gloc.chrom,
                    strand=gloc.strand,
                    transcripts=dedup_txs,
                    gene_name=gloc.gene_name,
                    gene_biotype=gloc.gene_biotype,
                )
                after_jcc, after_nov = evaluate_local_locus_jcc(
                    cand_locus, fa, active_digests, bias_models
                )

                # Monotonic "Do-No-Harm" JCC checkpoint
                improved = (
                    (after_jcc <= base_jcc + 0.005)
                    and (after_nov <= base_nov + 0.01)
                    and ((after_jcc < base_jcc - 0.005) or (after_nov < base_nov - 0.01) or ("defuse_readthrough" in applied_ops))
                )
                if not require_monotonic_jcc or improved or base_jcc == 0.0:
                    gtf.genes[gid] = cand_locus
                    audit_rows.append(
                        {
                            "gene_id": gid,
                            "operators": ",".join(applied_ops),
                            "decision": "accepted",
                            "local_jcc_before": base_jcc,
                            "local_jcc_after": after_jcc,
                            "local_novel_sj_before": base_nov,
                            "local_novel_sj_after": after_nov,
                            "n_tx_before": len(gloc.transcripts),
                            "n_tx_after": len(dedup_txs),
                        }
                    )
                else:
                    audit_rows.append(
                        {
                            "gene_id": gid,
                            "operators": ",".join(applied_ops),
                            "decision": "reverted_no_jcc_gain",
                            "local_jcc_before": base_jcc,
                            "local_jcc_after": after_jcc,
                            "local_novel_sj_before": base_nov,
                            "local_novel_sj_after": after_nov,
                            "n_tx_before": len(gloc.transcripts),
                            "n_tx_after": len(gloc.transcripts),
                        }
                    )
            del active_digests
    finally:
        fa.close()

    return gtf, pd.DataFrame(audit_rows)
