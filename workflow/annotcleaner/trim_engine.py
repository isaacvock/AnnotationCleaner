"""Multi-modal, statistically power-gated terminal UTR/TSS trimmer for fixed-isoform (MANE-Select) references.

Guarantees strict 1-to-1 gene, transcript, splice-chain, and CDS preservation:
every input transcript is emitted with identical IDs, introns, and coding coordinates,
adjusting terminal 3' (and optionally orthogonal-evidence 5') boundaries inward only
when sequencing depth and cross-condition boundary evidence are unambiguous.
"""

from __future__ import annotations

import collections
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
import pyfaidx

from .bam_digest import DigestInput, LazyBamDigest, SampleBamDigest, open_digest
from .end_attribution import _peak_is_tandem_compatible, _short_read_sustains_distal_3utr
from .end_caller import CANONICAL_CPA_MOTIFS, CalledEndPeak, EndPeakCatalog
from .gtf_graph import GeneLocus, TranscriptModel, TranscriptomeGTF
from .intronic_eb import evaluate_cohort_intronic_background
from .jcc_surgery import RC_TABLE, find_terminal_changepoint_1b

ALLOWED_TRIM_ENDS = ("auto", "3p_only", "both")


def _snap_3p_to_pas_hexamer(
    raw_coord_1b: int,
    exon_start_1b: int,
    exon_end_1b: int,
    strand: str,
    fasta: Optional[pyfaidx.Fasta],
    chrom: str,
    min_retained_bp: int = 35,
) -> Tuple[int, str]:
    """Snap an approximate 3' cleavage coordinate within +-45 bp to a canonical AATAAA/ATTAAA cleavage site."""
    if fasta is None or not chrom:
        return raw_coord_1b, ""
    fa_c = (
        chrom
        if chrom in fasta
        else (chrom[3:] if chrom.startswith("chr") else f"chr{chrom}")
    )
    if fa_c not in fasta:
        return raw_coord_1b, ""

    c_len = len(fasta[fa_c])
    if strand == "+":
        w_lo = max(exon_start_1b + min_retained_bp, raw_coord_1b - 45)
        w_hi = min(exon_end_1b, min(c_len, raw_coord_1b + 45))
        if w_hi > w_lo + 10:
            sub_start_0 = max(0, w_lo - 36)
            sub = str(fasta[fa_c][sub_start_0:w_hi]).upper()
            for motif in CANONICAL_CPA_MOTIFS:
                pos_m = sub.rfind(motif)
                if pos_m >= 0:
                    cleav_1b = (sub_start_0 + 1) + pos_m + 22
                    if (
                        abs(cleav_1b - raw_coord_1b) <= 45
                        and exon_start_1b + min_retained_bp - 1 <= cleav_1b <= exon_end_1b
                    ):
                        return cleav_1b, motif
    else:
        w_lo = max(exon_start_1b, raw_coord_1b - 45)
        w_hi = min(exon_end_1b - min_retained_bp, min(c_len, raw_coord_1b + 45))
        if w_hi > w_lo + 10:
            sub_end_0 = min(c_len, w_hi + 35)
            sub_raw = str(fasta[fa_c][w_lo - 1 : sub_end_0]).upper()
            sub_rc = sub_raw.translate(RC_TABLE)[::-1]
            for motif in CANONICAL_CPA_MOTIFS:
                pos_m = sub_rc.rfind(motif)
                if pos_m >= 0:
                    cleav_1b = sub_end_0 - (pos_m + 22)
                    if (
                        abs(cleav_1b - raw_coord_1b) <= 45
                        and exon_start_1b <= cleav_1b <= exon_end_1b - min_retained_bp + 1
                    ):
                        return cleav_1b, motif
    return raw_coord_1b, ""


def _detect_local_pas_motif(
    coord_1b: int,
    strand: str,
    fasta: Optional[pyfaidx.Fasta],
    chrom: str,
) -> str:
    """Check whether a canonical AATAAA/ATTAAA hexamer sits 10..40 nt upstream of `coord_1b`."""
    if fasta is None or not chrom:
        return ""
    fa_c = (
        chrom
        if chrom in fasta
        else (chrom[3:] if chrom.startswith("chr") else f"chr{chrom}")
    )
    if fa_c not in fasta:
        return ""
    c_len = len(fasta[fa_c])
    if strand == "+":
        s0 = max(0, coord_1b - 42)
        e0 = min(c_len, max(s0, coord_1b - 8))
        win = str(fasta[fa_c][s0:e0]).upper()
    else:
        s0 = max(0, min(c_len, coord_1b + 7))
        e0 = min(c_len, coord_1b + 41)
        win = str(fasta[fa_c][s0:e0]).upper().translate(RC_TABLE)[::-1]
    for motif in CANONICAL_CPA_MOTIFS:
        if motif in win:
            return motif
    return ""


def _proximal_body_depth(oriented_cov: np.ndarray, min_trim_bp: int) -> float:
    """Estimate robust proximal exon body coverage depth without dilution from an unexpressed distal tail."""
    n = len(oriented_cov)
    if n == 0:
        return 0.0
    anchor_w = min(n, 250)
    d_anchor = float(np.mean(oriented_cov[:anchor_w]))
    usable = max(anchor_w, n - max(0, min_trim_bp))
    if usable < 100:
        return d_anchor
    csum = np.concatenate(([0.0], np.cumsum(oriented_cov[:usable], dtype=np.float64)))
    win = 100
    best_100 = float(np.max((csum[win:] - csum[:-win]) / float(win)))
    return max(d_anchor, best_100)


def _clamp_boundary(
    cand: int,
    cur_end: int,
    inner_bound: int,
    is_high_distal: bool,
    allow_extension: bool,
) -> int:
    if is_high_distal:
        lo = inner_bound
        hi = cand if allow_extension else min(cur_end, cand)
        return max(lo, hi)
    lo = cand if allow_extension else max(cur_end, cand)
    hi = inner_bound
    return min(hi, lo)


def _inward_shift(cand: int, cur_end: int, is_high_distal: bool) -> int:
    """Positive values indicate inward trimming; negative values indicate outward extension."""
    return (cur_end - cand) if is_high_distal else (cand - cur_end)


def _evaluate_modality_condition_end(
    cov_1b: np.ndarray,
    ex_s: int,
    ex_e: int,
    strand: str,
    end_kind: str,
    is_high_distal: bool,
    cur_end: int,
    inner_bound: int,
    req_prox_depth: float,
    bg_depth: float,
    coverage_floor: float,
    min_retained_terminal_bp: int,
    eff_min_tail_bp: int,
    min_distal_usage: float,
    min_step_drop_ratio: float,
    eff_pelt_penalty: float,
    fasta: Optional[pyfaidx.Fasta],
    chrom: str,
) -> Tuple[int, str, float, float]:
    """Determine one powered condition's distal boundary `(coord_1b, tier, body_depth, tail_depth)`."""
    width = ex_e - ex_s + 1
    oriented = cov_1b if is_high_distal else cov_1b[::-1]
    prox_d = _proximal_body_depth(oriented, eff_min_tail_bp)

    # 1. Tier-2 quasi-Poisson PELT step-down changepoint + PAS hexamer snapping
    cp_1b = find_terminal_changepoint_1b(
        cov_1b,
        ex_s,
        ex_e,
        strand=strand,
        end_kind=end_kind,
        fasta=fasta,
        chrom=chrom,
        called_peaks=(),
        min_body_bp=max(35, min_retained_terminal_bp),
        min_tail_trim_bp=eff_min_tail_bp,
        min_step_drop_ratio=min_step_drop_ratio,
        pelt_penalty=eff_pelt_penalty,
    )
    floor_depth = max(1.0, coverage_floor * bg_depth)

    if cp_1b is not None:
        k_keep = (cp_1b - ex_s + 1) if is_high_distal else (ex_e - cp_1b + 1)
        if min_retained_terminal_bp <= k_keep <= width - eff_min_tail_bp:
            body_m = float(np.mean(oriented[:k_keep]))
            tail_m = float(np.mean(oriented[k_keep:]))
            # Protect genuine distal tandem APA isoforms expressed at >= min_distal_usage of proximal body
            sustains_distal_apa = (
                tail_m >= min_distal_usage * max(1.0, body_m) and tail_m >= floor_depth
            )
            if not sustains_distal_apa and body_m >= 0.5 * req_prox_depth:
                clamped = _clamp_boundary(
                    cp_1b, cur_end, inner_bound, is_high_distal, allow_extension=False
                )
                return clamped, "tier2_pelt_pas", body_m, tail_m
            if sustains_distal_apa:
                return cur_end, "full_length_supported", body_m, tail_m

    # 2. Tier-3 power-gated intronic-background / dead-tail fallback (e.g. short proximal UTR or smooth taper into 0 tail)
    bin_w = 10
    n_b = width // bin_w
    if n_b >= max(4, (min_retained_terminal_bp + eff_min_tail_bp) // bin_w):
        binned = np.mean(oriented[: n_b * bin_w].reshape(n_b, bin_w), axis=1)
        sup_thresh = max(floor_depth, 0.05 * prox_d)
        sup_idxs = np.flatnonzero(binned >= sup_thresh)
        if len(sup_idxs) > 0:
            last_b = int(sup_idxs[-1])
            approx_keep = min(width, (last_b + 1) * bin_w)
            # Refine within +-bin_w to sharpest 1-bp drop
            lo_k = max(min_retained_terminal_bp, approx_keep - bin_w)
            hi_k = min(width, approx_keep + bin_w)
            best_k = approx_keep
            if hi_k > lo_k and hi_k < width:
                best_drop = -1.0
                for k_c in range(lo_k, hi_k + 1):
                    lm = float(np.mean(oriented[max(0, k_c - 20) : k_c]))
                    rm = float(np.mean(oriented[k_c : min(width, k_c + 20)]))
                    if lm - rm > best_drop:
                        best_drop = lm - rm
                        best_k = k_c
            tail_len = width - best_k
            if tail_len >= eff_min_tail_bp and best_k >= min_retained_terminal_bp:
                body_m = float(np.mean(oriented[:best_k]))
                tail_m = float(np.mean(oriented[best_k:]))
                if tail_m < floor_depth and tail_m < min_distal_usage * max(1.0, body_m) and body_m >= 0.5 * req_prox_depth:
                    raw_1b = (ex_s + best_k - 1) if is_high_distal else (ex_e - best_k + 1)
                    if end_kind == "3p":
                        raw_1b, _ = _snap_3p_to_pas_hexamer(
                            raw_1b,
                            ex_s,
                            ex_e,
                            strand=strand,
                            fasta=fasta,
                            chrom=chrom,
                            min_retained_bp=min_retained_terminal_bp,
                        )
                    clamped = _clamp_boundary(
                        raw_1b, cur_end, inner_bound, is_high_distal, allow_extension=False
                    )
                    return clamped, "tier3_intronic_eb", body_m, tail_m

    full_m = float(np.mean(oriented))
    return cur_end, "full_length_supported", prox_d, full_m


def trim_reference_transcriptome(
    gtf: TranscriptomeGTF,
    fasta_path: str | Path,
    sample_conditions: Dict[str, str],
    short_digests: Sequence[DigestInput] = (),
    long_digests: Sequence[DigestInput] = (),
    peak_catalog: Optional[EndPeakCatalog] = None,
    end_5p_sample_ids: Sequence[str] = (),
    end_3p_sample_ids: Sequence[str] = (),
    long_rna_sample_ids: Sequence[str] = (),
    ends: str = "auto",
    allow_extension: bool = False,
    min_end_seq_reads: int = 25,
    min_lr_end_reads: int = 10,
    min_proximal_sr_depth: float = 20.0,
    min_proximal_lr_depth: float = 10.0,
    min_trim_bp: int = 75,
    min_peak_trim_bp: int = 25,
    min_retained_terminal_bp: int = 35,
    min_distal_peak_usage: float = 0.15,
    min_step_drop_ratio: float = 4.0,
    pelt_penalty: float = 12.0,
    short_read_utr_guard: bool = True,
    short_read_utr_guard_ratio: float = 0.35,
    exon_bin_size_bp: int = 100,
    intron_bin_size_bp: int = 300,
    fdr: float = 0.05,
    coverage_floor: float = 2.0,
    intronic_mad_factor: float = 1.5,
) -> Tuple[TranscriptomeGTF, pd.DataFrame]:
    """Trim terminal coordinates of `gtf` where high-power multi-modal evidence supports an inward boundary.

    Preserves 100% of input genes, transcript IDs, splice junctions, and CDS coordinates.
    """
    ends_mode = (ends or "auto").strip().lower()
    if ends_mode not in ALLOWED_TRIM_ENDS:
        raise ValueError(f"Unsupported terminal_trimming.ends '{ends}' (expected one of {ALLOWED_TRIM_ENDS})")

    # Compute Empirical Bayes per-(sample, gene) intronic background rates when short-read RNA-seq is supplied
    intronic_rpk_post: Dict[Tuple[str, str], float] = {}
    if short_digests and gtf.n_genes > 0:
        eb_res = evaluate_cohort_intronic_background(
            gtf=gtf,
            digests=short_digests,
            sample_conditions=sample_conditions,
            exon_bin_size_bp=exon_bin_size_bp,
            intron_bin_size_bp=intron_bin_size_bp,
            fdr=fdr,
            coverage_floor=coverage_floor,
            intronic_mad_factor=intronic_mad_factor,
            build_bins_df=False,
        )
        intronic_rpk_post = eb_res.intronic_rpk_post
        del eb_res

    end5_sid_set = set(end_5p_sample_ids)
    end3_sid_set = set(end_3p_sample_ids)
    lr_sid_set = set(long_rna_sample_ids)

    sr_has_lazy = any(isinstance(d, LazyBamDigest) for d in short_digests)
    lr_has_lazy = any(isinstance(d, LazyBamDigest) for d in long_digests)

    gids_by_chrom: Dict[str, List[str]] = collections.defaultdict(list)
    for gid, gloc in gtf.genes.items():
        gids_by_chrom[gloc.chrom].append(gid)

    new_genes: Dict[str, GeneLocus] = {}
    audit_rows: List[Dict[str, object]] = []

    fa = (
        pyfaidx.Fasta(str(fasta_path), as_raw=True, sequence_always_upper=True)
        if (fasta_path and Path(fasta_path).exists())
        else None
    )

    try:
        for chrom_cur in gtf.chrom_order:
            chrom_gids = gids_by_chrom.get(chrom_cur)
            if not chrom_gids:
                continue

            active_sr: List[SampleBamDigest] = (
                [
                    open_digest(
                        d,
                        load_rle=True,
                        load_sjs=False,
                        load_ends=False,
                        chrom_filter=chrom_cur,
                    )
                    for d in short_digests
                ]
                if sr_has_lazy
                else [d for d in short_digests if isinstance(d, SampleBamDigest)]
            )
            active_lr: List[SampleBamDigest] = (
                [
                    open_digest(
                        d,
                        load_rle=True,
                        load_sjs=False,
                        load_ends=False,
                        chrom_filter=chrom_cur,
                    )
                    for d in long_digests
                ]
                if lr_has_lazy
                else [d for d in long_digests if isinstance(d, SampleBamDigest)]
            )

            sr_by_cond: Dict[str, List[SampleBamDigest]] = collections.defaultdict(list)
            for d in active_sr:
                sr_by_cond[sample_conditions.get(d.sample_id, "cohort")].append(d)

            lr_by_cond: Dict[str, List[SampleBamDigest]] = collections.defaultdict(list)
            for d in active_lr:
                lr_by_cond[sample_conditions.get(d.sample_id, "cohort")].append(d)

            mean_sr_rlen = (
                float(np.mean([max(50.0, float(d.mean_read_length)) for d in active_sr]))
                if active_sr
                else 150.0
            )

            for gid in chrom_gids:
                gloc = gtf.genes[gid]
                cpas_peaks = (
                    peak_catalog.cpas_by_gene.get(gid, [])
                    if peak_catalog is not None
                    else []
                )
                tss_peaks = (
                    peak_catalog.tss_by_gene.get(gid, [])
                    if peak_catalog is not None
                    else []
                )

                updated_txs: List[TranscriptModel] = []
                for tx in gloc.transcripts:
                    orig_5p = tx.five_prime_coord
                    orig_3p = tx.three_prime_coord

                    # --- Evaluate 3' End (always active) ---
                    new_3p, tier_3p, status_3p, prox_d3, tail_d3, motif_3p = _evaluate_single_terminal_end(
                        tx=tx,
                        gid=gid,
                        end_kind="3p",
                        allow_coverage_tiers=True,
                        allow_extension=allow_extension,
                        peaks=cpas_peaks,
                        end_seq_sids=end3_sid_set,
                        lr_sids=lr_sid_set,
                        sample_conditions=sample_conditions,
                        active_sr=active_sr,
                        active_lr=active_lr,
                        sr_by_cond=sr_by_cond,
                        lr_by_cond=lr_by_cond,
                        intronic_rpk_post=intronic_rpk_post,
                        mean_sr_rlen=mean_sr_rlen,
                        min_end_seq_reads=min_end_seq_reads,
                        min_lr_end_reads=min_lr_end_reads,
                        min_proximal_sr_depth=min_proximal_sr_depth,
                        min_proximal_lr_depth=min_proximal_lr_depth,
                        min_trim_bp=min_trim_bp,
                        min_peak_trim_bp=min_peak_trim_bp,
                        min_retained_terminal_bp=min_retained_terminal_bp,
                        min_distal_peak_usage=min_distal_peak_usage,
                        min_step_drop_ratio=min_step_drop_ratio,
                        pelt_penalty=pelt_penalty,
                        short_read_utr_guard=short_read_utr_guard,
                        short_read_utr_guard_ratio=short_read_utr_guard_ratio,
                        coverage_floor=coverage_floor,
                        fasta=fa,
                    )

                    working_tx = tx
                    extra_up: Dict[str, str] = {}
                    shift_3p = (orig_3p - new_3p) if tx.strand == "+" else (new_3p - orig_3p)
                    if new_3p != orig_3p:
                        extra_up["trim_3p_tier"] = tier_3p
                        if motif_3p:
                            extra_up["trim_3p_pas_motif"] = motif_3p
                        working_tx = working_tx.with_updated_ends(
                            new_three_prime=new_3p,
                            extra_updates=extra_up,
                        )

                    # --- Evaluate 5' End ---
                    # Under `ends: auto`, only evaluate 5' when orthogonal Tier-1 TSS peaks exist (no coverage-only 5' trim)
                    if ends_mode == "3p_only":
                        new_5p, tier_5p, status_5p, prox_d5, tail_d5 = (
                            orig_5p,
                            "disabled",
                            "disabled_3p_only",
                            0.0,
                            0.0,
                        )
                    elif ends_mode == "auto" and not tss_peaks:
                        new_5p, tier_5p, status_5p, prox_d5, tail_d5 = (
                            orig_5p,
                            "none",
                            "untouched_no_orthogonal_5p_evidence",
                            0.0,
                            0.0,
                        )
                    else:
                        new_5p, tier_5p, status_5p, prox_d5, tail_d5, _ = _evaluate_single_terminal_end(
                            tx=working_tx,
                            gid=gid,
                            end_kind="5p",
                            allow_coverage_tiers=(ends_mode == "both"),
                            allow_extension=allow_extension,
                            peaks=tss_peaks,
                            end_seq_sids=end5_sid_set,
                            lr_sids=lr_sid_set,
                            sample_conditions=sample_conditions,
                            active_sr=active_sr,
                            active_lr=active_lr,
                            sr_by_cond=sr_by_cond,
                            lr_by_cond=lr_by_cond,
                            intronic_rpk_post=intronic_rpk_post,
                            mean_sr_rlen=mean_sr_rlen,
                            min_end_seq_reads=min_end_seq_reads,
                            min_lr_end_reads=min_lr_end_reads,
                            min_proximal_sr_depth=min_proximal_sr_depth,
                            min_proximal_lr_depth=min_proximal_lr_depth,
                            min_trim_bp=min_trim_bp,
                            min_peak_trim_bp=min_peak_trim_bp,
                            min_retained_terminal_bp=min_retained_terminal_bp,
                            min_distal_peak_usage=min_distal_peak_usage,
                            min_step_drop_ratio=min_step_drop_ratio,
                            pelt_penalty=pelt_penalty,
                            short_read_utr_guard=False,
                            short_read_utr_guard_ratio=short_read_utr_guard_ratio,
                            coverage_floor=coverage_floor,
                            fasta=fa,
                        )

                    shift_5p = (new_5p - orig_5p) if tx.strand == "+" else (orig_5p - new_5p)
                    if new_5p != orig_5p:
                        working_tx = working_tx.with_updated_ends(
                            new_five_prime=new_5p,
                            extra_updates={"trim_5p_tier": tier_5p},
                        )

                    if new_3p != orig_3p or new_5p != orig_5p:
                        parts_tag = []
                        if new_5p != orig_5p:
                            parts_tag.append(f"5p:{shift_5p}")
                        if new_3p != orig_3p:
                            parts_tag.append(f"3p:{shift_3p}")
                        working_tx = working_tx.with_updated_ends(
                            extra_updates={"cleaner_trimmed": ",".join(parts_tag)},
                        )
                        overall_action = "trimmed"
                    else:
                        overall_action = "untouched"

                    # Safety assertion: CDS length & intron chain MUST remain 100% invariant!
                    if tx.cds_length > 0 and working_tx.cds_length != tx.cds_length:
                        working_tx = tx
                        new_5p, new_3p = orig_5p, orig_3p
                        shift_5p, shift_3p = 0, 0
                        overall_action = "untouched"
                        status_3p = "untouched_cds_protected"

                    updated_txs.append(working_tx)
                    audit_rows.append(
                        {
                            "gene_id": gid,
                            "gene_name": gloc.gene_name or tx.gene_name,
                            "transcript_id": tx.transcript_id,
                            "chrom": tx.chrom,
                            "strand": tx.strand,
                            "action": overall_action,
                            "orig_5p": orig_5p,
                            "new_5p": new_5p,
                            "trim_5p_bp": shift_5p,
                            "status_5p": status_5p,
                            "tier_5p": tier_5p,
                            "proximal_depth_5p": round(prox_d5, 2),
                            "distal_tail_depth_5p": round(tail_d5, 2),
                            "orig_3p": orig_3p,
                            "new_3p": new_3p,
                            "trim_3p_bp": shift_3p,
                            "status_3p": status_3p,
                            "tier_3p": tier_3p,
                            "proximal_depth_3p": round(prox_d3, 2),
                            "distal_tail_depth_3p": round(tail_d3, 2),
                            "pas_motif_3p": motif_3p,
                        }
                    )

                new_genes[gid] = GeneLocus(
                    gene_id=gloc.gene_id,
                    chrom=gloc.chrom,
                    strand=gloc.strand,
                    transcripts=updated_txs,
                    gene_name=gloc.gene_name,
                    gene_biotype=gloc.gene_biotype,
                )

            del active_sr, active_lr

        # Preserve any unvisited chromosome entries verbatim (strict 1-to-1 gene invariance)
        for gid, gloc in gtf.genes.items():
            if gid not in new_genes:
                new_genes[gid] = gloc
    finally:
        if fa is not None:
            fa.close()

    # Preserve exact input gene key ordering
    ordered_genes = {gid: new_genes[gid] for gid in gtf.genes}
    return (
        TranscriptomeGTF(genes=ordered_genes, chrom_order=list(gtf.chrom_order)),
        pd.DataFrame(audit_rows),
    )


def _evaluate_single_terminal_end(
    tx: TranscriptModel,
    gid: str,
    end_kind: str,  # '3p' or '5p'
    allow_coverage_tiers: bool,
    allow_extension: bool,
    peaks: Sequence[CalledEndPeak],
    end_seq_sids: Set[str],
    lr_sids: Set[str],
    sample_conditions: Dict[str, str],
    active_sr: Sequence[SampleBamDigest],
    active_lr: Sequence[SampleBamDigest],
    sr_by_cond: Dict[str, List[SampleBamDigest]],
    lr_by_cond: Dict[str, List[SampleBamDigest]],
    intronic_rpk_post: Dict[Tuple[str, str], float],
    mean_sr_rlen: float,
    min_end_seq_reads: int,
    min_lr_end_reads: int,
    min_proximal_sr_depth: float,
    min_proximal_lr_depth: float,
    min_trim_bp: int,
    min_peak_trim_bp: int,
    min_retained_terminal_bp: int,
    min_distal_peak_usage: float,
    min_step_drop_ratio: float,
    pelt_penalty: float,
    short_read_utr_guard: bool,
    short_read_utr_guard_ratio: float,
    coverage_floor: float,
    fasta: Optional[pyfaidx.Fasta],
) -> Tuple[int, str, str, float, float, str]:
    """Evaluate one terminal end (`3p` or `5p`) of `tx`.

    Returns `(new_coord_1b, tier_label, status_reason, max_prox_depth, distal_tail_depth, pas_motif)`.
    """
    is_3p = end_kind == "3p"
    cur_end = tx.three_prime_coord if is_3p else tx.five_prime_coord
    is_high_distal = (tx.strand == "+" and is_3p) or (tx.strand == "-" and not is_3p)

    term_ex = (
        (tx.exons[-1] if tx.strand == "+" else tx.exons[0])
        if is_3p
        else (tx.exons[0] if tx.strand == "+" else tx.exons[-1])
    )
    ex_s, ex_e = term_ex

    # Compute hard inner clamp protecting terminal splice site (+ min_retained_terminal_bp) and full CDS
    min_single_len = max(100, min_retained_terminal_bp)
    if is_high_distal:
        inner_bound = (
            (ex_s + min_retained_terminal_bp - 1)
            if tx.is_multi_exon
            else (ex_s + min_single_len - 1)
        )
        if tx.cds_genomic_range is not None:
            inner_bound = max(inner_bound, tx.cds_genomic_range[1])
        trimmable_bp = cur_end - inner_bound
    else:
        inner_bound = (
            (ex_e - min_retained_terminal_bp + 1)
            if tx.is_multi_exon
            else (ex_e - min_single_len + 1)
        )
        if tx.cds_genomic_range is not None:
            inner_bound = min(inner_bound, tx.cds_genomic_range[0])
        trimmable_bp = inner_bound - cur_end

    if trimmable_bp <= 0 and not allow_extension:
        return cur_end, "none", "untouched_no_trimmable_utr", 0.0, 0.0, ""

    # --- TIER 1: Base-Resolution Orthogonal End Peaks (`end_3p` / `end_5p` / polyA-verified `long_rna`) ---
    sr_guard_vetoed = False
    if peaks:
        cov_digests_for_compat = list(active_sr) if active_sr else list(active_lr)
        compat_peaks: List[CalledEndPeak] = []
        for pk in peaks:
            p_pos = pk.anchor_pos
            if tx.is_multi_exon:
                if is_high_distal and p_pos <= ex_s:
                    continue
                if not is_high_distal and p_pos >= ex_e:
                    continue
            else:
                opp = tx.five_prime_coord if is_3p else tx.three_prime_coord
                if is_high_distal and p_pos <= opp + min_retained_terminal_bp:
                    continue
                if not is_high_distal and p_pos >= opp - min_retained_terminal_bp:
                    continue

            shift_pk = _inward_shift(p_pos, cur_end, is_high_distal)
            if shift_pk >= -25:
                # Inside annotated terminal exon (or within 25 bp of annotated boundary)
                if not cov_digests_for_compat or _peak_is_tandem_compatible(
                    pk, tx, cov_digests_for_compat
                ):
                    compat_peaks.append(pk)
            elif allow_extension and _peak_is_tandem_compatible(pk, tx, cov_digests_for_compat):
                compat_peaks.append(pk)

        if compat_peaks:
            # Group peak read support per biological condition and check Tier-1 power gates
            cond_pk_reads: Dict[str, Dict[str, int]] = collections.defaultdict(
                lambda: collections.defaultdict(int)
            )
            cond_end_tot: Dict[str, int] = collections.defaultdict(int)
            cond_lr_tot: Dict[str, int] = collections.defaultdict(int)

            explicit_sids = bool(end_seq_sids or lr_sids)
            for pk in compat_peaks:
                if pk.sample_counts:
                    for sid, cnt in pk.sample_counts.items():
                        if cnt <= 0:
                            continue
                        c_name = sample_conditions.get(sid, "cohort")
                        cond_pk_reads[c_name][pk.peak_id] += int(cnt)
                        if explicit_sids:
                            if sid in end_seq_sids:
                                cond_end_tot[c_name] += int(cnt)
                            elif sid in lr_sids:
                                cond_lr_tot[c_name] += int(cnt)
                            elif pk.assay_source == "long_rna":
                                cond_lr_tot[c_name] += int(cnt)
                            else:
                                cond_end_tot[c_name] += int(cnt)
                        else:
                            if pk.assay_source == "long_rna":
                                cond_lr_tot[c_name] += int(cnt)
                            else:
                                cond_end_tot[c_name] += int(cnt)
                else:
                    cond_pk_reads["cohort"][pk.peak_id] += int(pk.total_reads)
                    cond_end_tot["cohort"] += int(pk.end_seq_reads or (0 if pk.assay_source == "long_rna" else pk.total_reads))
                    cond_lr_tot["cohort"] += int(pk.long_read_reads or (pk.total_reads if pk.assay_source == "long_rna" else 0))

            powered_t1_conds = [
                c_name
                for c_name in cond_pk_reads
                if cond_end_tot[c_name] >= min_end_seq_reads
                or cond_lr_tot[c_name] >= min_lr_end_reads
            ]

            if powered_t1_conds:
                pk_by_id = {pk.peak_id: pk for pk in compat_peaks}
                supported_pks: List[CalledEndPeak] = []
                seen_pids: Set[str] = set()
                for c_name in powered_t1_conds:
                    c_map = cond_pk_reads[c_name]
                    c_tot = sum(c_map.values())
                    if c_tot <= 0:
                        continue
                    c_kept = 0
                    for pid, cnt in c_map.items():
                        if (cnt / float(c_tot)) >= min_distal_peak_usage:
                            c_kept += 1
                            if pid not in seen_pids:
                                seen_pids.add(pid)
                                supported_pks.append(pk_by_id[pid])
                    if c_kept == 0:
                        top_pid = max(c_map.items(), key=lambda kv: kv[1])[0]
                        if top_pid not in seen_pids:
                            seen_pids.add(top_pid)
                            supported_pks.append(pk_by_id[top_pid])

                if supported_pks:
                    # Most distal condition-supported peak wins across conditions
                    chosen_pk = (
                        max(supported_pks, key=lambda p: p.anchor_pos)
                        if is_high_distal
                        else min(supported_pks, key=lambda p: p.anchor_pos)
                    )
                    raw_shift = _inward_shift(chosen_pk.anchor_pos, cur_end, is_high_distal)

                    if not allow_extension and raw_shift <= 0:
                        return (
                            cur_end,
                            "tier1_end_peak",
                            "untouched_full_length_supported",
                            float(chosen_pk.total_reads),
                            0.0,
                            "",
                        )
                    if 0 <= raw_shift < min_peak_trim_bp:
                        return (
                            cur_end,
                            "tier1_end_peak",
                            "untouched_below_min_trim",
                            float(chosen_pk.total_reads),
                            0.0,
                            "",
                        )

                    if (
                        is_3p
                        and raw_shift >= 150
                        and short_read_utr_guard
                        and active_sr
                        and _short_read_sustains_distal_3utr(
                            tx,
                            chosen_pk.anchor_pos,
                            active_sr,
                            min_downstream_ratio=short_read_utr_guard_ratio,
                        )
                    ):
                        sr_guard_vetoed = True
                    else:
                        clamped = _clamp_boundary(
                            chosen_pk.anchor_pos,
                            cur_end,
                            inner_bound,
                            is_high_distal,
                            allow_extension=allow_extension,
                        )
                        eff_shift = _inward_shift(clamped, cur_end, is_high_distal)
                        if abs(eff_shift) >= min_peak_trim_bp:
                            motif = (
                                _detect_local_pas_motif(clamped, tx.strand, fasta, tx.chrom)
                                if is_3p
                                else ""
                            )
                            return (
                                clamped,
                                f"tier1_end_peak:{chosen_pk.assay_source}",
                                "trimmed",
                                float(chosen_pk.total_reads),
                                0.0,
                                motif,
                            )
                        return (
                            cur_end,
                            "tier1_end_peak",
                            "untouched_cds_or_splice_bound",
                            float(chosen_pk.total_reads),
                            0.0,
                            "",
                        )

    if not allow_coverage_tiers:
        reason = (
            "untouched_sr_utr_guard_veto"
            if sr_guard_vetoed
            else "untouched_low_end_peak_power"
        )
        return cur_end, "none", reason, 0.0, 0.0, ""

    if trimmable_bp < min_trim_bp:
        return cur_end, "none", "untouched_below_min_trim", 0.0, 0.0, ""

    width = ex_e - ex_s + 1
    eff_min_tail = (
        max(min_trim_bp, int(round(1.5 * mean_sr_rlen)))
        if not is_3p
        else min_trim_bp
    )
    eff_penalty = (pelt_penalty * 1.5) if not is_3p else pelt_penalty
    if width < min_retained_terminal_bp + eff_min_tail:
        return cur_end, "none", "untouched_below_min_trim", 0.0, 0.0, ""

    # --- TIER 2 & TIER 3: Per-Condition Coverage Power Gate + PELT Step-Down / Intronic-EB Fallback ---
    all_conds = sorted(set(sr_by_cond.keys()) | set(lr_by_cond.keys()))
    cond_boundaries: List[Tuple[int, str, float, float]] = []
    max_obs_prox_depth = 0.0

    for c_name in all_conds:
        mod_cands_for_cond: List[Tuple[int, str, float, float]] = []

        # Short-read modality in condition `c_name`
        sr_digs_c = sr_by_cond.get(c_name, ())
        if sr_digs_c:
            sr_cov = np.zeros(width, dtype=np.float64)
            bg_depth_sum = 0.0
            for d in sr_digs_c:
                sr_cov += d.dense_coverage_1b(tx.chrom, tx.strand, ex_s, ex_e)
                rpk_p = intronic_rpk_post.get((d.sample_id, gid), 0.5)
                bg_depth_sum += rpk_p * (max(50.0, float(d.mean_read_length)) / 1000.0)
            sr_or = sr_cov if is_high_distal else sr_cov[::-1]
            sr_prox = _proximal_body_depth(sr_or, eff_min_tail)
            if sr_prox > max_obs_prox_depth:
                max_obs_prox_depth = sr_prox
            if sr_prox >= min_proximal_sr_depth:
                mod_cands_for_cond.append(
                    _evaluate_modality_condition_end(
                        cov_1b=sr_cov,
                        ex_s=ex_s,
                        ex_e=ex_e,
                        strand=tx.strand,
                        end_kind=end_kind,
                        is_high_distal=is_high_distal,
                        cur_end=cur_end,
                        inner_bound=inner_bound,
                        req_prox_depth=min_proximal_sr_depth,
                        bg_depth=bg_depth_sum,
                        coverage_floor=coverage_floor,
                        min_retained_terminal_bp=min_retained_terminal_bp,
                        eff_min_tail_bp=eff_min_tail,
                        min_distal_usage=min_distal_peak_usage,
                        min_step_drop_ratio=min_step_drop_ratio,
                        eff_pelt_penalty=eff_penalty,
                        fasta=fasta,
                        chrom=tx.chrom,
                    )
                )

        # Long-read modality in condition `c_name`
        lr_digs_c = lr_by_cond.get(c_name, ())
        if lr_digs_c:
            lr_cov = np.zeros(width, dtype=np.float64)
            for d in lr_digs_c:
                lr_cov += d.dense_coverage_1b(tx.chrom, tx.strand, ex_s, ex_e)
            lr_or = lr_cov if is_high_distal else lr_cov[::-1]
            lr_prox = _proximal_body_depth(lr_or, eff_min_tail)
            if lr_prox > max_obs_prox_depth:
                max_obs_prox_depth = lr_prox
            if lr_prox >= min_proximal_lr_depth:
                lr_res = _evaluate_modality_condition_end(
                    cov_1b=lr_cov,
                    ex_s=ex_s,
                    ex_e=ex_e,
                    strand=tx.strand,
                    end_kind=end_kind,
                    is_high_distal=is_high_distal,
                    cur_end=cur_end,
                    inner_bound=inner_bound,
                    req_prox_depth=min_proximal_lr_depth,
                    bg_depth=0.5,
                    coverage_floor=coverage_floor,
                    min_retained_terminal_bp=min_retained_terminal_bp,
                    eff_min_tail_bp=eff_min_tail,
                    min_distal_usage=min_distal_peak_usage,
                    min_step_drop_ratio=min_step_drop_ratio,
                    eff_pelt_penalty=eff_penalty,
                    fasta=fasta,
                    chrom=tx.chrom,
                )
                # Guard cDNA LR coverage truncation when short-read RNA-seq sustains distal 3' UTR
                lr_shift = _inward_shift(lr_res[0], cur_end, is_high_distal)
                if (
                    is_3p
                    and lr_shift >= 150
                    and short_read_utr_guard
                    and active_sr
                    and _short_read_sustains_distal_3utr(
                        tx,
                        lr_res[0],
                        active_sr,
                        min_downstream_ratio=short_read_utr_guard_ratio,
                    )
                ):
                    lr_res = (cur_end, "full_length_supported", lr_res[2], lr_res[3])
                mod_cands_for_cond.append(lr_res)

        if mod_cands_for_cond:
            # Within condition `c_name`, take the more distal supported boundary across active modalities
            best_c = (
                max(mod_cands_for_cond, key=lambda x: x[0])
                if is_high_distal
                else min(mod_cands_for_cond, key=lambda x: x[0])
            )
            cond_boundaries.append(best_c)

    if not cond_boundaries:
        return (
            cur_end,
            "none",
            "untouched_low_power",
            max_obs_prox_depth,
            0.0,
            "",
        )

    # Across all powered conditions, the MOST DISTAL expressed boundary wins (never orphan a distal-APA condition!)
    chosen = (
        max(cond_boundaries, key=lambda x: x[0])
        if is_high_distal
        else min(cond_boundaries, key=lambda x: x[0])
    )
    cand_coord, chosen_tier, body_d, tail_d = chosen
    clamped = _clamp_boundary(
        cand_coord, cur_end, inner_bound, is_high_distal, allow_extension=False
    )
    final_shift = _inward_shift(clamped, cur_end, is_high_distal)

    if final_shift <= 0 or chosen_tier == "full_length_supported":
        return (
            cur_end,
            "none",
            "untouched_full_length_supported",
            body_d,
            tail_d,
            "",
        )
    if final_shift < min_trim_bp:
        reason = (
            "untouched_cds_or_splice_bound"
            if _inward_shift(cand_coord, cur_end, is_high_distal) >= min_trim_bp
            else "untouched_below_min_trim"
        )
        return cur_end, "none", reason, body_d, tail_d, ""

    motif = (
        _detect_local_pas_motif(clamped, tx.strand, fasta, tx.chrom)
        if is_3p
        else ""
    )
    return clamped, chosen_tier, "trimmed", body_d, tail_d, motif
