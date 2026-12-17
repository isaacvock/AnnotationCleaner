"""Four-tier attribution of called 5'-TSS and 3'-CPAS peaks onto transcript isoforms + short-read 3'-UTR coverage guard."""

from __future__ import annotations

import collections
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.optimize import nnls

from .bam_digest import SampleBamDigest
from .end_caller import CalledEndPeak, EndPeakCatalog
from .gtf_graph import GeneLocus, TranscriptModel, TranscriptomeGTF


def _has_continuous_rle_coverage(
    digests: Sequence[SampleBamDigest],
    chrom: str,
    strand: str,
    start_1b: int,
    end_1b: int,
    min_mean_cov: float = 0.5,
    max_zero_gap_bp: int = 120,
) -> bool:
    """Verify whether at least one sample has continuous stranded RNA-seq coverage across `[start_1b, end_1b]`."""
    if end_1b <= start_1b:
        return True
    if not digests:
        return True
    for dig in digests:
        cov = dig.dense_coverage_1b(chrom, strand, start_1b, end_1b)
        if len(cov) == 0:
            continue
        if float(np.mean(cov)) < min_mean_cov:
            continue
        is_zero = cov <= 0.05
        if not np.any(is_zero):
            return True
        padded = np.concatenate(([False], is_zero, [False]))
        diffs = np.diff(padded.astype(np.int8))
        run_starts = np.flatnonzero(diffs == 1)
        run_ends = np.flatnonzero(diffs == -1)
        max_gap = int(np.max(run_ends - run_starts)) if len(run_starts) > 0 else 0
        if max_gap <= max_zero_gap_bp:
            return True
    return False


def _short_read_sustains_distal_3utr(
    tx: TranscriptModel,
    proposed_3p: int,
    short_digests: Sequence[SampleBamDigest],
    min_trunc_bp: int = 150,
    min_downstream_ratio: float = 0.35,
    min_downstream_cov: float = 2.5,
    max_zero_gap_bp: int = 250,
) -> bool:
    """Guard against PCR/RT cDNA long-read length-dropout bias truncating genuinely expressed long 3' UTRs.

    Returns True when `proposed_3p` would cut `>= min_trunc_bp` off `tx`'s distal 3' end while at
    least one short-read RNA-seq sample exhibits sustained, continuous exonic coverage downstream
    of `proposed_3p` (`>= min_downstream_ratio` of upstream terminal-exon depth and `>= min_downstream_cov`).
    """
    if not short_digests:
        return False

    cur_3p = tx.three_prime_coord
    if tx.strand == "+":
        if cur_3p - proposed_3p < min_trunc_bp:
            return False
        term_bound = tx.last_splice_acceptor if tx.is_multi_exon else tx.five_prime_coord
        assert term_bound is not None
        up_s = max(int(term_bound), proposed_3p - 400)
        up_e = proposed_3p
        dn_s = proposed_3p + 25
        dn_e = cur_3p
    else:
        if proposed_3p - cur_3p < min_trunc_bp:
            return False
        term_bound = tx.last_splice_acceptor if tx.is_multi_exon else tx.five_prime_coord
        assert term_bound is not None
        up_s = proposed_3p
        up_e = min(int(term_bound), proposed_3p + 400)
        dn_s = cur_3p
        dn_e = proposed_3p - 25

    if up_e <= up_s + 20 or dn_e <= dn_s + 40:
        return False

    for dig in short_digests:
        up_cov = dig.dense_coverage_1b(tx.chrom, tx.strand, up_s, up_e)
        dn_cov = dig.dense_coverage_1b(tx.chrom, tx.strand, dn_s, dn_e)
        if len(up_cov) == 0 or len(dn_cov) == 0:
            continue
        up_mean = float(np.mean(up_cov))
        dn_mean = float(np.mean(dn_cov))
        if dn_mean < min_downstream_cov or dn_mean < min_downstream_ratio * max(1.0, up_mean):
            continue
        is_zero = dn_cov <= 0.05
        if not np.any(is_zero):
            return True
        padded = np.concatenate(([False], is_zero, [False]))
        diffs = np.diff(padded.astype(np.int8))
        run_starts = np.flatnonzero(diffs == 1)
        run_ends = np.flatnonzero(diffs == -1)
        max_gap = int(np.max(run_ends - run_starts)) if len(run_starts) > 0 else 0
        if max_gap <= max_zero_gap_bp:
            return True

    return False


def _direct_chain_count(
    peak: CalledEndPeak,
    tx: TranscriptModel,
    direct_chain_links: Dict[Tuple[str, str, str, int], Dict[Tuple[Tuple[int, int], ...], int]],
) -> int:
    if not tx.is_multi_exon or not direct_chain_links:
        return 0
    cnt = 0
    b_lo = max(0, (peak.cluster_start - 15) // 25)
    b_hi = (peak.cluster_end + 15) // 25
    for b in range(b_lo, b_hi + 1):
        cnt += direct_chain_links.get((peak.chrom, peak.strand, peak.kind, b), {}).get(
            tx.introns, 0
        )
    return cnt


def _direct_link_score(
    peak: CalledEndPeak,
    tx: TranscriptModel,
    direct_links: Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]],
    direct_chain_links: Optional[
        Dict[Tuple[str, str, str, int], Dict[Tuple[Tuple[int, int], ...], int]]
    ] = None,
) -> int:
    """Score physical single-molecule linkage between `peak` and `tx` (weighting full intron-chain matches 10x)."""
    if not tx.is_multi_exon:
        return 0
    chain_hits = (
        _direct_chain_count(peak, tx, direct_chain_links)
        if direct_chain_links
        else 0
    )
    term_hits = 0
    if direct_links:
        target_intr = (
            (tx.introns[0] if tx.strand == "+" else tx.introns[-1])
            if peak.kind == "TSS"
            else (tx.introns[-1] if tx.strand == "+" else tx.introns[0])
        )
        b_lo = max(0, (peak.cluster_start - 15) // 25)
        b_hi = (peak.cluster_end + 15) // 25
        for b in range(b_lo, b_hi + 1):
            term_hits += direct_links.get((peak.chrom, peak.strand, peak.kind, b), {}).get(
                target_intr, 0
            )
    return 10 * chain_hits + term_hits


def _peak_is_tandem_compatible(
    peak: CalledEndPeak,
    tx: TranscriptModel,
    digests: Sequence[SampleBamDigest],
) -> bool:
    """Check Tier-2 topological compatibility between `peak` and `tx`'s terminal exon splice boundary."""
    p = peak.anchor_pos
    if peak.kind == "TSS":
        if not tx.is_multi_exon:
            s_lo, s_hi = min(p, tx.three_prime_coord), max(p, tx.three_prime_coord)
            return (
                (p < tx.three_prime_coord if tx.strand == "+" else p > tx.three_prime_coord)
                and _has_continuous_rle_coverage(digests, tx.chrom, tx.strand, s_lo, s_hi)
            )
        donor = tx.first_splice_donor
        assert donor is not None
        if tx.strand == "+":
            if p >= donor:
                return False
            return _has_continuous_rle_coverage(digests, tx.chrom, "+", p, donor)
        else:
            if p <= donor:
                return False
            return _has_continuous_rle_coverage(digests, tx.chrom, "-", donor, p)
    else:  # CPAS
        if not tx.is_multi_exon:
            s_lo, s_hi = min(p, tx.five_prime_coord), max(p, tx.five_prime_coord)
            return (
                (p > tx.five_prime_coord if tx.strand == "+" else p < tx.five_prime_coord)
                and _has_continuous_rle_coverage(digests, tx.chrom, tx.strand, s_lo, s_hi)
            )
        acc = tx.last_splice_acceptor
        assert acc is not None
        if tx.strand == "+":
            if p <= acc:
                return False
            return _has_continuous_rle_coverage(digests, tx.chrom, "+", acc, p)
        else:
            if p >= acc:
                return False
            return _has_continuous_rle_coverage(digests, tx.chrom, "-", p, acc)


def _covariation_attribution(
    tandem_peaks: List[CalledEndPeak],
    compat_txs: List[TranscriptModel],
    short_digests: Sequence[SampleBamDigest],
    min_r2: float = 0.60,
) -> Dict[str, Tuple[str, float]]:
    """Tier-3 NNLS cross-sample co-variation mapping secondary tandem peaks to specific splice chains."""
    if len(tandem_peaks) < 2 or len(compat_txs) < 2 or len(short_digests) < 3:
        return {}

    intron_owners: Dict[Tuple[int, int], List[int]] = collections.defaultdict(list)
    for idx, t in enumerate(compat_txs):
        for intr in t.introns:
            intron_owners[intr].append(idx)

    uniq_introns_per_tx: List[List[Tuple[int, int]]] = [[] for _ in compat_txs]
    for intr, idxs in intron_owners.items():
        if len(idxs) == 1:
            uniq_introns_per_tx[idxs[0]].append(intr)

    if any(len(u) == 0 for u in uniq_introns_per_tx):
        return {}

    common_sids = [
        d.sample_id
        for d in short_digests
        if any(d.sample_id in pk.sample_counts for pk in tandem_peaks)
    ]
    if len(common_sids) < 3:
        return {}

    dig_by_id = {d.sample_id: d for d in short_digests}
    m_samps = len(common_sids)
    k_tx = len(compat_txs)
    b_pks = len(tandem_peaks)

    chain_mat = np.zeros((m_samps, k_tx), dtype=np.float64)
    peak_mat = np.zeros((m_samps, b_pks), dtype=np.float64)

    chrom = compat_txs[0].chrom
    strand = compat_txs[0].strand
    for m_i, sid in enumerate(common_sids):
        dig = dig_by_id[sid]
        for t_i, u_intrs in enumerate(uniq_introns_per_tx):
            vals = [
                dig.sj_table.get((chrom, js, je, strand), (0.0, 0.0))[0]
                for js, je in u_intrs
            ]
            chain_mat[m_i, t_i] = float(np.mean(vals)) if vals else 0.0
        for p_i, pk in enumerate(tandem_peaks):
            peak_mat[m_i, p_i] = float(pk.sample_counts.get(sid, 0))

    row_sum_c = np.sum(chain_mat, axis=1, keepdims=True)
    row_sum_p = np.sum(peak_mat, axis=1, keepdims=True)
    valid_m = (row_sum_c[:, 0] >= 10.0) & (row_sum_p[:, 0] >= 10.0)
    if int(np.sum(valid_m)) < 3:
        return {}

    pi_c = chain_mat[valid_m] / row_sum_c[valid_m]
    u_p = peak_mat[valid_m] / row_sum_p[valid_m]

    out: Dict[str, Tuple[str, float]] = {}
    for p_i, pk in enumerate(tandem_peaks):
        y = u_p[:, p_i]
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        if ss_tot < 1e-4:
            continue
        w, _ = nnls(pi_c, y)
        if np.sum(w) <= 0:
            continue
        pred = pi_c @ w
        r2 = 1.0 - float(np.sum((y - pred) ** 2)) / ss_tot
        best_t = int(np.argmax(w))
        if r2 >= min_r2 and w[best_t] >= 0.65 * np.sum(w):
            out[pk.peak_id] = (compat_txs[best_t].transcript_id, r2)
    return out


def attribute_ends_to_transcriptome(
    gtf: TranscriptomeGTF,
    peak_catalog: EndPeakCatalog,
    short_digests: Sequence[SampleBamDigest] = (),
    min_covariation_r2: float = 0.60,
    min_secondary_tandem_usage: float = 0.10,
    max_tandem_isoforms_per_end: int = 2,
    short_read_utr_guard: bool = True,
    short_read_utr_guard_ratio: float = 0.35,
) -> TranscriptomeGTF:
    """Anchor existing transcripts to verified 5'/3' peaks and synthesize supported alternative TSS/APA isoforms."""
    used_tx_ids: Set[str] = {t.transcript_id for t in gtf.iter_transcripts()}

    def _mint_tx_id(base_id: str, suffix: str) -> str:
        cand = f"{base_id}.{suffix}"
        if cand not in used_tx_ids:
            used_tx_ids.add(cand)
            return cand
        idx = 2
        while f"{base_id}.{suffix}{idx}" in used_tx_ids:
            idx += 1
        cand = f"{base_id}.{suffix}{idx}"
        used_tx_ids.add(cand)
        return cand

    def _chain_sj_support(tx: TranscriptModel) -> float:
        if not tx.is_multi_exon or not short_digests:
            return float(tx.spliced_length)
        tot = 0.0
        for d in short_digests:
            vals = [
                d.sj_table.get((tx.chrom, js, je, tx.strand), (0.0, 0.0))[0]
                for js, je in tx.introns
            ]
            tot += float(min(vals)) if vals else 0.0
        return tot

    for gid, gloc in gtf.genes.items():
        tss_peaks = sorted(
            peak_catalog.tss_by_gene.get(gid, []),
            key=lambda p: p.total_reads,
            reverse=True,
        )
        cpas_peaks = sorted(
            peak_catalog.cpas_by_gene.get(gid, []),
            key=lambda p: p.total_reads,
            reverse=True,
        )
        if not tss_peaks and not cpas_peaks:
            continue

        # --- Process 3' CPAS attribution & APA synthesis ---
        if cpas_peaks:
            updated_txs: List[TranscriptModel] = []
            assigned_peaks: Set[str] = set()
            guard_synthesized_txs: List[TranscriptModel] = []

            for tx in gloc.transcripts:
                compat = [
                    pk
                    for pk in cpas_peaks
                    if _peak_is_tandem_compatible(pk, tx, short_digests)
                ]
                if not compat:
                    updated_txs.append(tx)
                    continue

                # Tier 1: Prefer full single-molecule chain linkage -> terminal intron linkage -> nearby/dominant peak
                direct_scores = [
                    (
                        _direct_link_score(
                            pk,
                            tx,
                            peak_catalog.direct_intron_links,
                            peak_catalog.direct_chain_links,
                        ),
                        pk,
                    )
                    for pk in compat
                ]
                best_direct = max(direct_scores, key=lambda item: item[0])
                if best_direct[0] > 0:
                    chosen_pk = best_direct[1]
                    ev_tag = f"direct_read:{chosen_pk.peak_id}"
                else:
                    near = [
                        pk
                        for pk in compat
                        if abs(pk.anchor_pos - tx.three_prime_coord) <= 100
                    ]
                    chosen_pk = near[0] if near else compat[0]
                    ev_tag = f"topological_dominant:{chosen_pk.peak_id}"

                cand_3p = chosen_pk.anchor_pos
                clips_cds = False
                if tx.cds_genomic_range is not None:
                    if tx.strand == "+" and cand_3p < tx.cds_genomic_range[1]:
                        clips_cds = True
                    elif tx.strand == "-" and cand_3p > tx.cds_genomic_range[0]:
                        clips_cds = True

                # Short-read 3'-UTR coverage guard: never let a long-read-only proximal CPAS peak
                # chop off a distal 3' UTR that shows sustained short-read coverage!
                if (
                    not clips_cds
                    and short_read_utr_guard
                    and chosen_pk.assay_source == "long_rna"
                    and _short_read_sustains_distal_3utr(
                        tx,
                        cand_3p,
                        short_digests,
                        min_downstream_ratio=short_read_utr_guard_ratio,
                    )
                ):
                    preserved = tx.with_updated_ends(
                        extra_updates={"end_3p_guard": "preserved_distal_by_short_rna"}
                    )
                    updated_txs.append(preserved)
                    if chosen_pk.max_cond_usage >= min_secondary_tandem_usage:
                        prox_tid = _mint_tx_id(tx.transcript_id, "apa")
                        prox_tx = tx.with_updated_ends(
                            new_three_prime=cand_3p,
                            new_id=prox_tid,
                            extra_updates={
                                "cleaner_origin": "end_seq_tandem_apa",
                                "end_3p_evidence": f"guarded_proximal_lr:{chosen_pk.peak_id}",
                                "utr_id": chosen_pk.peak_id,
                            },
                        )
                        guard_synthesized_txs.append(prox_tx)
                        assigned_peaks.add(chosen_pk.peak_id)
                    continue

                if clips_cds:
                    cand_3p = tx.three_prime_coord

                anchored = tx.with_updated_ends(
                    new_three_prime=cand_3p,
                    extra_updates={"end_3p_evidence": ev_tag, "utr_id": chosen_pk.peak_id},
                )
                assigned_peaks.add(chosen_pk.peak_id)
                updated_txs.append(anchored)

            updated_txs.extend(guard_synthesized_txs)

            # Tier 1b: Synthesize multi-peak splicing-coupled tandem APA when long reads directly
            # observe a single intron chain terminating at multiple validated CPAS peaks!
            added_3p = len(guard_synthesized_txs)
            max_3p_budget = max_tandem_isoforms_per_end * max(1, len(cpas_peaks))
            if peak_catalog.direct_chain_links:
                base_multi = [t for t in list(updated_txs) if t.is_multi_exon]
                for btx in base_multi:
                    if added_3p >= max_3p_budget:
                        break
                    chain_tot = sum(
                        _direct_chain_count(pk, btx, peak_catalog.direct_chain_links)
                        for pk in cpas_peaks
                    )
                    if chain_tot < 4:
                        continue
                    for pk in cpas_peaks:
                        if added_3p >= max_3p_budget:
                            break
                        if abs(pk.anchor_pos - btx.three_prime_coord) < 35:
                            continue
                        c_hits = _direct_chain_count(pk, btx, peak_catalog.direct_chain_links)
                        if (
                            c_hits >= 3
                            and (c_hits / float(chain_tot)) >= min_secondary_tandem_usage
                            and _peak_is_tandem_compatible(pk, btx, short_digests)
                        ):
                            already_exists = any(
                                t.introns == btx.introns and abs(t.three_prime_coord - pk.anchor_pos) < 25
                                for t in updated_txs
                            )
                            if not already_exists:
                                new_tid = _mint_tx_id(btx.transcript_id, "apa")
                                updated_txs.append(
                                    btx.with_updated_ends(
                                        new_three_prime=pk.anchor_pos,
                                        new_id=new_tid,
                                        extra_updates={
                                            "cleaner_origin": "end_seq_tandem_apa",
                                            "end_3p_evidence": f"direct_chain_apa:{pk.peak_id}:reads={c_hits}",
                                            "utr_id": pk.peak_id,
                                        },
                                    )
                                )
                                assigned_peaks.add(pk.peak_id)
                                added_3p += 1

            # Tier 3 & Tier 4: Synthesize unrepresented secondary tandem / intronic APA isoforms
            covar_map = _covariation_attribution(
                cpas_peaks, updated_txs, short_digests, min_r2=min_covariation_r2
            )
            for pk in cpas_peaks:
                if pk.peak_id in assigned_peaks or pk.max_cond_usage < min_secondary_tandem_usage:
                    continue
                if added_3p >= max_3p_budget:
                    break

                compat_list = [
                    t
                    for t in updated_txs
                    if _peak_is_tandem_compatible(pk, t, short_digests)
                ]
                if compat_list:
                    # Prefer direct single-molecule chain link first, then Tier-3 co-variation, then dominant SJ chain
                    best_dir_tx = max(
                        compat_list,
                        key=lambda t: _direct_link_score(
                            pk,
                            t,
                            peak_catalog.direct_intron_links,
                            peak_catalog.direct_chain_links,
                        ),
                    )
                    best_dir_sc = _direct_link_score(
                        pk,
                        best_dir_tx,
                        peak_catalog.direct_intron_links,
                        peak_catalog.direct_chain_links,
                    )
                    if best_dir_sc > 0:
                        backbone = best_dir_tx
                        ev_str = f"direct_read_tandem:{pk.peak_id}"
                    elif pk.peak_id in covar_map:
                        target_tid, r2_val = covar_map[pk.peak_id]
                        backbone = next(
                            (t for t in compat_list if t.transcript_id == target_tid),
                            max(compat_list, key=_chain_sj_support),
                        )
                        ev_str = f"cohort_covariation:{pk.peak_id}:r2={r2_val:.2f}"
                    else:
                        backbone = max(
                            compat_list,
                            key=lambda t: (_chain_sj_support(t), t.canonical_priority_key()),
                        )
                        ev_str = f"dominant_backbone_tandem:{pk.peak_id}"

                    new_tid = _mint_tx_id(backbone.transcript_id, "apa")
                    apa_tx = backbone.with_updated_ends(
                        new_three_prime=pk.anchor_pos,
                        new_id=new_tid,
                        extra_updates={
                            "cleaner_origin": "end_seq_tandem_apa",
                            "end_3p_evidence": ev_str,
                            "utr_id": pk.peak_id,
                        },
                    )
                    updated_txs.append(apa_tx)
                    assigned_peaks.add(pk.peak_id)
                    added_3p += 1
                elif pk.motif_tier >= 1 or pk.tagged_reads >= 3:
                    multi_cands = [
                        t
                        for t in updated_txs
                        if t.is_multi_exon and t.start < pk.anchor_pos < t.end
                    ]
                    if multi_cands:
                        backbone = max(multi_cands, key=_chain_sj_support)
                        new_tid = _mint_tx_id(backbone.transcript_id, "iapa")
                        iapa = backbone.split_or_truncate_at_internal_end(
                            new_three_prime=pk.anchor_pos,
                            new_id=new_tid,
                            extra_updates={
                                "cleaner_origin": "end_seq_intronic_apa",
                                "end_3p_evidence": f"intronic_apa:{pk.peak_id}",
                                "utr_id": pk.peak_id,
                            },
                        )
                        if iapa is not None and iapa.spliced_length >= 200:
                            updated_txs.append(iapa)
                            assigned_peaks.add(pk.peak_id)
                            added_3p += 1

            gloc.transcripts = updated_txs

        # --- Process 5' TSS attribution & alternative TSS synthesis ---
        if tss_peaks:
            updated_txs_5: List[TranscriptModel] = []
            assigned_5p: Set[str] = set()

            for tx in gloc.transcripts:
                compat = [
                    pk
                    for pk in tss_peaks
                    if _peak_is_tandem_compatible(pk, tx, short_digests)
                ]
                if not compat:
                    updated_txs_5.append(tx)
                    continue

                direct_scores = [
                    (
                        _direct_link_score(
                            pk,
                            tx,
                            peak_catalog.direct_intron_links,
                            peak_catalog.direct_chain_links,
                        ),
                        pk,
                    )
                    for pk in compat
                ]
                best_direct = max(direct_scores, key=lambda item: item[0])
                if best_direct[0] > 0:
                    chosen_pk = best_direct[1]
                    ev_tag = f"direct_read:{chosen_pk.peak_id}"
                else:
                    near = [
                        pk
                        for pk in compat
                        if abs(pk.anchor_pos - tx.five_prime_coord) <= 100
                    ]
                    chosen_pk = near[0] if near else compat[0]
                    ev_tag = f"topological_dominant:{chosen_pk.peak_id}"

                cand_5p = chosen_pk.anchor_pos
                if tx.cds_genomic_range is not None:
                    if tx.strand == "+" and cand_5p > tx.cds_genomic_range[0]:
                        cand_5p = tx.five_prime_coord
                    elif tx.strand == "-" and cand_5p < tx.cds_genomic_range[1]:
                        cand_5p = tx.five_prime_coord

                anchored = tx.with_updated_ends(
                    new_five_prime=cand_5p,
                    extra_updates={"end_5p_evidence": ev_tag, "tss_id": chosen_pk.peak_id},
                )
                assigned_5p.add(chosen_pk.peak_id)
                updated_txs_5.append(anchored)

            covar_5 = _covariation_attribution(
                tss_peaks, updated_txs_5, short_digests, min_r2=min_covariation_r2
            )
            added_5p = 0
            for pk in tss_peaks:
                if pk.peak_id in assigned_5p or pk.max_cond_usage < min_secondary_tandem_usage:
                    continue
                if added_5p >= max_tandem_isoforms_per_end * max(1, len(tss_peaks)):
                    break

                compat_list = [
                    t
                    for t in updated_txs_5
                    if _peak_is_tandem_compatible(pk, t, short_digests)
                ]
                if compat_list:
                    if pk.peak_id in covar_5:
                        target_tid, r2_val = covar_5[pk.peak_id]
                        backbone = next(
                            (t for t in compat_list if t.transcript_id == target_tid),
                            max(compat_list, key=_chain_sj_support),
                        )
                        ev_str = f"cohort_covariation:{pk.peak_id}:r2={r2_val:.2f}"
                    else:
                        backbone = max(
                            compat_list,
                            key=lambda t: (_chain_sj_support(t), t.canonical_priority_key()),
                        )
                        ev_str = f"dominant_backbone_tandem:{pk.peak_id}"

                    new_tid = _mint_tx_id(backbone.transcript_id, "tss")
                    tss_tx = backbone.with_updated_ends(
                        new_five_prime=pk.anchor_pos,
                        new_id=new_tid,
                        extra_updates={
                            "cleaner_origin": "end_seq_tandem_tss",
                            "end_5p_evidence": ev_str,
                            "tss_id": pk.peak_id,
                        },
                    )
                    updated_txs_5.append(tss_tx)
                    assigned_5p.add(pk.peak_id)
                    added_5p += 1
                elif pk.tagged_reads >= 3 or pk.motif_tier >= 1:
                    multi_cands = [
                        t
                        for t in updated_txs_5
                        if t.is_multi_exon and t.start < pk.anchor_pos < t.end
                    ]
                    if multi_cands:
                        backbone = max(multi_cands, key=_chain_sj_support)
                        new_tid = _mint_tx_id(backbone.transcript_id, "itss")
                        itss = backbone.split_or_truncate_at_internal_end(
                            new_five_prime=pk.anchor_pos,
                            new_id=new_tid,
                            extra_updates={
                                "cleaner_origin": "end_seq_internal_tss",
                                "end_5p_evidence": f"internal_tss:{pk.peak_id}",
                                "tss_id": pk.peak_id,
                            },
                        )
                        if itss is not None and itss.spliced_length >= 200:
                            updated_txs_5.append(itss)
                            assigned_5p.add(pk.peak_id)
                            added_5p += 1

            gloc.transcripts = updated_txs_5

        # Deduplicate exact structural collisions within gene locus
        seen_hashes: Set[int] = set()
        deduped: List[TranscriptModel] = []
        for t in gloc.transcripts:
            h = t.struct_hash
            if h not in seen_hashes:
                seen_hashes.add(h)
                deduped.append(t)
        gloc.transcripts = deduped

    return gtf
