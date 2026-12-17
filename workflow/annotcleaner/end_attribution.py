"""Four-tier attribution of called 5'-TSS and 3'-CPAS peaks onto transcript isoforms + parsimonious terminal synthesis."""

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
        # Check longest contiguous zero-coverage gap
        is_zero = cov <= 0.05
        if not np.any(is_zero):
            return True
        # Find max run of True in is_zero
        padded = np.concatenate(([False], is_zero, [False]))
        diffs = np.diff(padded.astype(np.int8))
        run_starts = np.flatnonzero(diffs == 1)
        run_ends = np.flatnonzero(diffs == -1)
        max_gap = int(np.max(run_ends - run_starts)) if len(run_starts) > 0 else 0
        if max_gap <= max_zero_gap_bp:
            return True
    return False


def _direct_link_score(
    peak: CalledEndPeak,
    tx: TranscriptModel,
    direct_links: Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]],
) -> int:
    if not tx.is_multi_exon or not direct_links:
        return 0
    target_intr = (
        (tx.introns[0] if tx.strand == "+" else tx.introns[-1])
        if peak.kind == "TSS"
        else (tx.introns[-1] if tx.strand == "+" else tx.introns[0])
    )
    score = 0
    for b in range((peak.cluster_start // 50) - 1, (peak.cluster_end // 50) + 2):
        score += direct_links.get((peak.chrom, peak.strand, peak.kind, b), {}).get(
            target_intr, 0
        )
    return score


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

    # Identify unique distinguishing introns per transcript in compat_txs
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

    # Sample order present in both short_digests and peak.sample_counts (or match by index/condition if separate)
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
            compat_by_peak: Dict[str, List[TranscriptModel]] = collections.defaultdict(list)

            for tx in gloc.transcripts:
                compat = [
                    pk
                    for pk in cpas_peaks
                    if _peak_is_tandem_compatible(pk, tx, short_digests)
                ]
                if not compat:
                    updated_txs.append(tx)
                    continue
                for pk in compat:
                    compat_by_peak[pk.peak_id].append(tx)

                # Tier 1: Prefer direct physical read linkage; otherwise closest peak if within 75 bp, else dominant compatible peak
                direct_scores = [
                    (_direct_link_score(pk, tx, peak_catalog.direct_intron_links), pk)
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

                # Preserve CDS if snapping slightly upstream would clip stop codon
                cand_3p = chosen_pk.anchor_pos
                if tx.cds_genomic_range is not None:
                    if tx.strand == "+" and cand_3p < tx.cds_genomic_range[1]:
                        cand_3p = tx.three_prime_coord
                    elif tx.strand == "-" and cand_3p > tx.cds_genomic_range[0]:
                        cand_3p = tx.three_prime_coord

                anchored = tx.with_updated_ends(
                    new_three_prime=cand_3p,
                    extra_updates={"end_3p_evidence": ev_tag, "utr_id": chosen_pk.peak_id},
                )
                assigned_peaks.add(chosen_pk.peak_id)
                updated_txs.append(anchored)

            # Tier 3 & Tier 4: Synthesize unrepresented secondary tandem / intronic APA isoforms
            covar_map = _covariation_attribution(
                cpas_peaks, updated_txs, short_digests, min_r2=min_covariation_r2
            )
            added_3p = 0
            for pk in cpas_peaks:
                if pk.peak_id in assigned_peaks or pk.max_cond_usage < min_secondary_tandem_usage:
                    continue
                if added_3p >= max_tandem_isoforms_per_end * max(1, len(cpas_peaks)):
                    break

                compat_list = [
                    t
                    for t in updated_txs
                    if _peak_is_tandem_compatible(pk, t, short_digests)
                ]
                if compat_list:
                    # Tandem 3'-UTR peak: use Tier-3 co-varying chain if found, else dominant SJ-supported chain
                    if pk.peak_id in covar_map:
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
                    # Intronic APA candidate falling inside an internal intron of an expressed multi-exon backbone!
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
                    (_direct_link_score(pk, tx, peak_catalog.direct_intron_links), pk)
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
