"""Evidence-gated structural isoform pruning and pre-mRNA terminal trimming (Route A & post-merge novel cleanup)."""

from __future__ import annotations

import collections
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
import pyfaidx

from .bam_digest import DigestInput, open_digest, query_rle_intervals_area
from .gtf_graph import GeneLocus, TranscriptModel, TranscriptomeGTF
from .intronic_eb import (
    ExonBinSupportResult,
    _disjoin_gene_exons,
    evaluate_cohort_intronic_background,
)
from .structural_qc import ReferenceSpliceIndex, screen_novel_transcript_splice_artifacts


def _is_strict_subchain_fragment(
    frag: TranscriptModel, container: TranscriptModel, end_slop_bp: int = 25
) -> bool:
    """True when `frag` is a strict sub-structure of `container` without distinct splice sites or extended ends."""
    if frag.transcript_id == container.transcript_id:
        return False
    if not frag.is_multi_exon and container.is_multi_exon:
        # Single-exon fragment contained within one exon of a multi-exon transcript
        return any(
            (es - end_slop_bp) <= frag.start and frag.end <= (ee + end_slop_bp)
            for es, ee in container.exons
        )
    if not frag.is_multi_exon and not container.is_multi_exon:
        return (
            frag.spliced_length < container.spliced_length
            and (container.start - end_slop_bp) <= frag.start
            and frag.end <= (container.end + end_slop_bp)
        )
    if frag.is_multi_exon and not container.is_multi_exon:
        return False

    n_f = len(frag.introns)
    n_c = len(container.introns)
    if n_f >= n_c:
        return False

    first_i = frag.introns[0]
    for off in range(n_c - n_f + 1):
        if container.introns[off] == first_i and container.introns[off : off + n_f] == frag.introns:
            c_first_ex = container.exons[off]
            c_last_ex = container.exons[off + n_f]
            if (
                frag.exons[0][0] >= c_first_ex[0] - end_slop_bp
                and frag.exons[-1][1] <= c_last_ex[1] + end_slop_bp
            ):
                return True
    return False


def _trim_tx_against_bin_support(
    tx: TranscriptModel,
    tx_bins: List[Tuple[int, int, bool]],
) -> Tuple[TranscriptModel, int, int]:
    """Trim unsupported 5'/3' terminal exonic bins without crossing splice sites or cutting into an intact CDS."""
    if not tx_bins:
        return tx, 0, 0
    supported_bins = [(bs, be) for bs, be, sup in tx_bins if sup]
    if not supported_bins:
        return tx, 0, 0

    min_sup_start = min(b[0] for b in supported_bins)
    max_sup_end = max(b[1] for b in supported_bins)

    # Clamp to preserve all splice sites
    if tx.is_multi_exon:
        min_sup_start = min(min_sup_start, tx.exons[0][1])
        max_sup_end = max(max_sup_end, tx.exons[-1][0])

    # Clamp to preserve verified CDS if present
    if tx.cds_genomic_range is not None:
        min_sup_start = min(min_sup_start, tx.cds_genomic_range[0])
        max_sup_end = max(max_sup_end, tx.cds_genomic_range[1])

    new_start = max(tx.start, min_sup_start)
    new_end = min(tx.end, max_sup_end)
    if new_end <= new_start or (new_start == tx.start and new_end == tx.end):
        return tx, 0, 0

    if tx.strand == "+":
        trim_5p = new_start - tx.start
        trim_3p = tx.end - new_end
        updated = tx.with_updated_ends(
            new_five_prime=new_start,
            new_three_prime=new_end,
            extra_updates={"premRNA_trimmed": f"5p:{trim_5p},3p:{trim_3p}"},
        )
    else:
        trim_5p = tx.end - new_end
        trim_3p = new_start - tx.start
        updated = tx.with_updated_ends(
            new_five_prime=new_end,
            new_three_prime=new_start,
            extra_updates={"premRNA_trimmed": f"5p:{trim_5p},3p:{trim_3p}"},
        )
    return updated, trim_5p, trim_3p


def _augment_gene_bins_with_long_reads(
    gtf: TranscriptomeGTF,
    gene_bins: Dict[str, List[Tuple[int, int, int, frozenset[str], bool]]],
    long_digests: Sequence[DigestInput],
    exon_bin_size_bp: int,
    coverage_floor: float,
) -> Dict[str, List[Tuple[int, int, int, frozenset[str], bool]]]:
    """Upgrade per-bin support flags where long-read coverage depth reaches `coverage_floor`."""
    if not long_digests or gtf.n_genes == 0:
        return gene_bins

    gene_order: List[str] = []
    gene_slices: List[Tuple[int, int]] = []
    b_is: List[int] = []
    tx_sets: List[frozenset[str]] = []
    sup_flags: List[bool] = []
    starts_list: List[int] = []
    ends_list: List[int] = []
    by_cs: Dict[Tuple[str, str], List[int]] = collections.defaultdict(list)

    for gid, gloc in gtf.genes.items():
        cs = (gloc.chrom, gloc.strand)
        existing = gene_bins.get(gid)
        s_idx0 = len(starts_list)
        if existing:
            for b_i, bs, be, tx_set, is_sup in existing:
                by_cs[cs].append(len(starts_list))
                starts_list.append(bs - 1)
                ends_list.append(be)
                b_is.append(b_i)
                tx_sets.append(tx_set)
                sup_flags.append(is_sup)
        else:
            for b_i, (bs, be, tx_tup) in enumerate(_disjoin_gene_exons(gloc, exon_bin_size_bp)):
                by_cs[cs].append(len(starts_list))
                starts_list.append(bs - 1)
                ends_list.append(be)
                b_is.append(b_i)
                tx_sets.append(frozenset(tx_tup))
                sup_flags.append(False)
        s_idx1 = len(starts_list)
        if s_idx1 > s_idx0:
            gene_order.append(gid)
            gene_slices.append((s_idx0, s_idx1))

    n_rec = len(starts_list)
    if n_rec == 0:
        return gene_bins

    starts_0 = np.asarray(starts_list, dtype=np.int32)
    ends_0 = np.asarray(ends_list, dtype=np.int32)
    del starts_list, ends_list
    widths = (ends_0 - starts_0).astype(np.float64)
    by_cs_arr = {cs: np.asarray(idxs, dtype=np.int32) for cs, idxs in by_cs.items()}
    del by_cs

    max_lr_reads = np.zeros(n_rec, dtype=np.float64)
    for dig_ref in long_digests:
        dig = open_digest(dig_ref, load_rle=True, load_sjs=False, load_ends=False)
        rlen = max(1.0, float(dig.mean_read_length))
        for cs, idx_arr in by_cs_arr.items():
            rle = dig.rle_by_cs.get(cs)
            if rle is None:
                continue
            areas = query_rle_intervals_area(
                rle[0], rle[1], rle[2], rle[3], starts_0[idx_arr], ends_0[idx_arr]
            )
            eff_span = np.maximum(1.0, np.minimum(widths[idx_arr], rlen))
            counts = areas / eff_span
            max_lr_reads[idx_arr] = np.maximum(max_lr_reads[idx_arr], counts)
        del dig

    floor = float(coverage_floor)
    lr_pass = (max_lr_reads >= floor).tolist()
    s1_list = (starts_0 + 1).tolist()
    e1_list = ends_0.tolist()

    augmented: Dict[str, List[Tuple[int, int, int, frozenset[str], bool]]] = {}
    for gid, (b0, b1) in zip(gene_order, gene_slices):
        augmented[gid] = [
            (b_is[k], s1_list[k], e1_list[k], tx_sets[k], bool(sup_flags[k] or lr_pass[k]))
            for k in range(b0, b1)
        ]
    return augmented


def prune_transcriptome_against_evidence(
    gtf: TranscriptomeGTF,
    digests: Sequence[DigestInput],
    sample_conditions: Dict[str, str],
    eb_result: Optional[ExonBinSupportResult] = None,
    protect_guides: bool = False,
    exon_bin_size_bp: int = 100,
    intron_bin_size_bp: int = 300,
    fdr: float = 0.05,
    coverage_floor: float = 2.0,
    intronic_mad_factor: float = 1.5,
    prior_var: float = 2.0,
    disp_slope: float = 5.0,
    disp_intercept: float = 0.01,
    min_condition_replicate_frac: float = 0.50,
    min_unique_sj_reads: int = 2,
    min_gene_sj_for_unique_prune: int = 15,
    collapse_contained_subchains: bool = True,
    unexpressed_genes: str = "keep_canonical",
    reference_gtf: Optional[TranscriptomeGTF] = None,
    catalog_gtf: Optional[TranscriptomeGTF] = None,
    fasta_path: Optional[str | Path] = None,
    filter_novel_splice_artifacts: bool = True,
    min_novel_intron_bp: int = 25,
    min_short_read_sj_rescue: int = 3,
    long_digests: Sequence[DigestInput] = (),
    out_active_gene_ids: Optional[Set[str]] = None,
    build_bins_df: bool = True,
    stream_bins_tsv: Optional[str | Path] = None,
    ref_splice_index: Optional[ReferenceSpliceIndex] = None,
) -> Tuple[TranscriptomeGTF, pd.DataFrame, ExonBinSupportResult]:
    """Prune unsupported isoforms and trim pre-mRNA terminal overhangs across a multi-sample cohort."""
    if eb_result is None:
        eb_result = evaluate_cohort_intronic_background(
            gtf=gtf,
            digests=digests,
            sample_conditions=sample_conditions,
            exon_bin_size_bp=exon_bin_size_bp,
            intron_bin_size_bp=intron_bin_size_bp,
            fdr=fdr,
            coverage_floor=coverage_floor,
            intronic_mad_factor=intronic_mad_factor,
            prior_var=prior_var,
            disp_slope=disp_slope,
            disp_intercept=disp_intercept,
            min_condition_replicate_frac=min_condition_replicate_frac,
            build_bins_df=build_bins_df,
            stream_bins_tsv=stream_bins_tsv,
        )

    eff_gene_bins = _augment_gene_bins_with_long_reads(
        gtf=gtf,
        gene_bins=eb_result.gene_bins,
        long_digests=long_digests,
        exon_bin_size_bp=exon_bin_size_bp,
        coverage_floor=coverage_floor,
    )

    # Restrict SJ dictionary aggregation strictly to introns present in `gtf` (~380k vs millions of noisy BAM SJs)
    gtf_introns_by_cs: Dict[Tuple[str, str], Set[Tuple[int, int]]] = collections.defaultdict(set)
    gene_introns_by_gid: Dict[str, Set[Tuple[int, int]]] = {}
    gene_adj_pairs_by_gid: Dict[str, Set[Tuple[Tuple[int, int], Tuple[int, int]]]] = {}
    for gid, gloc in gtf.genes.items():
        g_intrs: Set[Tuple[int, int]] = set()
        g_pairs: Set[Tuple[Tuple[int, int], Tuple[int, int]]] = set()
        for tx in gloc.transcripts:
            if tx.is_multi_exon:
                g_intrs.update(tx.introns)
                gtf_introns_by_cs[(tx.chrom, tx.strand)].update(tx.introns)
                if len(tx.introns) >= 2:
                    for k_i in range(len(tx.introns) - 1):
                        g_pairs.add((tx.introns[k_i], tx.introns[k_i + 1]))
        if g_intrs:
            gene_introns_by_gid[gid] = g_intrs
        if g_pairs:
            gene_adj_pairs_by_gid[gid] = g_pairs

    # Aggregate max single-sample unique (short-read) and unique+mm spliced reads per intron across SR + LR,
    # and identify internal exons whose upstream & downstream splice junctions are co-supported in the same sample.
    sj_uniq_max_by_intron: Dict[Tuple[str, int, int, str], float] = collections.defaultdict(float)
    sj_max_by_intron: Dict[Tuple[str, int, int, str], float] = collections.defaultdict(float)
    sj_sum_by_intron: Dict[Tuple[str, int, int, str], float] = collections.defaultdict(float)
    lr_sj_sum_by_intron: Dict[Tuple[str, int, int, str], float] = collections.defaultdict(float)
    confirmed_adj_pairs: Set[Tuple[str, Tuple[int, int], Tuple[int, int]]] = set()
    min_uniq_req = float(max(1, int(min_unique_sj_reads)))
    min_flank_tot = float(max(int(min_unique_sj_reads), int(min_short_read_sj_rescue)))

    for dig_ref in digests:
        dig = open_digest(dig_ref, load_rle=False, load_sjs=True, load_ends=False)
        sample_tot: Dict[Tuple[str, int, int, str], float] = collections.defaultdict(float)
        sample_uniq: Dict[Tuple[str, int, int, str], float] = collections.defaultdict(float)
        dig.accumulate_sjs(
            tot_max_map=sample_tot,
            uniq_max_map=sample_uniq,
            whitelist_by_cs=gtf_introns_by_cs,
        )
        for k_sj, tot_v in sample_tot.items():
            if tot_v > sj_max_by_intron[k_sj]:
                sj_max_by_intron[k_sj] = tot_v
            sj_sum_by_intron[k_sj] += tot_v
        for k_sj, u_v in sample_uniq.items():
            if u_v > sj_uniq_max_by_intron[k_sj]:
                sj_uniq_max_by_intron[k_sj] = u_v

        for gid, pairs in gene_adj_pairs_by_gid.items():
            gloc = gtf.genes[gid]
            c_g, st_g = gloc.chrom, gloc.strand
            g_max_tot = max(
                (sample_tot.get((c_g, js, je, st_g), 0.0) for js, je in gene_introns_by_gid[gid]),
                default=0.0,
            )
            if g_max_tot < min_flank_tot:
                continue
            rel_req = max(min_flank_tot, 0.01 * g_max_tot)
            for il, ir in pairs:
                if (gid, il, ir) in confirmed_adj_pairs:
                    continue
                if (
                    sample_uniq.get((c_g, il[0], il[1], st_g), 0.0) >= min_uniq_req
                    and sample_uniq.get((c_g, ir[0], ir[1], st_g), 0.0) >= min_uniq_req
                    and sample_tot.get((c_g, il[0], il[1], st_g), 0.0) >= rel_req
                    and sample_tot.get((c_g, ir[0], ir[1], st_g), 0.0) >= rel_req
                ):
                    confirmed_adj_pairs.add((gid, il, ir))
        del sample_tot, sample_uniq, dig

    for dig_ref in long_digests:
        dig = open_digest(dig_ref, load_rle=False, load_sjs=True, load_ends=False)
        dig.accumulate_sjs(
            tot_max_map=sj_max_by_intron,
            tot_sum_map=sj_sum_by_intron,
            whitelist_by_cs=gtf_introns_by_cs,
        )
        dig.accumulate_sjs(
            tot_sum_map=lr_sj_sum_by_intron,
            whitelist_by_cs=gtf_introns_by_cs,
        )
        del dig
    del gtf_introns_by_cs, gene_introns_by_gid, gene_adj_pairs_by_gid

    def _tx_has_lr_chain_support(t: TranscriptModel) -> bool:
        if not long_digests or not t.is_multi_exon:
            return False
        vals = [lr_sj_sum_by_intron.get((t.chrom, js, je, t.strand), 0.0) for js, je in t.introns]
        if not all(v >= 1.0 for v in vals):
            return False
        return len(t.introns) >= 2 or sum(vals) >= float(min_unique_sj_reads)

    ref_splice_idx = (
        ref_splice_index
        if (filter_novel_splice_artifacts and ref_splice_index is not None)
        else (
            ReferenceSpliceIndex.build(reference_gtf, catalog_gtf)
            if (filter_novel_splice_artifacts and (reference_gtf is not None or catalog_gtf is not None))
            else None
        )
    )
    fa_art = (
        pyfaidx.Fasta(str(fasta_path), as_raw=True, sequence_always_upper=True)
        if (ref_splice_idx is not None and fasta_path is not None and Path(fasta_path).exists())
        else None
    )

    novel_artifact_by_tid: Dict[str, str] = {}
    if ref_splice_idx is not None:
        try:
            for tx in gtf.iter_transcripts():
                if tx.is_multi_exon and str(tx.extra_attrs.get("cleaner_origin", "")).startswith(
                    "stringtie_novel"
                ):
                    art = screen_novel_transcript_splice_artifacts(
                        chrom=tx.chrom,
                        strand=tx.strand,
                        introns=tx.introns,
                        ref_index=ref_splice_idx,
                        fasta=fa_art,
                        sj_unique_by_intron=sj_uniq_max_by_intron if digests else None,
                        min_novel_intron_bp=min_novel_intron_bp,
                        min_short_read_sj_rescue=min_short_read_sj_rescue,
                    )
                    if art is not None:
                        novel_artifact_by_tid[tx.transcript_id] = art
        finally:
            if fa_art is not None:
                fa_art.close()

    new_genes: Dict[str, GeneLocus] = {}
    audit_rows: List[Dict[str, object]] = []

    for gid, gloc in gtf.genes.items():
        gbins = eff_gene_bins.get(gid, [])
        has_supported_bin = any(b[4] for b in gbins)

        gene_introns: Set[Tuple[int, int]] = {
            intr for tx in gloc.transcripts for intr in tx.introns
        }
        gene_total_sj = sum(
            sj_sum_by_intron.get((gloc.chrom, js, je, gloc.strand), 0.0)
            for js, je in gene_introns
        )
        has_lr_chain_tx = any(_tx_has_lr_chain_support(tx) for tx in gloc.transcripts)
        is_expressed = (
            has_supported_bin
            or (gene_total_sj >= float(min_unique_sj_reads))
            or has_lr_chain_tx
        )

        if not is_expressed:
            pol = unexpressed_genes.strip().lower()
            if pol == "drop":
                for tx in gloc.transcripts:
                    audit_rows.append(
                        {
                            "gene_id": gid,
                            "transcript_id": tx.transcript_id,
                            "action": "pruned",
                            "reason": "unexpressed_gene_dropped",
                            "trim_5p_bp": 0,
                            "trim_3p_bp": 0,
                        }
                    )
                continue
            if pol == "keep_all" or protect_guides:
                new_genes[gid] = gloc
                continue
            # Default: keep_canonical
            canon = gloc.canonical_transcript()
            for tx in gloc.transcripts:
                if tx.transcript_id != canon.transcript_id:
                    audit_rows.append(
                        {
                            "gene_id": gid,
                            "transcript_id": tx.transcript_id,
                            "action": "pruned",
                            "reason": "unexpressed_non_canonical",
                            "trim_5p_bp": 0,
                            "trim_3p_bp": 0,
                        }
                    )
            new_genes[gid] = GeneLocus(
                gene_id=gid,
                chrom=gloc.chrom,
                strand=gloc.strand,
                transcripts=[canon],
                gene_name=gloc.gene_name,
                gene_biotype=gloc.gene_biotype,
            )
            continue

        if out_active_gene_ids is not None:
            out_active_gene_ids.add(gid)

        # Map each transcript to its ordered bins `(bs, be, is_supported)`
        bins_for_tx: Dict[str, List[Tuple[int, int, bool]]] = collections.defaultdict(list)
        # Detect true retained-intron spans: an exon `(es, ee)` of `tx` that bridges uninterrupted
        # across a sibling transcript's splice junction `(is1, ie1)` (`es <= is1 and ie1 <= ee`),
        # rather than a spliced cassette exon sitting strictly inside a skipping intron.
        bridged_introns_by_tid: Dict[str, List[Tuple[int, int]]] = {}
        unbridged_explicit_ri_tids: Set[str] = set()
        for tx in gloc.transcripts:
            bridged: List[Tuple[int, int]] = []
            if gene_introns:
                for es, ee in tx.exons:
                    for is1, ie1 in gene_introns:
                        if es <= is1 and ie1 <= ee:
                            bridged.append((is1, ie1))
            if bridged:
                bridged_introns_by_tid[tx.transcript_id] = bridged
            elif tx.transcript_biotype == "retained_intron":
                unbridged_explicit_ri_tids.add(tx.transcript_id)

        ri_bins_for_tx: Dict[str, List[Tuple[int, int, bool]]] = collections.defaultdict(list)
        for _, bs, be, tx_set, is_sup in gbins:
            overlaps_any_intron = (
                any(is1 <= be and ie1 >= bs for is1, ie1 in gene_introns)
                if unbridged_explicit_ri_tids
                else False
            )
            for tid in tx_set:
                bins_for_tx[tid].append((bs, be, is_sup))
                b_intrs = bridged_introns_by_tid.get(tid)
                if b_intrs:
                    if any(is1 <= be and ie1 >= bs for is1, ie1 in b_intrs):
                        ri_bins_for_tx[tid].append((bs, be, is_sup))
                elif tid in unbridged_explicit_ri_tids and overlaps_any_intron:
                    ri_bins_for_tx[tid].append((bs, be, is_sup))

        def _tx_evidence_rank(t: TranscriptModel) -> Tuple[int, float, int, Tuple[int, int, int, int, int]]:
            all_sj_ok = 1
            min_sj = 1e9 if t.is_multi_exon else 0.0
            for js, je in t.introns:
                mx = sj_max_by_intron.get((t.chrom, js, je, t.strand), 0.0)
                if mx < min_unique_sj_reads:
                    all_sj_ok = 0
                if mx < min_sj:
                    min_sj = mx
            if _tx_has_lr_chain_support(t):
                all_sj_ok = 1
            sup_bp = sum(be - bs + 1 for bs, be, sup in bins_for_tx.get(t.transcript_id, ()) if sup)
            return (all_sj_ok, min_sj, sup_bp, t.canonical_priority_key())

        best_anchor = max(gloc.transcripts, key=_tx_evidence_rank)
        has_well_spliced_sibling = (
            gene_total_sj >= float(min_gene_sj_for_unique_prune)
            and any(
                tx.is_multi_exon
                and (
                    _tx_has_lr_chain_support(tx)
                    or all(
                        sj_max_by_intron.get((tx.chrom, js, je, tx.strand), 0.0) >= min_unique_sj_reads
                        for js, je in tx.introns
                    )
                )
                for tx in gloc.transcripts
            )
        )

        candidates: List[TranscriptModel] = []
        for tx in gloc.transcripts:
            is_guide = protect_guides and tx.extra_attrs.get("cleaner_origin") == "guide"
            if is_guide:
                candidates.append(tx)
                continue

            # 0. Novel splice-artifact screening (RTS, deletion micro-introns, exonic bites, unrescued non-canonical)
            art_reason = novel_artifact_by_tid.get(tx.transcript_id)
            if art_reason is not None:
                audit_rows.append(
                    {
                        "gene_id": gid,
                        "transcript_id": tx.transcript_id,
                        "action": "pruned",
                        "reason": art_reason,
                        "trim_5p_bp": 0,
                        "trim_3p_bp": 0,
                    }
                )
                continue

            lr_chain_ok = _tx_has_lr_chain_support(tx)

            # 1. Splice-junction support gate
            if tx.is_multi_exon and has_well_spliced_sibling and not lr_chain_ok:
                unsupported_sj = any(
                    sj_max_by_intron.get((tx.chrom, js, je, tx.strand), 0.0) < min_unique_sj_reads
                    for js, je in tx.introns
                )
                if unsupported_sj:
                    audit_rows.append(
                        {
                            "gene_id": gid,
                            "transcript_id": tx.transcript_id,
                            "action": "pruned",
                            "reason": "unsupported_splice_junction",
                            "trim_5p_bp": 0,
                            "trim_3p_bp": 0,
                        }
                    )
                    continue

            # 2. Unsupported internal / retained-intron exonic region gate
            tbins = bins_for_tx.get(tx.transcript_id, [])
            is_ri_candidate = (
                tx.transcript_biotype == "retained_intron"
                or bool(ri_bins_for_tx.get(tx.transcript_id))
            )
            if tbins and not any(b[2] for b in tbins) and not (lr_chain_ok and not is_ri_candidate):
                audit_rows.append(
                    {
                        "gene_id": gid,
                        "transcript_id": tx.transcript_id,
                        "action": "pruned",
                        "reason": "all_bins_below_intronic_background",
                        "trim_5p_bp": 0,
                        "trim_3p_bp": 0,
                    }
                )
                continue

            # Check retained-intron bins or internal bins between first and last splice sites
            has_bad_internal = False
            if is_ri_candidate:
                ri_list = ri_bins_for_tx.get(tx.transcript_id, [])
                # If >= 50% of the retained-intron bases fail intronic background, it's pre-mRNA noise!
                bad_ri_bp = sum(be - bs + 1 for bs, be, sup in ri_list if not sup)
                tot_ri_bp = sum(be - bs + 1 for bs, be, _ in ri_list)
                if tot_ri_bp >= 40 and bad_ri_bp >= 0.5 * tot_ri_bp:
                    has_bad_internal = True

            if not has_bad_internal and not lr_chain_ok and len(tx.exons) >= 3:
                # Evaluate each non-bridging internal exon individually; internal exons whose flanking splice
                # junctions are both strongly supported in the same sample (e.g. cassette / poison exons) are confirmed.
                bridged_list = bridged_introns_by_tid.get(tx.transcript_id, ())
                for ex_i in range(1, len(tx.exons) - 1):
                    es, ee = tx.exons[ex_i]
                    if bridged_list and any(es <= is1 and ie1 <= ee for is1, ie1 in bridged_list):
                        continue
                    intr_l = tx.introns[ex_i - 1]
                    intr_r = tx.introns[ex_i]
                    if (gid, intr_l, intr_r) in confirmed_adj_pairs:
                        continue
                    ex_bins = [(bs, be, sup) for bs, be, sup in tbins if bs >= es and be <= ee]
                    if not ex_bins:
                        continue
                    ex_len = ee - es + 1
                    bad_ex_bp = sum(be - bs + 1 for bs, be, sup in ex_bins if not sup)
                    if bad_ex_bp >= 0.5 * ex_len and bad_ex_bp >= min(
                        ex_len, max(50, exon_bin_size_bp)
                    ):
                        has_bad_internal = True
                        break

            if has_bad_internal and len(gloc.transcripts) > 1:
                audit_rows.append(
                    {
                        "gene_id": gid,
                        "transcript_id": tx.transcript_id,
                        "action": "pruned",
                        "reason": "unsupported_internal_or_retained_intron",
                        "trim_5p_bp": 0,
                        "trim_3p_bp": 0,
                    }
                )
                continue

            # 3. Terminal exon pre-mRNA overhang trimming
            trimmed_tx, t5, t3 = _trim_tx_against_bin_support(tx, tbins)
            if t5 > 0 or t3 > 0:
                audit_rows.append(
                    {
                        "gene_id": gid,
                        "transcript_id": tx.transcript_id,
                        "action": "trimmed",
                        "reason": "terminal_premRNA_overhang",
                        "trim_5p_bp": t5,
                        "trim_3p_bp": t3,
                    }
                )
            candidates.append(trimmed_tx)

        # Ensure at least 1 anchor isoform survives on every expressed gene
        if not candidates:
            trimmed_anchor, t5, t3 = _trim_tx_against_bin_support(
                best_anchor, bins_for_tx.get(best_anchor.transcript_id, [])
            )
            candidates = [trimmed_anchor]
            audit_rows.append(
                {
                    "gene_id": gid,
                    "transcript_id": best_anchor.transcript_id,
                    "action": "rescued_anchor",
                    "reason": "min_one_isoform_per_expressed_gene",
                    "trim_5p_bp": t5,
                    "trim_3p_bp": t3,
                }
            )

        # 4. Deduplicate exact structural collisions and (optionally) collapse redundant strict sub-chains
        candidates.sort(
            key=lambda t: (len(t.introns), t.canonical_priority_key(), t.spliced_length),
            reverse=True,
        )
        deduped: List[TranscriptModel] = []
        seen_hashes: Set[int] = set()
        for cand in candidates:
            h = cand.struct_hash
            if h in seen_hashes:
                audit_rows.append(
                    {
                        "gene_id": gid,
                        "transcript_id": cand.transcript_id,
                        "action": "pruned",
                        "reason": "duplicate_structure_after_trim",
                        "trim_5p_bp": 0,
                        "trim_3p_bp": 0,
                    }
                )
                continue
            is_protected = (
                (protect_guides and cand.extra_attrs.get("cleaner_origin") == "guide")
                or ("MANE_Select" in cand.tags)
            )
            if (
                collapse_contained_subchains
                and not is_protected
                and any(_is_strict_subchain_fragment(cand, kept) for kept in deduped)
            ):
                audit_rows.append(
                    {
                        "gene_id": gid,
                        "transcript_id": cand.transcript_id,
                        "action": "pruned",
                        "reason": "strict_subchain_fragment",
                        "trim_5p_bp": 0,
                        "trim_3p_bp": 0,
                    }
                )
                continue
            seen_hashes.add(h)
            deduped.append(cand)

        new_genes[gid] = GeneLocus(
            gene_id=gid,
            chrom=gloc.chrom,
            strand=gloc.strand,
            transcripts=deduped,
            gene_name=gloc.gene_name,
            gene_biotype=gloc.gene_biotype,
        )

    return (
        TranscriptomeGTF(genes=new_genes, chrom_order=gtf.chrom_order),
        pd.DataFrame(audit_rows),
        eb_result,
    )
