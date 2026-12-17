"""Conda-pure native barrier-protected transcript merger & catalog promoter (implementing StringTie v3.0.4 observed-chain policies)."""

from __future__ import annotations

import collections
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

from .cds_restore import restore_transcriptome_cds_and_metadata
from .gtf_graph import (
    STRAND_ORDER,
    GeneLocus,
    TranscriptModel,
    TranscriptomeGTF,
    load_gtf,
    merge_closed_intervals,
)


class _UnionFind:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            if ra < rb:
                self.parent[rb] = ra
            else:
                self.parent[ra] = rb


@dataclass
class _ChainObservation:
    chrom: str
    strand: str
    introns: Tuple[Tuple[int, int], ...]
    # unit_id -> (most_extended_5p, most_extended_3p)
    ends_by_file: Dict[str, Tuple[int, int]]
    origin: str = "o"  # 'o' observed, 'j' shared-intron join


def _is_more_extended_5p(cand: int, cur: int, strand: str) -> bool:
    return (cand < cur) if strand == "+" else (cand > cur)


def _is_more_extended_3p(cand: int, cur: int, strand: str) -> bool:
    return (cand > cur) if strand == "+" else (cand < cur)


def _elect_endpoint_5p(
    coords: Sequence[int], strand: str, min_sup_5p: int, slop_bp_5p: int, donor_bound: Optional[int]
) -> int:
    # Sort from MOST extended to LEAST extended
    ordered = sorted(coords) if strand == "+" else sorted(coords, reverse=True)
    k = min(max(1, int(min_sup_5p)), len(ordered))
    elected = ordered[k - 1]
    most_ext = ordered[0]
    if abs(most_ext - elected) <= slop_bp_5p:
        elected = most_ext
    if donor_bound is not None:
        if strand == "+":
            elected = min(elected, donor_bound)
        else:
            elected = max(elected, donor_bound)
    return max(1, elected)


def _elect_endpoint_3p(
    coords: Sequence[int], strand: str, min_sup_3p: int, slop_bp_3p: int, acceptor_bound: Optional[int]
) -> int:
    ordered = sorted(coords, reverse=True) if strand == "+" else sorted(coords)
    k = min(max(1, int(min_sup_3p)), len(ordered))
    elected = ordered[k - 1]
    most_ext = ordered[0]
    if abs(most_ext - elected) <= slop_bp_3p:
        elected = most_ext
    if acceptor_bound is not None:
        if strand == "+":
            elected = max(elected, acceptor_bound)
        else:
            elected = min(elected, acceptor_bound)
    return max(1, elected)


def _exons_from_introns_and_ends(
    introns: Tuple[Tuple[int, int], ...], strand: str, five_p: int, three_p: int
) -> Tuple[Tuple[int, int], ...]:
    g_start = min(five_p, three_p)
    g_end = max(five_p, three_p)
    if not introns:
        return ((g_start, g_end),)
    g_start = min(g_start, introns[0][0] - 1)
    g_end = max(g_end, introns[-1][1] + 1)
    exons: List[Tuple[int, int]] = []
    cur_s = g_start
    for is1, ie1 in introns:
        exons.append((cur_s, is1 - 1))
        cur_s = ie1 + 1
    exons.append((cur_s, g_end))
    return tuple(exons)


def _intervals_overlap_len(
    a_exons: Tuple[Tuple[int, int], ...], b_exons: Tuple[Tuple[int, int], ...]
) -> int:
    i = 0
    j = 0
    ov = 0
    while i < len(a_exons) and j < len(b_exons):
        as1, ae1 = a_exons[i]
        bs1, be1 = b_exons[j]
        if ae1 < bs1:
            i += 1
        elif be1 < as1:
            j += 1
        else:
            ov += min(ae1, be1) - max(as1, bs1) + 1
            if ae1 <= be1:
                i += 1
            else:
                j += 1
    return ov


def _build_guide_barriers(guide_gtf: Optional[TranscriptomeGTF]):
    """Build guide meta-gene exon intervals and per-gene unique coding-intron maps."""
    if guide_gtf is None or guide_gtf.n_genes == 0:
        return {}, {}, set()

    guide_chains: Set[Tuple[str, str, Tuple[Tuple[int, int], ...]]] = set()
    exons_by_cs: Dict[Tuple[str, str], List[Tuple[int, int, str, int]]] = collections.defaultdict(list)
    unique_coding_intron_owner: Dict[Tuple[str, str, str, Tuple[int, int]], str] = {}

    # Meta-genes: union same-strand guide genes whose genomic spans overlap
    genes_by_cs: Dict[Tuple[str, str], List[GeneLocus]] = collections.defaultdict(list)
    for g in guide_gtf.genes.values():
        genes_by_cs[(g.chrom, g.strand)].append(g)
        for t in g.transcripts:
            if t.is_multi_exon:
                guide_chains.add((t.chrom, t.strand, t.introns))

        # Coding intron uniqueness within gene g (for CDS-bridge check)
        coding_txs = [t for t in g.transcripts if t.cds_length > 0 and t.is_multi_exon]
        if len(coding_txs) >= 2:
            intron_to_tids: Dict[Tuple[int, int], List[str]] = collections.defaultdict(list)
            for ct in coding_txs:
                for intr in ct.introns:
                    intron_to_tids[intr].append(ct.transcript_id)
            for intr, tids in intron_to_tids.items():
                if len(tids) == 1:
                    unique_coding_intron_owner[(g.chrom, g.strand, g.gene_id, intr)] = tids[0]

    metagene_offset = 0
    for cs, glist in genes_by_cs.items():
        glist.sort(key=lambda g: (g.start, g.end, g.gene_id))
        uf = _UnionFind(len(glist))
        max_end = glist[0].end
        max_idx = 0
        for idx in range(1, len(glist)):
            if glist[idx].start <= max_end:
                uf.union(max_idx, idx)
            if glist[idx].end > max_end:
                max_end = glist[idx].end
                max_idx = idx

        ex_entries: List[Tuple[int, int, str, int]] = []
        for idx, g in enumerate(glist):
            mg_id = metagene_offset + uf.find(idx)
            g_ex = merge_closed_intervals([ex for t in g.transcripts for ex in t.exons], merge_abutting=True)
            for s1, e1 in g_ex:
                ex_entries.append((s1, e1, g.gene_id, mg_id))
        metagene_offset += len(glist)
        ex_entries.sort()
        exons_by_cs[cs] = ex_entries

    return exons_by_cs, unique_coding_intron_owner, guide_chains


def _overlapping_guide_genes(
    chrom: str,
    strand: str,
    exons: Tuple[Tuple[int, int], ...],
    guide_exons_by_cs: Dict[Tuple[str, str], List[Tuple[int, int, str, int]]],
) -> Tuple[Dict[str, int], Set[int]]:
    """Return `(gene_id -> overlap_bp, set_of_metagene_ids)` for same-strand guide exon overlaps."""
    entries = guide_exons_by_cs.get((chrom, strand))
    if not entries or not exons:
        return {}, set()
    tx_s = exons[0][0]
    tx_e = exons[-1][1]
    gene_ov: Dict[str, int] = collections.defaultdict(int)
    mg_set: Set[int] = set()

    for gs, ge, gid, mg_id in entries:
        if ge < tx_s:
            continue
        if gs > tx_e:
            break
        ov = _intervals_overlap_len(exons, ((gs, ge),))
        if ov > 0:
            gene_ov[gid] += ov
            mg_set.add(mg_id)
    return dict(gene_ov), mg_set


def merge_sample_assemblies(
    sample_gtfs: Sequence[Tuple[str, str | Path]],
    guide_gtf: Optional[TranscriptomeGTF] = None,
    catalog_gtf: Optional[TranscriptomeGTF] = None,
    fasta_path: Optional[str | Path] = None,
    min_support: Optional[int | str] = "auto",
    path_mode: str = "shared",
    min_piece_support: int = 2,
    min_support_5p: int = 2,
    min_support_3p: int = 2,
    slop_bp_5p: int = 100,
    slop_bp_3p: int = 250,
    set_overlap: float = 0.80,
    guide_policy: str = "both",
    allow_fusions: bool = False,
    allow_cds_bridges: bool = False,
    promote_from_catalog: bool = True,
    label: str = "MSTRG",
) -> Tuple[TranscriptomeGTF, pd.DataFrame]:
    """Merge per-sample StringTie assemblies with v3.0.4-style barriers, endpoint election, and catalog promotion."""
    n_files = len(sample_gtfs)
    if min_support is None or str(min_support).strip().lower() == "auto":
        eff_min_support = 2 if n_files >= 4 else 1
    else:
        eff_min_support = max(1, int(min_support))

    eff_piece_sup = min(max(1, int(min_piece_support)), max(1, n_files))
    guide_exons_by_cs, unique_coding_introns, guide_chain_set = _build_guide_barriers(guide_gtf)

    guide_by_chain: Dict[Tuple[str, str, Tuple[Tuple[int, int], ...]], List[TranscriptModel]] = (
        guide_gtf.intron_chain_index() if guide_gtf is not None else {}
    )
    catalog_by_chain: Dict[Tuple[str, str, Tuple[Tuple[int, int], ...]], List[TranscriptModel]] = (
        catalog_gtf.intron_chain_index()
        if (catalog_gtf is not None and promote_from_catalog)
        else {}
    )

    chrom_order: List[str] = list(guide_gtf.chrom_order) if guide_gtf is not None else []
    seen_chroms: Set[str] = set(chrom_order)

    chains: Dict[Tuple[str, str, Tuple[Tuple[int, int], ...]], _ChainObservation] = {}
    intron_file_support: Dict[Tuple[str, str, Tuple[int, int]], Set[str]] = collections.defaultdict(set)
    raw_sets: Dict[Tuple[str, str], List[Tuple[int, int, str, str]]] = collections.defaultdict(list)
    report_rows: List[Dict[str, object]] = []

    # 1. Load each sample GTF and enforce per-record cross-gene fusion barrier
    for unit_id, gpath in sample_gtfs:
        s_gtf = load_gtf(gpath, drop_unstranded=True, min_spliced_length=50)
        for c in s_gtf.chrom_order:
            if c not in seen_chroms:
                seen_chroms.add(c)
                chrom_order.append(c)

        for tx in s_gtf.iter_transcripts():
            is_guide_chain = tx.is_multi_exon and (tx.chrom, tx.strand, tx.introns) in guide_chain_set
            gene_ov, mg_set = _overlapping_guide_genes(
                tx.chrom, tx.strand, tx.exons, guide_exons_by_cs
            )
            if not allow_fusions and not is_guide_chain and len(mg_set) > 1:
                report_rows.append(
                    {
                        "chrom": tx.chrom,
                        "strand": tx.strand,
                        "start": tx.start,
                        "end": tx.end,
                        "event": "reject",
                        "reason": "cross_gene_fusion",
                        "unit_id": unit_id,
                        "transcript_id": tx.transcript_id,
                        "guide_genes": ",".join(sorted(gene_ov)),
                        "support": 1,
                    }
                )
                continue

            if tx.is_multi_exon:
                ckey = (tx.chrom, tx.strand, tx.introns)
                obs = chains.get(ckey)
                if obs is None:
                    obs = _ChainObservation(
                        chrom=tx.chrom,
                        strand=tx.strand,
                        introns=tx.introns,
                        ends_by_file={unit_id: (tx.five_prime_coord, tx.three_prime_coord)},
                        origin="o",
                    )
                    chains[ckey] = obs
                else:
                    cur_ends = obs.ends_by_file.get(unit_id)
                    if cur_ends is None:
                        obs.ends_by_file[unit_id] = (tx.five_prime_coord, tx.three_prime_coord)
                    else:
                        p5 = (
                            tx.five_prime_coord
                            if _is_more_extended_5p(tx.five_prime_coord, cur_ends[0], tx.strand)
                            else cur_ends[0]
                        )
                        p3 = (
                            tx.three_prime_coord
                            if _is_more_extended_3p(tx.three_prime_coord, cur_ends[1], tx.strand)
                            else cur_ends[1]
                        )
                        obs.ends_by_file[unit_id] = (p5, p3)
                for intr in tx.introns:
                    intron_file_support[(tx.chrom, tx.strand, intr)].add(unit_id)
            else:
                raw_sets[(tx.chrom, tx.strand)].append((tx.start, tx.end, unit_id, tx.transcript_id))

    # 2. Optional shared-intron partial-transfrag joining (`path_mode == "shared"`)
    if path_mode == "shared":
        chains_by_cs: Dict[Tuple[str, str], List[_ChainObservation]] = collections.defaultdict(list)
        for obs in chains.values():
            chains_by_cs[(obs.chrom, obs.strand)].append(obs)

        for (chrom, strand), cs_list in chains_by_cs.items():
            # Index chains by prefix introns for fast suffix->prefix matching
            by_first_intron: Dict[Tuple[int, int], List[_ChainObservation]] = collections.defaultdict(list)
            for obs in cs_list:
                by_first_intron[obs.introns[0]].append(obs)

            synthesized: List[_ChainObservation] = []
            for left in cs_list:
                n_l = len(left.introns)
                for k_ov in range(1, n_l + 1):
                    pivot = left.introns[n_l - k_ov]
                    for right in by_first_intron.get(pivot, ()):
                        if len(right.introns) <= k_ov:
                            continue
                        if left.introns[n_l - k_ov :] != right.introns[:k_ov]:
                            continue
                        joined_introns = left.introns + right.introns[k_ov:]
                        j_key = (chrom, strand, joined_introns)
                        if j_key in chains:
                            continue
                        # Combine 5' ends from left, 3' ends from right
                        if strand == "+":
                            five_files = left.ends_by_file
                            three_files = right.ends_by_file
                        else:
                            five_files = right.ends_by_file
                            three_files = left.ends_by_file
                        all_f = set(left.ends_by_file) | set(right.ends_by_file)
                        if len(all_f) < eff_min_support:
                            continue
                        def_5p = next(iter(five_files.values()))[0]
                        def_3p = next(iter(three_files.values()))[1]
                        j_ends = {
                            f: (
                                five_files.get(f, (def_5p, def_3p))[0],
                                three_files.get(f, (def_5p, def_3p))[1],
                            )
                            for f in all_f
                        }
                        synthesized.append(
                            _ChainObservation(
                                chrom=chrom,
                                strand=strand,
                                introns=joined_introns,
                                ends_by_file=j_ends,
                                origin="j",
                            )
                        )
            for syn in synthesized:
                j_key = (syn.chrom, syn.strand, syn.introns)
                if j_key not in chains:
                    chains[j_key] = syn

    # 3. Evaluate MET candidates: support gates, barriers, endpoint election, guide & catalog matching
    kept_genes: Dict[str, GeneLocus] = {}
    used_tx_ids: Set[str] = set()
    used_gene_ids: Set[str] = set()

    if guide_gtf is not None:
        for gid, gloc in guide_gtf.genes.items():
            copied_txs = []
            for gt in gloc.transcripts:
                extra = dict(gt.extra_attrs)
                extra.setdefault("cleaner_origin", "guide")
                extra["class_code"] = "="
                copied = TranscriptModel(
                    transcript_id=gt.transcript_id,
                    gene_id=gt.gene_id,
                    chrom=gt.chrom,
                    strand=gt.strand,
                    exons=gt.exons,
                    source=gt.source,
                    gene_name=gt.gene_name,
                    gene_biotype=gt.gene_biotype,
                    transcript_name=gt.transcript_name,
                    transcript_biotype=gt.transcript_biotype,
                    tags=gt.tags,
                    cds_genomic_range=gt.cds_genomic_range,
                    cds_initial_phase=gt.cds_initial_phase,
                    extra_attrs=extra,
                )
                copied_txs.append(copied)
                used_tx_ids.add(copied.transcript_id)
            kept_genes[gid] = GeneLocus(
                gene_id=gid,
                chrom=gloc.chrom,
                strand=gloc.strand,
                transcripts=copied_txs,
                gene_name=gloc.gene_name,
                gene_biotype=gloc.gene_biotype,
            )
            used_gene_ids.add(gid)

    generated_mets: List[Tuple[TranscriptModel, int, int]] = []  # (tx, path_sup, piece_sup)

    for ckey, obs in chains.items():
        chrom, strand, introns = ckey
        path_sup = len(obs.ends_by_file) if obs.origin == "o" else 0
        total_sup = len(obs.ends_by_file)
        piece_sup = min(
            len(intron_file_support.get((chrom, strand, intr), ())) for intr in introns
        )

        # Support policy check (catalog matches get rescued if piece_sup >= 1)
        in_catalog = ckey in catalog_by_chain
        in_guide = ckey in guide_by_chain

        passes_support = False
        if in_guide:
            passes_support = True
        elif path_mode == "direct":
            passes_support = path_sup >= eff_min_support
        elif path_mode == "replicated":
            passes_support = piece_sup >= eff_piece_sup and total_sup >= eff_min_support
        else:  # shared
            passes_support = (total_sup >= eff_min_support and piece_sup >= 1) or (
                in_catalog and total_sup >= 1
            )

        if not passes_support:
            report_rows.append(
                {
                    "chrom": chrom,
                    "strand": strand,
                    "start": introns[0][0],
                    "end": introns[-1][1],
                    "event": "reject",
                    "reason": "minimum_support",
                    "unit_id": "*",
                    "transcript_id": "",
                    "guide_genes": "",
                    "support": total_sup,
                }
            )
            continue

        donor_bound = introns[0][0] - 1 if strand == "+" else introns[-1][1] + 1
        acc_bound = introns[-1][1] + 1 if strand == "+" else introns[0][0] - 1
        elected_5p = _elect_endpoint_5p(
            [v[0] for v in obs.ends_by_file.values()],
            strand,
            min_support_5p,
            slop_bp_5p,
            donor_bound,
        )
        elected_3p = _elect_endpoint_3p(
            [v[1] for v in obs.ends_by_file.values()],
            strand,
            min_support_3p,
            slop_bp_3p,
            acc_bound,
        )
        exons = _exons_from_introns_and_ends(introns, strand, elected_5p, elected_3p)

        gene_ov, mg_set = _overlapping_guide_genes(chrom, strand, exons, guide_exons_by_cs)
        if not allow_fusions and not in_guide and len(mg_set) > 1:
            report_rows.append(
                {
                    "chrom": chrom,
                    "strand": strand,
                    "start": exons[0][0],
                    "end": exons[-1][1],
                    "event": "reject",
                    "reason": "cross_gene_fusion",
                    "unit_id": "*",
                    "transcript_id": "",
                    "guide_genes": ",".join(sorted(gene_ov)),
                    "support": total_sup,
                }
            )
            continue

        host_gid = max(gene_ov.items(), key=lambda kv: kv[1])[0] if gene_ov else ""

        # CDS-bridge barrier check on novel intra-gene splice combinations
        if (
            not allow_cds_bridges
            and not in_guide
            and not in_catalog
            and host_gid
            and path_sup < max(2, eff_min_support)
        ):
            owners = {
                unique_coding_introns[(chrom, strand, host_gid, intr)]
                for intr in introns
                if (chrom, strand, host_gid, intr) in unique_coding_introns
            }
            if len(owners) > 1:
                report_rows.append(
                    {
                        "chrom": chrom,
                        "strand": strand,
                        "start": exons[0][0],
                        "end": exons[-1][1],
                        "event": "reject",
                        "reason": "cds_bridge",
                        "unit_id": "*",
                        "transcript_id": "",
                        "guide_genes": host_gid,
                        "support": total_sup,
                    }
                )
                continue

        # Same-chain guide endpoint handling
        if in_guide:
            g_matches = guide_by_chain[ckey]
            best_g = max(g_matches, key=lambda t: t.canonical_priority_key())
            ov_5p = (
                (best_g.five_prime_coord - elected_5p)
                if strand == "+"
                else (elected_5p - best_g.five_prime_coord)
            )
            ov_3p = (
                (elected_3p - best_g.three_prime_coord)
                if strand == "+"
                else (best_g.three_prime_coord - elected_3p)
            )
            if guide_policy == "reference" or (ov_5p <= slop_bp_5p and ov_3p <= slop_bp_3p):
                continue
            if guide_policy == "best" and total_sup >= 2:
                # Update guide transcript ends directly if CDS remains valid
                gloc = kept_genes[best_g.gene_id]
                for idx_t, gt in enumerate(gloc.transcripts):
                    if gt.transcript_id == best_g.transcript_id:
                        updated = gt.with_updated_ends(
                            new_five_prime=elected_5p if ov_5p > slop_bp_5p else None,
                            new_three_prime=elected_3p if ov_3p > slop_bp_3p else None,
                            extra_updates={"cleaner_origin": "guide_end_updated"},
                        )
                        if gt.cds_length == 0 or updated.cds_length == gt.cds_length:
                            gloc.transcripts[idx_t] = updated
                continue
            # guide_policy == "both": emit endpoint variant alongside unchanged guide

        # Promote from catalog_gtf when exact intron chain matches!
        if in_catalog:
            cat_matches = sorted(
                catalog_by_chain[ckey],
                key=lambda t: t.canonical_priority_key(),
                reverse=True,
            )
            cat_best = cat_matches[0]
            cand_tid = cat_best.transcript_id
            if cand_tid in used_tx_ids:
                sfx = 2
                while f"{cand_tid}_v{sfx}" in used_tx_ids:
                    sfx += 1
                cand_tid = f"{cand_tid}_v{sfx}"
            target_gid = host_gid or cat_best.gene_id

            # Ensure elected ends do not clip the catalog transcript's verified CDS!
            fin_5p = elected_5p
            fin_3p = elected_3p
            if cat_best.cds_genomic_range is not None:
                cs, ce = cat_best.cds_genomic_range
                if strand == "+":
                    fin_5p = min(fin_5p, cs)
                    fin_3p = max(fin_3p, ce)
                else:
                    fin_5p = max(fin_5p, ce)
                    fin_3p = min(fin_3p, cs)

            promoted = cat_best.with_updated_ends(
                new_five_prime=fin_5p,
                new_three_prime=fin_3p,
                new_id=cand_tid,
                extra_updates={
                    "cleaner_origin": "catalog_promoted",
                    "catalog_id": cat_best.transcript_id,
                    "merge_support": str(total_sup),
                    "merge_path_support": str(path_sup),
                    "merge_piece_support": str(piece_sup),
                    "class_code": "=",
                },
            )
            promoted.gene_id = target_gid
            generated_mets.append((promoted, max(1, path_sup), max(1, piece_sup)))
            continue

        # Truly novel intron chain
        cand_tx = TranscriptModel(
            transcript_id="__PENDING__",
            gene_id=host_gid,
            chrom=chrom,
            strand=strand,
            exons=exons,
            source="AnnotationCleaner",
            transcript_biotype="novel_spliced",
            extra_attrs={
                "cleaner_origin": "stringtie_novel",
                "merge_origin": obs.origin,
                "merge_support": str(total_sup),
                "merge_path_support": str(path_sup),
                "merge_piece_support": str(piece_sup),
                "class_code": "j" if host_gid else "u",
            },
        )
        generated_mets.append((cand_tx, path_sup, piece_sup))

    # 4. Absorb redundant generated MET fragments contained inside guides or better-supported containers
    generated_mets.sort(
        key=lambda item: (-len(item[0].introns), -item[1], item[0].start, item[0].end)
    )
    retained_containers_by_cs: Dict[Tuple[str, str], List[Tuple[TranscriptModel, int]]] = (
        collections.defaultdict(list)
    )
    for gloc in kept_genes.values():
        for gt in gloc.transcripts:
            if gt.is_multi_exon:
                retained_containers_by_cs[(gt.chrom, gt.strand)].append((gt, 10**6))

    surviving_mets: List[TranscriptModel] = []
    for cand, p_sup, pc_sup in generated_mets:
        is_absorbed = False
        n_ci = len(cand.introns)
        for cont, cont_piece_sup in retained_containers_by_cs[(cand.chrom, cand.strand)]:
            n_ki = len(cont.introns)
            if n_ki < n_ci:
                continue
            if n_ki == n_ci:
                if cont.exons == cand.exons:
                    is_absorbed = True
                    break
                continue
            # Check contiguous sub-chain containment
            if cont_piece_sup < p_sup and cand.extra_attrs.get("cleaner_origin") == "catalog_promoted":
                continue
            if cont_piece_sup < p_sup:
                continue
            first_intr = cand.introns[0]
            for start_i in range(n_ki - n_ci + 1):
                if cont.introns[start_i] == first_intr and cont.introns[start_i : start_i + n_ci] == cand.introns:
                    # Verify terminal exons of fragment fit within container's corresponding exons
                    cont_ex_first = cont.exons[start_i]
                    cont_ex_last = cont.exons[start_i + n_ci]
                    if cand.exons[0][0] >= cont_ex_first[0] and cand.exons[-1][1] <= cont_ex_last[1]:
                        is_absorbed = True
                        break
            if is_absorbed:
                break

        if is_absorbed:
            report_rows.append(
                {
                    "chrom": cand.chrom,
                    "strand": cand.strand,
                    "start": cand.start,
                    "end": cand.end,
                    "event": "absorb",
                    "reason": "contained_fragment",
                    "unit_id": "*",
                    "transcript_id": cand.transcript_id,
                    "guide_genes": cand.gene_id,
                    "support": p_sup,
                }
            )
            continue

        surviving_mets.append(cand)
        retained_containers_by_cs[(cand.chrom, cand.strand)].append((cand, pc_sup))

    # 5. Single-Exon Transcript (SET) reciprocal-overlap clustering & MET exon overlap filter
    all_met_exons_by_cs: Dict[Tuple[str, str], List[Tuple[int, int]]] = collections.defaultdict(list)
    for gloc in kept_genes.values():
        for gt in gloc.transcripts:
            all_met_exons_by_cs[(gt.chrom, gt.strand)].extend(gt.exons)
    for sm in surviving_mets:
        all_met_exons_by_cs[(sm.chrom, sm.strand)].extend(sm.exons)
    for cs in all_met_exons_by_cs:
        all_met_exons_by_cs[cs] = list(
            merge_closed_intervals(all_met_exons_by_cs[cs], merge_abutting=True)
        )

    surviving_sets: List[TranscriptModel] = []
    for (chrom, strand), s_list in raw_sets.items():
        if not s_list:
            continue
        s_list.sort()
        n_s = len(s_list)
        uf_s = _UnionFind(n_s)
        for i in range(n_s):
            s_i, e_i, _, _ = s_list[i]
            len_i = e_i - s_i + 1
            for j in range(i + 1, n_s):
                s_j, e_j, _, _ = s_list[j]
                if s_j > e_i:
                    break
                ov = min(e_i, e_j) - max(s_i, s_j) + 1
                len_j = e_j - s_j + 1
                if ov >= set_overlap * len_i and ov >= set_overlap * len_j:
                    uf_s.union(i, j)

        clusters: Dict[int, List[Tuple[int, int, str]]] = collections.defaultdict(list)
        for idx, (s1, e1, uid, _) in enumerate(s_list):
            clusters[uf_s.find(idx)].append((s1, e1, uid))

        met_ex = tuple(all_met_exons_by_cs.get((chrom, strand), ()))
        for members in clusters.values():
            by_f: Dict[str, Tuple[int, int]] = {}
            for s1, e1, uid in members:
                cur = by_f.get(uid)
                if cur is None:
                    by_f[uid] = (s1, e1)
                else:
                    by_f[uid] = (min(cur[0], s1), max(cur[1], e1))
            if len(by_f) < eff_min_support:
                continue
            starts = [v[0] for v in by_f.values()]
            ends = [v[1] for v in by_f.values()]
            el_start = _elect_endpoint_5p(starts, "+", min_support_5p, slop_bp_5p, None)
            el_end = _elect_endpoint_3p(ends, "+", min_support_3p, slop_bp_3p, None)
            if el_end - el_start + 1 < 200:
                continue
            if met_ex and _intervals_overlap_len(((el_start, el_end),), met_ex) > 0:
                continue
            surviving_sets.append(
                TranscriptModel(
                    transcript_id="__PENDING__",
                    gene_id="",
                    chrom=chrom,
                    strand=strand,
                    exons=((el_start, el_end),),
                    source="AnnotationCleaner",
                    transcript_biotype="novel_single_exon",
                    extra_attrs={
                        "cleaner_origin": "stringtie_novel_set",
                        "merge_support": str(len(by_f)),
                        "class_code": "u",
                    },
                )
            )

    # 6. Assign clean deterministic gene_ids & transcript_ids (preserving host guide gene_id for intra-gene novels!)
    all_new = surviving_mets + surviving_sets
    chrom_rank = {c: i for i, c in enumerate(chrom_order)}
    all_new.sort(
        key=lambda t: (
            chrom_rank.get(t.chrom, 10**9),
            t.chrom,
            t.start,
            t.end,
            STRAND_ORDER.get(t.strand, 2),
        )
    )

    host_attached: List[TranscriptModel] = []
    intergenic_by_cs: Dict[Tuple[str, str], List[TranscriptModel]] = collections.defaultdict(list)
    for tx in all_new:
        if tx.gene_id and tx.gene_id in kept_genes:
            host_attached.append(tx)
        elif tx.gene_id:
            # Catalog-promoted gene not present in minimal guide
            host_attached.append(tx)
        else:
            intergenic_by_cs[(tx.chrom, tx.strand)].append(tx)

    novel_tx_counters: Dict[str, int] = collections.defaultdict(int)
    for tx in host_attached:
        gid = tx.gene_id
        if gid not in kept_genes:
            kept_genes[gid] = GeneLocus(
                gene_id=gid,
                chrom=tx.chrom,
                strand=tx.strand,
                transcripts=[],
                gene_name=tx.gene_name,
                gene_biotype=tx.gene_biotype,
            )
            used_gene_ids.add(gid)
        if tx.transcript_id == "__PENDING__" or tx.transcript_id in used_tx_ids:
            while True:
                novel_tx_counters[gid] += 1
                cand_tid = f"{gid}.novel{novel_tx_counters[gid]}"
                if cand_tid not in used_tx_ids:
                    break
            tx.transcript_id = cand_tid
        used_tx_ids.add(tx.transcript_id)
        tx.gene_name = tx.gene_name or kept_genes[gid].gene_name
        tx.gene_biotype = tx.gene_biotype or kept_genes[gid].gene_biotype
        kept_genes[gid].transcripts.append(tx)

    # Cluster overlapping intergenic novel transcripts into `<label>.<N>` loci
    next_gno = 1
    for (chrom, strand), ig_list in sorted(
        intergenic_by_cs.items(),
        key=lambda kv: (chrom_rank.get(kv[0][0], 10**9), kv[0][0], STRAND_ORDER.get(kv[0][1], 2)),
    ):
        ig_list.sort(key=lambda t: (t.start, t.end))
        uf_ig = _UnionFind(len(ig_list))
        for i in range(len(ig_list)):
            for j in range(i + 1, len(ig_list)):
                if ig_list[j].start > ig_list[i].end:
                    break
                if _intervals_overlap_len(ig_list[i].exons, ig_list[j].exons) > 0:
                    uf_ig.union(i, j)
        comps: Dict[int, List[TranscriptModel]] = collections.defaultdict(list)
        for idx, t in enumerate(ig_list):
            comps[uf_ig.find(idx)].append(t)

        for members in comps.values():
            while f"{label}.{next_gno}" in used_gene_ids:
                next_gno += 1
            gid = f"{label}.{next_gno}"
            next_gno += 1
            used_gene_ids.add(gid)
            for idx_m, t in enumerate(members, 1):
                t.gene_id = gid
                tid = f"{gid}.{idx_m}"
                while tid in used_tx_ids:
                    idx_m += 1
                    tid = f"{gid}.{idx_m}"
                t.transcript_id = tid
                used_tx_ids.add(tid)
            kept_genes[gid] = GeneLocus(
                gene_id=gid,
                chrom=chrom,
                strand=strand,
                transcripts=members,
            )

    merged_gtf = TranscriptomeGTF(genes=kept_genes, chrom_order=chrom_order)
    merged_gtf = restore_transcriptome_cds_and_metadata(
        merged_gtf,
        guide_gtf=guide_gtf,
        catalog_gtf=catalog_gtf if promote_from_catalog else None,
        fasta_path=fasta_path,
    )
    report_df = pd.DataFrame(report_rows)
    return merged_gtf, report_df
