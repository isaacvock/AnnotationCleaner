"""Symmetric fastq2EZbakR-inspired 5'-TSS and 3'-CPAS peak caller with chemistry-specific long-read 3'-end rules."""

from __future__ import annotations

import collections
from dataclasses import dataclass, field
import math
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
import pyfaidx
import pysam

from .bam_digest import SampleBamDigest, _count_softclip_end_features
from .gtf_graph import GeneLocus, TranscriptomeGTF


CANONICAL_CPA_MOTIFS = ("AATAAA", "ATTAAA")
VARIANT_CPA_MOTIFS = (
    "TATAAA",
    "AGTAAA",
    "AAGAAA",
    "AATATA",
    "AATACA",
    "CATAAA",
    "GATAAA",
    "AATGAA",
    "ACTAAA",
    "AATAGA",
)
RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
ALLOWED_LR_CHEMISTRIES = ("auto", "ont_drna", "isoseq", "ont_cdna")


@dataclass
class CalledEndPeak:
    """One verified 5'-TSS or 3'-CPAS cluster attributed to a gene locus."""

    peak_id: str
    gene_id: str
    chrom: str
    strand: str
    kind: str  # 'TSS' or 'CPAS'
    cluster_start: int
    cluster_end: int
    summit_pos: int
    anchor_pos: int
    total_reads: int
    tagged_reads: int
    max_cond_usage: float
    is_annotated: bool
    motif_tier: int
    false_priming_flag: bool
    sample_counts: Dict[str, int] = field(default_factory=dict)
    assay_source: str = "end_seq"  # 'end_seq', 'long_rna', or 'both'
    end_seq_reads: int = 0
    long_read_reads: int = 0


@dataclass
class EndPeakCatalog:
    """Collection of verified 5'-TSS and 3'-CPAS peaks plus direct physical end->intron/chain read links."""

    tss_by_gene: Dict[str, List[CalledEndPeak]]
    cpas_by_gene: Dict[str, List[CalledEndPeak]]
    # Terminal intron links: (chrom, strand, kind in {'TSS','CPAS'}, pos_bin_50bp) -> {(j_start_1b, j_end_1b): count}
    direct_intron_links: Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]]
    all_peaks_df: pd.DataFrame
    # Full multi-intron chain links from long reads:
    # (chrom, strand, kind in {'TSS','CPAS'}, pos_bin_50bp) -> {((js1, je1), ...): count}
    direct_chain_links: Dict[
        Tuple[str, str, str, int], Dict[Tuple[Tuple[int, int], ...], int]
    ] = field(default_factory=dict)

    def write_stringtie_ptf(self, output_path: str | Path) -> None:
        """Write 4-column StringTie `--ptf` table (`chrom\tcoord\tstrand\ttype`)."""
        p = Path(output_path)
        p.parent.mkdir(parents=True, exist_ok=True)
        rows: List[Tuple[str, int, str, str]] = []
        for plist in self.tss_by_gene.values():
            for pk in plist:
                rows.append((pk.chrom, pk.anchor_pos, pk.strand, "TSS"))
        for plist in self.cpas_by_gene.values():
            for pk in plist:
                rows.append((pk.chrom, pk.anchor_pos, pk.strand, "CPAS"))
        rows = sorted(set(rows), key=lambda x: (x[0], x[1], x[2], x[3]))
        with p.open("w", encoding="utf-8", newline="\n") as fh:
            for chrom, pos, st, ftype in rows:
                fh.write(f"{chrom}\t{pos}\t{st}\t{ftype}\n")

    def write_end_features_gtf(self, output_path: str | Path) -> None:
        """Write `TSS` and `3UTR` peak intervals GTF compatible with fastq2EZbakR."""
        p = Path(output_path)
        p.parent.mkdir(parents=True, exist_ok=True)
        records = []
        for plist in self.tss_by_gene.values():
            for pk in plist:
                records.append(
                    (
                        pk,
                        "TSS",
                        f'gene_id "{pk.gene_id}"; tss_id "{pk.peak_id}"; summit "{pk.summit_pos}"; assay_source "{pk.assay_source}";',
                    )
                )
        for plist in self.cpas_by_gene.values():
            for pk in plist:
                records.append(
                    (
                        pk,
                        "3UTR",
                        f'gene_id "{pk.gene_id}"; utr_id "{pk.peak_id}"; summit "{pk.summit_pos}"; assay_source "{pk.assay_source}";',
                    )
                )
        records.sort(key=lambda item: (item[0].chrom, item[0].cluster_start, item[0].cluster_end))
        with p.open("w", encoding="utf-8", newline="\n") as fh:
            for pk, feat_type, attr_s in records:
                fh.write(
                    f"{pk.chrom}\tAnnotationCleaner\t{feat_type}\t{pk.cluster_start}\t{pk.cluster_end}\t"
                    f"{pk.total_reads}\t{pk.strand}\t.\t{attr_s}\n"
                )

    def save_json(self, output_path: str | Path) -> None:
        import json
        from dataclasses import asdict

        p = Path(output_path)
        p.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "tss_by_gene": {
                g: [asdict(pk) for pk in plist] for g, plist in self.tss_by_gene.items()
            },
            "cpas_by_gene": {
                g: [asdict(pk) for pk in plist] for g, plist in self.cpas_by_gene.items()
            },
            "direct_intron_links": [
                {
                    "key": list(k),
                    "introns": [[is1, ie1, cnt] for (is1, ie1), cnt in imap.items()],
                }
                for k, imap in self.direct_intron_links.items()
            ],
            "direct_chain_links": [
                {
                    "key": list(k),
                    "chains": [
                        {"chain": [[is1, ie1] for is1, ie1 in ch], "count": cnt}
                        for ch, cnt in cmap.items()
                    ],
                }
                for k, cmap in self.direct_chain_links.items()
            ],
        }
        p.write_text(json.dumps(payload), encoding="utf-8")

    @classmethod
    def load_json(cls, input_path: str | Path) -> "EndPeakCatalog":
        import json

        data = json.loads(Path(input_path).read_text(encoding="utf-8"))
        tss = {
            g: [CalledEndPeak(**d) for d in plist]
            for g, plist in data.get("tss_by_gene", {}).items()
        }
        cpas = {
            g: [CalledEndPeak(**d) for d in plist]
            for g, plist in data.get("cpas_by_gene", {}).items()
        }
        dlinks: Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]] = {}
        for item in data.get("direct_intron_links", []):
            k = item["key"]
            ktup = (str(k[0]), str(k[1]), str(k[2]), int(k[3]))
            dlinks[ktup] = {(int(x[0]), int(x[1])): int(x[2]) for x in item["introns"]}

        clinks: Dict[Tuple[str, str, str, int], Dict[Tuple[Tuple[int, int], ...], int]] = {}
        for item in data.get("direct_chain_links", []):
            k = item["key"]
            ktup = (str(k[0]), str(k[1]), str(k[2]), int(k[3]))
            clinks[ktup] = {
                tuple((int(pair[0]), int(pair[1])) for pair in c_obj["chain"]): int(c_obj["count"])
                for c_obj in item.get("chains", [])
            }

        rows = [
            {k: v for k, v in pk.__dict__.items() if k != "sample_counts"}
            for plist in list(tss.values()) + list(cpas.values())
            for pk in plist
        ]
        return cls(
            tss_by_gene=tss,
            cpas_by_gene=cpas,
            direct_intron_links=dlinks,
            all_peaks_df=pd.DataFrame(rows),
            direct_chain_links=clinks,
        )


def resolve_long_read_chemistry(
    configured_chemistry: str,
    sample_preset: str,
    total_3p_reads: int,
    tagged_3p_reads: int,
) -> str:
    """Resolve effective long-read chemistry (`'ont_drna'`, `'isoseq'`, or `'ont_cdna'`) for one sample."""
    chem = (configured_chemistry or "auto").strip().lower()
    if chem in ("ont_drna", "isoseq", "ont_cdna"):
        return chem
    preset = (sample_preset or "").strip().lower()
    if preset == "ont_drna":
        return "ont_drna"
    if preset in ("splice:hq", "splice_hq", "isoseq"):
        return "isoseq"
    if total_3p_reads > 0 and tagged_3p_reads >= 0.25 * total_3p_reads:
        return "ont_drna"
    return "ont_cdna"


def _fetch_tx_oriented_window(
    fasta: pyfaidx.Fasta,
    chrom: str,
    strand: str,
    site_1b: int,
    rel_upstream: int,
    rel_downstream: int,
) -> str:
    """Fetch transcript-oriented sequence `[site - rel_upstream, site + rel_downstream]` around 1-based `site_1b`."""
    fa_chrom = chrom
    if fa_chrom not in fasta:
        alt = fa_chrom[3:] if fa_chrom.startswith("chr") else f"chr{fa_chrom}"
        if alt not in fasta:
            return ""
        fa_chrom = alt
    chr_len = len(fasta[fa_chrom])
    if strand == "+":
        g_start = max(1, site_1b - rel_upstream)
        g_end = min(chr_len, site_1b + rel_downstream)
        if g_end < g_start:
            return ""
        return str(fasta[fa_chrom][g_start - 1 : g_end]).upper()
    else:
        g_start = max(1, site_1b - rel_downstream)
        g_end = min(chr_len, site_1b + rel_upstream)
        if g_end < g_start:
            return ""
        raw = str(fasta[fa_chrom][g_start - 1 : g_end]).upper()
        return raw.translate(RC_TABLE)[::-1]


def _cluster_1d_positions(
    positions: np.ndarray,
    counts: np.ndarray,
    tagged: np.ndarray,
    max_dist: int,
    min_pos_cov: int,
) -> List[Tuple[int, int, int, int, int, int, int]]:
    """Cluster sorted 1-bp end positions into `(c_start, c_end, summit, q10, q90, total_reads, tagged_reads)`."""
    keep = (counts >= min_pos_cov) | (tagged >= 2)
    pos = positions[keep]
    cnt = counts[keep]
    tag = tagged[keep]
    if len(pos) == 0:
        return []

    raw_groups: List[Tuple[int, int]] = []
    g_s = 0
    for i in range(1, len(pos)):
        if int(pos[i] - pos[i - 1]) > max_dist:
            raw_groups.append((g_s, i))
            g_s = i
    raw_groups.append((g_s, len(pos)))

    # Split broad multi-modal clusters (> 2 * max_dist) if a deep valley separates two clear peaks
    final_slices: List[Tuple[int, int]] = []
    for i0, i1 in raw_groups:
        if int(pos[i1 - 1] - pos[i0]) > 2 * max_dist and (i1 - i0) >= 5:
            sub_c = cnt[i0:i1]
            sm = np.convolve(sub_c.astype(np.float64), np.array([0.25, 0.5, 0.25]), mode="same")
            mid_idx = int(np.argmin(sm[1:-1])) + 1
            left_max = float(np.max(sm[:mid_idx]))
            right_max = float(np.max(sm[mid_idx + 1 :]))
            valley = float(sm[mid_idx])
            if (
                valley < 0.15 * min(left_max, right_max)
                and int(pos[i0 + mid_idx] - pos[i0]) >= 25
                and int(pos[i1 - 1] - pos[i0 + mid_idx]) >= 25
            ):
                final_slices.append((i0, i0 + mid_idx))
                final_slices.append((i0 + mid_idx + 1, i1))
                continue
        final_slices.append((i0, i1))

    clusters: List[Tuple[int, int, int, int, int, int, int]] = []
    for i0, i1 in final_slices:
        if i1 <= i0:
            continue
        p_sub = pos[i0:i1]
        c_sub = cnt[i0:i1]
        t_sub = tag[i0:i1]
        tot = int(np.sum(c_sub))
        if tot <= 0:
            continue
        tot_tag = int(np.sum(t_sub))
        summit = int(p_sub[int(np.argmax(c_sub))])
        cum = np.cumsum(c_sub, dtype=np.float64) / float(tot)
        q10 = int(p_sub[min(len(p_sub) - 1, int(np.searchsorted(cum, 0.10)))])
        q90 = int(p_sub[min(len(p_sub) - 1, int(np.searchsorted(cum, 0.90)))])
        clusters.append((int(p_sub[0]), int(p_sub[-1]), summit, q10, q90, tot, tot_tag))
    return clusters


def extract_direct_end_links(
    bam_paths_with_roles: Sequence[Tuple[str, ...]],
    include_long_read_3p: bool = True,
    include_long_read_5p: bool = False,
) -> Tuple[
    Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]],
    Dict[Tuple[str, str, str, int], Dict[Tuple[Tuple[int, int], ...], int]],
    Dict[Tuple[str, str, Tuple[Tuple[int, int], ...]], Dict[int, List[int]]],
]:
    """Extract single-molecule terminal-intron links, full intron-chain links, and splicing-conditioned 3' pileups.

    `bam_paths_with_roles` entries are `(bam_path, role, strandedness)` or `(bam_path, role, strandedness, sample_id)`.
    Strictly ignores secondary and supplementary alignments (`flag & 0xF04`).
    """
    intron_links: Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]] = (
        collections.defaultdict(lambda: collections.defaultdict(int))
    )
    chain_links: Dict[
        Tuple[str, str, str, int], Dict[Tuple[Tuple[int, int], ...], int]
    ] = collections.defaultdict(lambda: collections.defaultdict(int))
    spliced_lr_3p: Dict[
        Tuple[str, str, Tuple[Tuple[int, int], ...]], Dict[int, List[int]]
    ] = collections.defaultdict(dict)

    for entry in bam_paths_with_roles:
        bam_path, role, strandedness = entry[0], entry[1], entry[2]
        if role == "long_rna" and not include_long_read_3p and not include_long_read_5p:
            continue
        if not bam_path or not Path(bam_path).exists():
            continue

        with pysam.AlignmentFile(str(bam_path), "rb") as sf:
            for read in sf.fetch(until_eof=True):
                # Skip unmapped (0x4), secondary (0x100), qcfail (0x200), dup (0x400), supplementary (0x800)
                if read.flag & 0xF04:
                    continue
                cigar = read.cigartuples
                if not cigar or read.reference_start < 0 or not read.reference_name:
                    continue
                if not any(op == 3 for op, _ in cigar):
                    continue

                chrom = read.reference_name
                r_pos = read.reference_start
                b_start: Optional[int] = None
                first_s0 = -1
                last_e0 = -1
                introns: List[Tuple[int, int]] = []
                for op, length in cigar:
                    if op in (0, 2, 7, 8):
                        if b_start is None:
                            b_start = r_pos
                        r_pos += length
                    elif op == 3:
                        if b_start is not None and r_pos > b_start:
                            if first_s0 < 0:
                                first_s0 = b_start
                            last_e0 = r_pos
                            b_start = None
                        introns.append((r_pos + 1, r_pos + length))
                        r_pos += length
                if b_start is not None and r_pos > b_start:
                    if first_s0 < 0:
                        first_s0 = b_start
                    last_e0 = r_pos
                if not introns or first_s0 < 0:
                    continue

                rna_st = "."
                if read.has_tag("XS"):
                    xs = str(read.get_tag("XS"))
                    if xs in ("+", "-"):
                        rna_st = xs
                if rna_st == "." and read.has_tag("ts"):
                    ts = str(read.get_tag("ts"))
                    if ts in ("+", "-"):
                        rna_st = ("-" if ts == "+" else "+") if read.is_reverse else ts
                if rna_st == "." and strandedness in ("forward", "reverse"):
                    aln_neg = read.is_reverse
                    same = (
                        (strandedness == "forward")
                        if (not read.is_paired or read.is_read1)
                        else (strandedness == "reverse")
                    )
                    rna_st = ("-" if aln_neg else "+") if same else ("+" if aln_neg else "-")
                if rna_st not in ("+", "-"):
                    continue

                chain_tup = tuple(introns)
                p5_1b = (first_s0 + 1) if rna_st == "+" else last_e0
                p3_1b = last_e0 if rna_st == "+" else (first_s0 + 1)
                first_intr = chain_tup[0] if rna_st == "+" else chain_tup[-1]
                last_intr = chain_tup[-1] if rna_st == "+" else chain_tup[0]

                if role == "end_5p" or (role == "long_rna" and include_long_read_5p):
                    intron_links[(chrom, rna_st, "TSS", p5_1b // 25)][first_intr] += 1
                    chain_links[(chrom, rna_st, "TSS", p5_1b // 25)][chain_tup] += 1

                if role == "end_3p" or (role == "long_rna" and include_long_read_3p):
                    intron_links[(chrom, rna_st, "CPAS", p3_1b // 25)][last_intr] += 1
                    chain_links[(chrom, rna_st, "CPAS", p3_1b // 25)][chain_tup] += 1

                    if role == "long_rna":
                        _, polya_len = _count_softclip_end_features(read, rna_st)
                        is_tag = 1 if polya_len >= 4 else 0
                        cmap = spliced_lr_3p[(chrom, rna_st, chain_tup)]
                        cur = cmap.get(p3_1b)
                        if cur is None:
                            cmap[p3_1b] = [1, is_tag]
                        else:
                            cur[0] += 1
                            cur[1] += is_tag

    return (
        {k: dict(v) for k, v in intron_links.items()},
        {k: dict(v) for k, v in chain_links.items()},
        dict(spliced_lr_3p),
    )


def extract_direct_end_intron_links(
    bam_paths_with_roles: Sequence[Tuple[str, str, str]],
) -> Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]]:
    """Backward-compatible wrapper returning terminal-intron end links."""
    ilinks, _, _ = extract_direct_end_links(
        bam_paths_with_roles, include_long_read_3p=True, include_long_read_5p=True
    )
    return ilinks


def _snap_lr_anchor_to_pas_if_jittered(
    fasta: pyfaidx.Fasta, chrom: str, strand: str, raw_anchor: int
) -> int:
    """Refine a nanopore/long-read 3' anchor within `+-25 bp` when a canonical PAS lies 15-28 nt upstream."""
    win = _fetch_tx_oriented_window(fasta, chrom, strand, raw_anchor, 45, 15)
    if len(win) < 25:
        return raw_anchor
    # In `win`, `raw_anchor` is at 0-based index `45` (unless clipped at chromosome edge)
    for motif in CANONICAL_CPA_MOTIFS:
        pos = win.rfind(motif, 0, min(len(win), 42))
        if pos >= 0:
            # Canonical cleavage occurs ~19-22 nt downstream of motif start (`pos + 21`)
            dist_from_motif = 45 - pos
            if dist_from_motif < 13 or dist_from_motif > 33:
                delta = (pos + 21) - 45
                if abs(delta) <= 25:
                    return (raw_anchor + delta) if strand == "+" else max(1, raw_anchor - delta)
    return raw_anchor


def call_tss_and_cpas_peaks(
    gtf: TranscriptomeGTF,
    fasta_path: str | Path,
    sample_conditions: Dict[str, str],
    end_5p_digests: Sequence[SampleBamDigest] = (),
    end_3p_digests: Sequence[SampleBamDigest] = (),
    long_rna_digests: Sequence[SampleBamDigest] = (),
    use_long_read_ends: bool = True,
    use_long_read_5p_ends: bool = False,
    long_read_chemistry: str = "auto",
    sample_long_read_presets: Optional[Dict[str, str]] = None,
    five_prime_cfg: Optional[Dict[str, object]] = None,
    three_prime_cfg: Optional[Dict[str, object]] = None,
    direct_link_bams: Sequence[Tuple[str, ...]] = (),
) -> EndPeakCatalog:
    """Call, sequence-filter, and gene-attribute 5'-TSS and 3'-CPAS peaks across conditions."""
    cfg5 = five_prime_cfg or {}
    cfg3 = three_prime_cfg or {}

    cov_cut_5 = int(cfg5.get("coverage_cutoff", 5))  # type: ignore[arg-type]
    dist_5 = int(cfg5.get("cluster_distance_bp", 50))  # type: ignore[arg-type]
    min_reads_5 = int(cfg5.get("min_cluster_reads", 20))  # type: ignore[arg-type]
    min_fxn_5 = float(cfg5.get("min_fraction_usage", 0.05))  # type: ignore[arg-type]
    ext_5 = int(cfg5.get("gene_extension_bp", 1000))  # type: ignore[arg-type]
    tso_ggg_len = int(cfg5.get("false_tso_ggg_len", 4))  # type: ignore[arg-type]

    cov_cut_3 = int(cfg3.get("coverage_cutoff", 5))  # type: ignore[arg-type]
    dist_3 = int(cfg3.get("cluster_distance_bp", 100))  # type: ignore[arg-type]
    min_reads_3 = int(cfg3.get("min_cluster_reads", 25))  # type: ignore[arg-type]
    min_lr_reads_3 = int(cfg3.get("min_lr_cluster_reads", 3))  # type: ignore[arg-type]
    min_fxn_3 = float(cfg3.get("min_fraction_usage", 0.05))  # type: ignore[arg-type]
    ext_3 = int(cfg3.get("gene_extension_bp", 5000))  # type: ignore[arg-type]
    false_pa_len = int(cfg3.get("false_polya_len", 7))  # type: ignore[arg-type]
    req_cpa = bool(cfg3.get("require_cpa_motif", False))

    active_lr_3p = list(long_rna_digests) if use_long_read_ends else []
    active_lr_5p = list(long_rna_digests) if (use_long_read_ends and use_long_read_5p_ends) else []

    src_5p = list(end_5p_digests) + active_lr_5p
    src_3p = list(end_3p_digests) + active_lr_3p

    end3_ids = {d.sample_id for d in end_3p_digests}
    lr3_ids = {d.sample_id for d in active_lr_3p} - end3_ids
    presets_map = sample_long_read_presets or {}

    # Resolve effective chemistry per long_rna sample
    lr_chem_by_sid: Dict[str, str] = {}
    for dig in active_lr_3p:
        if dig.sample_id in end3_ids:
            continue
        tot_3 = sum(int(np.sum(tup[1])) for tup in dig.end3_by_cs.values())
        tag_3 = sum(int(np.sum(tup[2])) for tup in dig.end3_by_cs.values())
        lr_chem_by_sid[dig.sample_id] = resolve_long_read_chemistry(
            long_read_chemistry,
            presets_map.get(dig.sample_id, ""),
            tot_3,
            tag_3,
        )

    # Extract direct physical links + splicing-conditioned long-read 3' distributions first
    direct_intron_links, direct_chain_links, spliced_lr_3p = (
        extract_direct_end_links(
            direct_link_bams,
            include_long_read_3p=use_long_read_ends,
            include_long_read_5p=(use_long_read_ends and use_long_read_5p_ends),
        )
        if direct_link_bams
        else ({}, {}, {})
    )

    # Pre-index genes, annotated terminal exons, and internal splice acceptors per (chrom, strand)
    genes_by_cs: Dict[Tuple[str, str], List[GeneLocus]] = collections.defaultdict(list)
    first_exons_by_gene: Dict[str, List[Tuple[int, int]]] = collections.defaultdict(list)
    last_exons_by_gene: Dict[str, List[Tuple[int, int]]] = collections.defaultdict(list)
    acceptors_by_cs: Dict[Tuple[str, str], Set[int]] = collections.defaultdict(set)

    for gid, gloc in gtf.genes.items():
        genes_by_cs[(gloc.chrom, gloc.strand)].append(gloc)
        for tx in gloc.transcripts:
            if gloc.strand == "+":
                first_exons_by_gene[gid].append(tx.exons[0])
                last_exons_by_gene[gid].append(tx.exons[-1])
                for s1, _ in tx.exons[1:]:
                    acceptors_by_cs[(gloc.chrom, "+")].add(s1)
            else:
                first_exons_by_gene[gid].append(tx.exons[-1])
                last_exons_by_gene[gid].append(tx.exons[0])
                for _, e1 in tx.exons[:-1]:
                    acceptors_by_cs[(gloc.chrom, "-")].add(e1)

    for cs in genes_by_cs:
        genes_by_cs[cs].sort(key=lambda g: (g.start, g.end))

    def _assign_cluster_to_gene(
        chrom: str, strand: str, c_start: int, c_end: int, kind: str
    ) -> Optional[str]:
        glist = genes_by_cs.get((chrom, strand), [])
        if not glist:
            return None
        term_map = first_exons_by_gene if kind == "TSS" else last_exons_by_gene
        best_term_gid: Optional[str] = None
        best_term_ov = 0
        for g in glist:
            if g.end + max(ext_5, ext_3) < c_start:
                continue
            if g.start - max(ext_5, ext_3) > c_end:
                break
            for ts, te in term_map.get(g.gene_id, ()):
                ov = min(c_end, te + 50) - max(c_start, ts - 50) + 1
                if ov > best_term_ov:
                    best_term_ov = ov
                    best_term_gid = g.gene_id
        if best_term_gid is not None:
            return best_term_gid

        for g in glist:
            if g.start <= c_end and g.end >= c_start:
                return g.gene_id

        best_ext_gid: Optional[str] = None
        best_dist = 10**9
        for g in glist:
            if kind == "TSS":
                es = (g.start - ext_5) if strand == "+" else g.start
                ee = g.end if strand == "+" else (g.end + ext_5)
            else:
                es = g.start if strand == "+" else (g.start - ext_3)
                ee = (g.end + ext_3) if strand == "+" else g.end
            if es <= c_end and ee >= c_start:
                dist = min(abs(c_start - g.start), abs(c_end - g.end))
                if dist < best_dist:
                    best_dist = dist
                    best_ext_gid = g.gene_id
        return best_ext_gid

    fa = pyfaidx.Fasta(str(fasta_path), as_raw=True, sequence_always_upper=True)
    tss_by_gene: Dict[str, List[CalledEndPeak]] = collections.defaultdict(list)
    cpas_by_gene: Dict[str, List[CalledEndPeak]] = collections.defaultdict(list)
    peak_rows: List[Dict[str, object]] = []

    try:
        # --- Call 5' TSS peaks ---
        if src_5p:
            end5_ids = {d.sample_id for d in end_5p_digests}
            all_cs_5 = sorted({cs for d in src_5p for cs in d.end5_by_cs})
            raw_5p_by_gene: Dict[str, List[Dict[str, object]]] = collections.defaultdict(list)
            for chrom, strand in all_cs_5:
                pos_tot: Dict[int, int] = collections.defaultdict(int)
                pos_tag: Dict[int, int] = collections.defaultdict(int)
                per_samp_pos: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
                for dig in src_5p:
                    tup = dig.end5_by_cs.get((chrom, strand))
                    if tup is None:
                        continue
                    p_arr, c_arr, t_arr = tup
                    is_lr = dig.sample_id not in end5_ids
                    per_samp_pos[dig.sample_id] = (p_arr, c_arr)
                    for pv, cv, tv in zip(p_arr, c_arr, t_arr):
                        pos_tot[int(pv)] += int(cv)
                        pos_tag[int(pv)] += int(tv) + (int(cv) if is_lr else 0)
                if not pos_tot:
                    continue
                ord_p = np.array(sorted(pos_tot.keys()), dtype=np.int32)
                ord_c = np.array([pos_tot[int(p)] for p in ord_p], dtype=np.int32)
                ord_t = np.array([pos_tag[int(p)] for p in ord_p], dtype=np.int32)

                for cs1, ce1, summit, q10, q90, tot_r, tag_r in _cluster_1d_positions(
                    ord_p, ord_c, ord_t, dist_5, cov_cut_5
                ):
                    if tot_r < min_reads_5:
                        continue
                    gid = _assign_cluster_to_gene(chrom, strand, cs1, ce1, "TSS")
                    if not gid:
                        continue
                    anchor = q10 if strand == "+" else q90
                    s_counts: Dict[str, int] = {}
                    e5_r = 0
                    lr5_r = 0
                    for sid, (sp, sc) in per_samp_pos.items():
                        i_lo = int(np.searchsorted(sp, cs1, side="left"))
                        i_hi = int(np.searchsorted(sp, ce1, side="right"))
                        cnt_s = int(np.sum(sc[i_lo:i_hi])) if i_hi > i_lo else 0
                        s_counts[sid] = cnt_s
                        if sid in end5_ids:
                            e5_r += cnt_s
                        else:
                            lr5_r += cnt_s
                    raw_5p_by_gene[gid].append(
                        {
                            "chrom": chrom,
                            "strand": strand,
                            "cs1": cs1,
                            "ce1": ce1,
                            "summit": summit,
                            "anchor": anchor,
                            "tot": tot_r,
                            "tag": tag_r,
                            "s_counts": s_counts,
                            "end_seq_reads": e5_r,
                            "lr_reads": lr5_r,
                        }
                    )

            for gid, cand_list in raw_5p_by_gene.items():
                cond_totals: Dict[str, int] = collections.defaultdict(int)
                for cand in cand_list:
                    for sid, cnt in cand["s_counts"].items():  # type: ignore[union-attr]
                        cond_totals[sample_conditions.get(sid, "cohort")] += cnt

                acc_set = acceptors_by_cs.get((cand_list[0]["chrom"], cand_list[0]["strand"]), set())  # type: ignore[arg-type]
                f_exons = first_exons_by_gene.get(gid, [])
                kept_idx = 0
                for cand in sorted(cand_list, key=lambda x: int(x["cs1"])):  # type: ignore[arg-type]
                    chrom = str(cand["chrom"])
                    strand = str(cand["strand"])
                    cs1, ce1 = int(cand["cs1"]), int(cand["ce1"])  # type: ignore[arg-type]
                    summit = int(cand["summit"])  # type: ignore[arg-type]
                    anchor = int(cand["anchor"])  # type: ignore[arg-type]
                    tot_r = int(cand["tot"])  # type: ignore[arg-type]
                    tag_r = int(cand["tag"])  # type: ignore[arg-type]
                    s_counts = dict(cand["s_counts"])  # type: ignore[arg-type]
                    e5_r = int(cand["end_seq_reads"])  # type: ignore[arg-type]
                    lr5_r = int(cand["lr_reads"])  # type: ignore[arg-type]

                    cond_sum_this: Dict[str, int] = collections.defaultdict(int)
                    for sid, cnt in s_counts.items():
                        cond_sum_this[sample_conditions.get(sid, "cohort")] += cnt
                    max_fxn = max(
                        (
                            cnt / float(cond_totals[c])
                            for c, cnt in cond_sum_this.items()
                            if cond_totals[c] > 0
                        ),
                        default=0.0,
                    )
                    if max_fxn < min_fxn_5:
                        continue

                    is_annot = any(
                        (ts - 50) <= summit <= (te + 50) for ts, te in f_exons
                    )
                    if not is_annot and any((summit + d) in acc_set for d in range(-3, 4)):
                        continue

                    up_seq = _fetch_tx_oriented_window(fa, chrom, strand, summit, 6, -1)
                    false_tso = (
                        tso_ggg_len > 0
                        and ("G" * tso_ggg_len) in up_seq
                        and tag_r < max(3, int(0.3 * tot_r))
                    )
                    if not is_annot and false_tso:
                        continue

                    prom_seq = _fetch_tx_oriented_window(fa, chrom, strand, summit, 38, 2)
                    has_tata = ("TATA" in prom_seq[:22]) if len(prom_seq) >= 22 else False
                    inr_2 = _fetch_tx_oriented_window(fa, chrom, strand, summit, 1, 0)
                    has_inr = inr_2 in ("CA", "CG", "TA", "TG")
                    motif_tier = (2 if has_tata else 0) + (1 if has_inr else 0)

                    src_label = (
                        "both"
                        if (e5_r > 0 and lr5_r > 0)
                        else ("long_rna" if lr5_r > 0 else "end_seq")
                    )
                    kept_idx += 1
                    pk = CalledEndPeak(
                        peak_id=f"{gid}_tss_{kept_idx}",
                        gene_id=gid,
                        chrom=chrom,
                        strand=strand,
                        kind="TSS",
                        cluster_start=cs1,
                        cluster_end=ce1,
                        summit_pos=summit,
                        anchor_pos=anchor,
                        total_reads=tot_r,
                        tagged_reads=tag_r,
                        max_cond_usage=max_fxn,
                        is_annotated=is_annot,
                        motif_tier=motif_tier,
                        false_priming_flag=false_tso,
                        sample_counts=s_counts,
                        assay_source=src_label,
                        end_seq_reads=e5_r,
                        long_read_reads=lr5_r,
                    )
                    tss_by_gene[gid].append(pk)
                    peak_rows.append(
                        {
                            "peak_id": pk.peak_id,
                            "gene_id": gid,
                            "kind": "TSS",
                            "chrom": chrom,
                            "strand": strand,
                            "cluster_start": cs1,
                            "cluster_end": ce1,
                            "summit_pos": summit,
                            "anchor_pos": anchor,
                            "total_reads": tot_r,
                            "tagged_reads": tag_r,
                            "max_cond_usage": max_fxn,
                            "is_annotated": is_annot,
                            "motif_tier": motif_tier,
                            "false_priming_flag": false_tso,
                            "assay_source": src_label,
                            "end_seq_reads": e5_r,
                            "long_read_reads": lr5_r,
                        }
                    )

        # --- Call 3' CPAS peaks (chemistry-specific long-read + dedicated end_3p fusion) ---
        if src_3p:
            has_end3 = len(end_3p_digests) > 0
            eff_cov_cut_3 = 1 if (not has_end3 and len(active_lr_3p) > 0) else cov_cut_3
            eff_dist_3 = max(40, dist_3) if len(active_lr_3p) > 0 else dist_3

            all_cs_3 = sorted({cs for d in src_3p for cs in d.end3_by_cs})
            raw_3p_by_gene: Dict[str, List[Dict[str, object]]] = collections.defaultdict(list)

            # Pre-group splicing-conditioned long-read 3' histograms by (chrom, strand)
            spliced_by_cs: Dict[Tuple[str, str], List[Dict[int, List[int]]]] = (
                collections.defaultdict(list)
            )
            for (c_k, st_k, _), pos_hist in spliced_lr_3p.items():
                spliced_by_cs[(c_k, st_k)].append(pos_hist)

            for chrom, strand in all_cs_3:
                pos_tot = collections.defaultdict(int)
                pos_tag = collections.defaultdict(int)
                pos_end3 = collections.defaultdict(int)
                per_samp_pos: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
                per_samp_tag: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}

                for dig in src_3p:
                    tup = dig.end3_by_cs.get((chrom, strand))
                    if tup is None:
                        continue
                    p_arr, c_arr, t_arr = tup
                    is_lr_only = dig.sample_id in lr3_ids
                    if is_lr_only:
                        chem = lr_chem_by_sid.get(dig.sample_id, "ont_cdna")
                        if chem == "ont_cdna" and int(np.sum(t_arr)) >= 10:
                            # Prefer poly(A)-authenticated ends in poly(A)-retaining cDNA libraries,
                            # while still retaining untagged counts at half-weight for PAS-gated terminal clusters
                            use_c = np.where(t_arr > 0, t_arr, c_arr)
                        else:
                            # isoseq (pre-trimmed FLNC) and ont_drna (3'-poly(A)-initiated) keep all primary 3' ends
                            use_c = c_arr
                    else:
                        use_c = c_arr

                    per_samp_pos[dig.sample_id] = (p_arr, use_c)
                    per_samp_tag[dig.sample_id] = (p_arr, t_arr)
                    for pv, cv, tv in zip(p_arr, use_c, t_arr):
                        icv = int(cv)
                        if icv > 0:
                            ipv = int(pv)
                            pos_tot[ipv] += icv
                            pos_tag[ipv] += int(tv)
                            if not is_lr_only:
                                pos_end3[ipv] += icv

                if not pos_tot:
                    continue
                ord_p = np.array(sorted(pos_tot.keys()), dtype=np.int32)
                ord_c = np.array([pos_tot[int(p)] for p in ord_p], dtype=np.int32)
                ord_t = np.array([pos_tag[int(p)] for p in ord_p], dtype=np.int32)

                base_clusters = _cluster_1d_positions(
                    ord_p, ord_c, ord_t, eff_dist_3, eff_cov_cut_3
                )

                # Step 1b: Splicing-conditioned 3'-end sub-clustering per multi-intron chain!
                # Surfaces distinct isoform-specific 3' ends (>= min_lr_reads_3) that 1D locus-wide
                # projection might merge into a nearby higher-expressed isoform's cluster.
                existing_summits: List[int] = [c[2] for c in base_clusters]
                extra_spliced_clusters: List[Tuple[int, int, int, int, int, int, int]] = []
                for pos_hist in spliced_by_cs.get((chrom, strand), ()):
                    if sum(v[0] for v in pos_hist.values()) < min_lr_reads_3:
                        continue
                    sp_p = np.array(sorted(pos_hist.keys()), dtype=np.int32)
                    sp_c = np.array([pos_hist[int(p)][0] for p in sp_p], dtype=np.int32)
                    sp_t = np.array([pos_hist[int(p)][1] for p in sp_p], dtype=np.int32)
                    for sc_tup in _cluster_1d_positions(sp_p, sp_c, sp_t, 40, 1):
                        sc_sum = sc_tup[2]
                        sc_tot = sc_tup[5]
                        if sc_tot >= min_lr_reads_3 and all(
                            abs(sc_sum - ex_s) >= 45 for ex_s in existing_summits
                        ):
                            existing_summits.append(sc_sum)
                            extra_spliced_clusters.append(sc_tup)

                # Partition any broad 1D cluster overlapping a splicing-conditioned sub-cluster at their midpoint
                # so adjacent isoform-specific CPAS clusters have disjoint intervals and read counts!
                partitioned_base: List[Tuple[int, int, int, int, int, int, int]] = []
                for bc in base_clusters:
                    b_cs, b_ce, b_sum, b_q10, b_q90, b_tot, b_tag = bc
                    for sc_tup in extra_spliced_clusters:
                        sc_sum = sc_tup[2]
                        if b_cs <= sc_sum <= b_ce and sc_sum != b_sum:
                            mid = (sc_sum + b_sum) // 2
                            if sc_sum < b_sum:
                                b_cs = max(b_cs, mid + 1)
                                b_q10 = max(b_q10, b_cs)
                            else:
                                b_ce = min(b_ce, mid)
                                b_q90 = min(b_q90, b_ce)
                    if b_ce >= b_cs:
                        partitioned_base.append((b_cs, b_ce, b_sum, b_q10, b_q90, b_tot, b_tag))

                all_cand_clusters = partitioned_base + extra_spliced_clusters

                for cs1, ce1, summit, q10, q90, _, _ in all_cand_clusters:
                    gid = _assign_cluster_to_gene(chrom, strand, cs1, ce1, "CPAS")
                    if not gid:
                        continue

                    s_counts = {}
                    e3_r = 0
                    lr3_r = 0
                    tag_r = 0
                    chems_present: Set[str] = set()
                    for sid, (sp, sc) in per_samp_pos.items():
                        i_lo = int(np.searchsorted(sp, cs1, side="left"))
                        i_hi = int(np.searchsorted(sp, ce1, side="right"))
                        cnt_s = int(np.sum(sc[i_lo:i_hi])) if i_hi > i_lo else 0
                        s_counts[sid] = cnt_s
                        if cnt_s > 0:
                            tp, tc = per_samp_tag[sid]
                            t_lo = int(np.searchsorted(tp, cs1, side="left"))
                            t_hi = int(np.searchsorted(tp, ce1, side="right"))
                            if t_hi > t_lo:
                                tag_r += int(np.sum(tc[t_lo:t_hi]))
                            if sid in end3_ids:
                                e3_r += cnt_s
                            else:
                                lr3_r += cnt_s
                                chems_present.add(lr_chem_by_sid.get(sid, "ont_cdna"))

                    tot_r = e3_r + lr3_r
                    if tot_r <= 0:
                        continue

                    # If dedicated end_3p reads exist inside this cluster, anchor to sharp end_3p cleavage site!
                    if e3_r >= 3:
                        e3_pts = sorted(
                            (p, cnt)
                            for p, cnt in pos_end3.items()
                            if cs1 <= p <= ce1 and cnt > 0
                        )
                        if e3_pts:
                            ep = np.array([x[0] for x in e3_pts], dtype=np.int32)
                            ec = np.array([x[1] for x in e3_pts], dtype=np.int32)
                            summit = int(ep[int(np.argmax(ec))])
                            ecum = np.cumsum(ec, dtype=np.float64) / float(np.sum(ec))
                            anchor = int(
                                ep[
                                    min(
                                        len(ep) - 1,
                                        int(np.searchsorted(ecum, 0.90 if strand == "+" else 0.10)),
                                    )
                                ]
                            )
                        else:
                            anchor = q90 if strand == "+" else q10
                    else:
                        raw_anchor = q90 if strand == "+" else q10
                        anchor = _snap_lr_anchor_to_pas_if_jittered(fa, chrom, strand, raw_anchor)

                    raw_3p_by_gene[gid].append(
                        {
                            "chrom": chrom,
                            "strand": strand,
                            "cs1": cs1,
                            "ce1": ce1,
                            "summit": summit,
                            "anchor": anchor,
                            "tot": tot_r,
                            "tag": tag_r,
                            "s_counts": s_counts,
                            "end_seq_reads": e3_r,
                            "lr_reads": lr3_r,
                            "chems": chems_present,
                        }
                    )

            for gid, cand_list in raw_3p_by_gene.items():
                cond_totals = collections.defaultdict(int)
                gene_lr_total = 0
                for cand in cand_list:
                    gene_lr_total += int(cand["lr_reads"])  # type: ignore[arg-type]
                    for sid, cnt in cand["s_counts"].items():  # type: ignore[union-attr]
                        cond_totals[sample_conditions.get(sid, "cohort")] += cnt

                # Depth-adaptive minimum read support for long-read-driven CPAS peaks
                adaptive_lr_min = max(
                    min_lr_reads_3, int(math.ceil(min_fxn_3 * float(gene_lr_total)))
                )

                l_exons = last_exons_by_gene.get(gid, [])
                kept_idx = 0
                seen_anchors: List[int] = []
                for cand in sorted(cand_list, key=lambda x: (-int(x["tot"]), int(x["cs1"]))):  # type: ignore[arg-type]
                    chrom = str(cand["chrom"])
                    strand = str(cand["strand"])
                    cs1, ce1 = int(cand["cs1"]), int(cand["ce1"])  # type: ignore[arg-type]
                    summit = int(cand["summit"])  # type: ignore[arg-type]
                    anchor = int(cand["anchor"])  # type: ignore[arg-type]
                    tot_r = int(cand["tot"])  # type: ignore[arg-type]
                    tag_r = int(cand["tag"])  # type: ignore[arg-type]
                    s_counts = dict(cand["s_counts"])  # type: ignore[arg-type]
                    e3_r = int(cand["end_seq_reads"])  # type: ignore[arg-type]
                    lr3_r = int(cand["lr_reads"])  # type: ignore[arg-type]
                    chems: Set[str] = set(cand["chems"])  # type: ignore[arg-type]

                    # Enforce assay-appropriate read threshold
                    if e3_r > 0 and lr3_r == 0:
                        if tot_r < min_reads_3:
                            continue
                    elif lr3_r > 0 and e3_r < min_reads_3:
                        if lr3_r < adaptive_lr_min:
                            continue

                    if any(abs(anchor - prev_a) < 25 for prev_a in seen_anchors):
                        continue

                    cond_sum_this = collections.defaultdict(int)
                    for sid, cnt in s_counts.items():
                        cond_sum_this[sample_conditions.get(sid, "cohort")] += cnt
                    max_fxn = max(
                        (
                            cnt / float(cond_totals[c])
                            for c, cnt in cond_sum_this.items()
                            if cond_totals[c] > 0
                        ),
                        default=0.0,
                    )
                    if max_fxn < min_fxn_3:
                        continue

                    is_annot = any(
                        cs1 <= (te + 25) and ce1 >= (ts - 25) for ts, te in l_exons
                    )

                    cleavage_site = anchor if (lr3_r > 0 and e3_r == 0) else (ce1 if strand == "+" else cs1)
                    down_seq = _fetch_tx_oriented_window(fa, chrom, strand, cleavage_site, -1, 25)
                    has_a_tract = (
                        false_pa_len > 0 and ("A" * false_pa_len) in down_seq
                    )
                    has_a_rich = (
                        false_pa_len > 0
                        and (
                            (len(down_seq) >= 10 and down_seq[:10].count("A") >= 7)
                            or (len(down_seq) >= 20 and down_seq[:20].count("A") >= 13)
                        )
                    )

                    cpa_win = _fetch_tx_oriented_window(fa, chrom, strand, cleavage_site, 50, 10)
                    if any(m in cpa_win for m in CANONICAL_CPA_MOTIFS):
                        cpa_tier = 2
                    elif any(m in cpa_win for m in VARIANT_CPA_MOTIFS):
                        cpa_tier = 1
                    else:
                        cpa_tier = 0

                    # Chemistry-specific internal-priming & truncation vetoes
                    is_pure_drna = (e3_r == 0 and lr3_r > 0 and chems == {"ont_drna"})
                    is_pure_isoseq = (e3_r == 0 and lr3_r > 0 and chems == {"isoseq"})
                    is_pure_cdna = (e3_r == 0 and lr3_r > 0 and "ont_cdna" in chems and "ont_drna" not in chems)

                    if is_pure_drna:
                        # Direct RNA sequences from the 3' poly(A) tail without oligo-dT RT internal priming
                        false_polya = (has_a_tract or has_a_rich) and tag_r < 2 and cpa_tier == 0
                    elif is_pure_isoseq:
                        # Iso-Seq FLNC pre-trims poly(A) tails (`tag_r == 0`), so rescue true A-rich sites via canonical PAS!
                        canonical_pas_35 = any(
                            m in _fetch_tx_oriented_window(fa, chrom, strand, cleavage_site, 38, 0)
                            for m in CANONICAL_CPA_MOTIFS
                        )
                        false_polya = (has_a_tract or has_a_rich) and not canonical_pas_35
                    else:
                        false_polya = (has_a_tract or has_a_rich) and (
                            tag_r < max(3, int(0.25 * tot_r))
                        )

                    if not is_annot:
                        if false_polya:
                            continue
                        if req_cpa and cpa_tier < 2:
                            continue
                        # In untagged ONT cDNA clusters, require a canonical PAS hexamer to reject internal cDNA truncations
                        if is_pure_cdna and tag_r < max(2, int(0.15 * tot_r)) and cpa_tier < 2:
                            continue

                    seen_anchors.append(anchor)
                    src_label = (
                        "both"
                        if (e3_r > 0 and lr3_r > 0)
                        else ("long_rna" if lr3_r > 0 else "end_seq")
                    )
                    kept_idx += 1
                    pk = CalledEndPeak(
                        peak_id=f"{gid}_utr_{kept_idx}",
                        gene_id=gid,
                        chrom=chrom,
                        strand=strand,
                        kind="CPAS",
                        cluster_start=cs1,
                        cluster_end=ce1,
                        summit_pos=summit,
                        anchor_pos=anchor,
                        total_reads=tot_r,
                        tagged_reads=tag_r,
                        max_cond_usage=max_fxn,
                        is_annotated=is_annot,
                        motif_tier=cpa_tier,
                        false_priming_flag=false_polya,
                        sample_counts=s_counts,
                        assay_source=src_label,
                        end_seq_reads=e3_r,
                        long_read_reads=lr3_r,
                    )
                    cpas_by_gene[gid].append(pk)

                # Keep per-gene CPAS peaks sorted by coordinate and re-number deterministically
                cpas_by_gene[gid].sort(key=lambda p: p.cluster_start)
                for idx_p, pk in enumerate(cpas_by_gene[gid], 1):
                    pk.peak_id = f"{gid}_utr_{idx_p}"
                    peak_rows.append(
                        {
                            "peak_id": pk.peak_id,
                            "gene_id": gid,
                            "kind": "CPAS",
                            "chrom": pk.chrom,
                            "strand": pk.strand,
                            "cluster_start": pk.cluster_start,
                            "cluster_end": pk.cluster_end,
                            "summit_pos": pk.summit_pos,
                            "anchor_pos": pk.anchor_pos,
                            "total_reads": pk.total_reads,
                            "tagged_reads": pk.tagged_reads,
                            "max_cond_usage": pk.max_cond_usage,
                            "is_annotated": pk.is_annotated,
                            "motif_tier": pk.motif_tier,
                            "false_priming_flag": pk.false_priming_flag,
                            "assay_source": pk.assay_source,
                            "end_seq_reads": pk.end_seq_reads,
                            "long_read_reads": pk.long_read_reads,
                        }
                    )
    finally:
        fa.close()

    return EndPeakCatalog(
        tss_by_gene=dict(tss_by_gene),
        cpas_by_gene=dict(cpas_by_gene),
        direct_intron_links=direct_intron_links,
        all_peaks_df=pd.DataFrame(peak_rows),
        direct_chain_links=direct_chain_links,
    )
