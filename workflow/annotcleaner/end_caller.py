"""Symmetric fastq2EZbakR-inspired 5'-TSS and 3'-CPAS peak caller with motif scoring and internal-priming vetoes."""

from __future__ import annotations

import collections
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
import pyfaidx
import pysam

from .bam_digest import SampleBamDigest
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


@dataclass
class EndPeakCatalog:
    """Collection of verified 5'-TSS and 3'-CPAS peaks plus direct physical end->intron read links."""

    tss_by_gene: Dict[str, List[CalledEndPeak]]
    cpas_by_gene: Dict[str, List[CalledEndPeak]]
    # Direct molecule links from spliced end reads or long reads:
    # (chrom, strand, kind in {'TSS','CPAS'}, peak_id_or_pos_bin) -> Counter of intron (j_start_1b, j_end_1b)
    direct_intron_links: Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]]
    all_peaks_df: pd.DataFrame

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
        """Write `TSS` and `3UTR` peak intervals GTF compatible with SnakeVerse / fastq2EZbakR."""
        p = Path(output_path)
        p.parent.mkdir(parents=True, exist_ok=True)
        records = []
        for plist in self.tss_by_gene.values():
            for pk in plist:
                records.append((pk, "TSS", f'gene_id "{pk.gene_id}"; tss_id "{pk.peak_id}"; summit "{pk.summit_pos}";'))
        for plist in self.cpas_by_gene.values():
            for pk in plist:
                records.append((pk, "3UTR", f'gene_id "{pk.gene_id}"; utr_id "{pk.peak_id}"; summit "{pk.summit_pos}";'))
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
        )


def _fetch_tx_oriented_window(
    fasta: pyfaidx.Fasta,
    chrom: str,
    strand: str,
    site_1b: int,
    rel_upstream: int,
    rel_downstream: int,
) -> str:
    """Fetch transcript-oriented sequence `[site - rel_upstream, site + rel_downstream]` around 1-based `site_1b`.

    `rel_upstream > 0` extends toward 5' of RNA; `rel_downstream > 0` extends toward 3' of RNA.
    """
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
            # Smooth locally by 3-element window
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


def extract_direct_end_intron_links(
    bam_paths_with_roles: Sequence[Tuple[str, str, str]],
) -> Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]]:
    """Extract molecule-level `(chrom, strand, 'TSS'|'CPAS', pos_bin_50bp) -> {(j_start, j_end): count}` links
    from `long_rna`, spliced `end_5p` / `end_3p`, and paired-end RAMPAGE alignments.
    """
    links: Dict[Tuple[str, str, str, int], Dict[Tuple[int, int], int]] = collections.defaultdict(
        lambda: collections.defaultdict(int)
    )
    for bam_path, role, strandedness in bam_paths_with_roles:
        if not bam_path or not Path(bam_path).exists():
            continue
        with pysam.AlignmentFile(str(bam_path), "rb") as sf:
            for read in sf.fetch(until_eof=True):
                if read.flag & 0xF04:
                    continue
                cigar = read.cigartuples
                if not cigar or read.reference_start < 0 or not read.reference_name:
                    continue
                # Quick check for CIGAR 'N' (op == 3)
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

                # Determine RNA strand
                rna_st = "."
                if read.has_tag("XS"):
                    xs = str(read.get_tag("XS"))
                    if xs in ("+", "-"):
                        rna_st = xs
                if rna_st == "." and strandedness in ("forward", "reverse"):
                    aln_neg = read.is_reverse
                    same = (strandedness == "forward") if (not read.is_paired or read.is_read1) else (strandedness == "reverse")
                    rna_st = ("-" if aln_neg else "+") if same else ("+" if aln_neg else "-")
                if rna_st not in ("+", "-"):
                    continue

                p5_1b = (first_s0 + 1) if rna_st == "+" else last_e0
                p3_1b = last_e0 if rna_st == "+" else (first_s0 + 1)
                first_intr = introns[0] if rna_st == "+" else introns[-1]
                last_intr = introns[-1] if rna_st == "+" else introns[0]

                if role in ("long_rna", "end_5p"):
                    links[(chrom, rna_st, "TSS", p5_1b // 50)][first_intr] += 1
                if role in ("long_rna", "end_3p"):
                    links[(chrom, rna_st, "CPAS", p3_1b // 50)][last_intr] += 1

    return {k: dict(v) for k, v in links.items()}


def call_tss_and_cpas_peaks(
    gtf: TranscriptomeGTF,
    fasta_path: str | Path,
    sample_conditions: Dict[str, str],
    end_5p_digests: Sequence[SampleBamDigest] = (),
    end_3p_digests: Sequence[SampleBamDigest] = (),
    long_rna_digests: Sequence[SampleBamDigest] = (),
    use_long_read_ends: bool = True,
    five_prime_cfg: Optional[Dict[str, object]] = None,
    three_prime_cfg: Optional[Dict[str, object]] = None,
    direct_link_bams: Sequence[Tuple[str, str, str]] = (),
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
    min_fxn_3 = float(cfg3.get("min_fraction_usage", 0.05))  # type: ignore[arg-type]
    ext_3 = int(cfg3.get("gene_extension_bp", 5000))  # type: ignore[arg-type]
    false_pa_len = int(cfg3.get("false_polya_len", 7))  # type: ignore[arg-type]
    req_cpa = bool(cfg3.get("require_cpa_motif", False))

    src_5p = list(end_5p_digests) + (list(long_rna_digests) if use_long_read_ends else [])
    src_3p = list(end_3p_digests) + (list(long_rna_digests) if use_long_read_ends else [])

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
        # Priority 1: Direct overlap with an annotated terminal exon (first exon for TSS, last exon for CPAS)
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

        # Priority 2: Overlap with gene body
        for g in glist:
            if g.start <= c_end and g.end >= c_start:
                return g.gene_id

        # Priority 3: Upstream (for TSS) or downstream (for CPAS) biological extension window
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
                    is_lr = dig in long_rna_digests and dig not in end_5p_digests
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
                    for sid, (sp, sc) in per_samp_pos.items():
                        i_lo = int(np.searchsorted(sp, cs1, side="left"))
                        i_hi = int(np.searchsorted(sp, ce1, side="right"))
                        s_counts[sid] = int(np.sum(sc[i_lo:i_hi])) if i_hi > i_lo else 0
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
                        }
                    )

            for gid, cand_list in raw_5p_by_gene.items():
                # Compute per-condition usage fractions across clusters of gene gid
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
                    # Splice acceptor degradation artifact check
                    if not is_annot and any((summit + d) in acc_set for d in range(-3, 4)):
                        continue

                    # TSO upstream GGG strand-invasion check in [-6, -1]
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
                        }
                    )

        # --- Call 3' CPAS peaks ---
        if src_3p:
            all_cs_3 = sorted({cs for d in src_3p for cs in d.end3_by_cs})
            raw_3p_by_gene: Dict[str, List[Dict[str, object]]] = collections.defaultdict(list)
            for chrom, strand in all_cs_3:
                pos_tot = collections.defaultdict(int)
                pos_tag = collections.defaultdict(int)
                per_samp_pos = {}
                for dig in src_3p:
                    tup = dig.end3_by_cs.get((chrom, strand))
                    if tup is None:
                        continue
                    p_arr, c_arr, t_arr = tup
                    # If coming purely from long_rna (not dedicated end_3p), require polyA tag or cluster support
                    is_lr_only = (dig in long_rna_digests) and (dig not in end_3p_digests)
                    use_c = t_arr if (is_lr_only and np.sum(t_arr) >= 10) else c_arr
                    per_samp_pos[dig.sample_id] = (p_arr, use_c)
                    for pv, cv, tv in zip(p_arr, use_c, t_arr):
                        if int(cv) > 0:
                            pos_tot[int(pv)] += int(cv)
                            pos_tag[int(pv)] += int(tv)
                if not pos_tot:
                    continue
                ord_p = np.array(sorted(pos_tot.keys()), dtype=np.int32)
                ord_c = np.array([pos_tot[int(p)] for p in ord_p], dtype=np.int32)
                ord_t = np.array([pos_tag[int(p)] for p in ord_p], dtype=np.int32)

                for cs1, ce1, summit, q10, q90, tot_r, tag_r in _cluster_1d_positions(
                    ord_p, ord_c, ord_t, dist_3, cov_cut_3
                ):
                    if tot_r < min_reads_3:
                        continue
                    gid = _assign_cluster_to_gene(chrom, strand, cs1, ce1, "CPAS")
                    if not gid:
                        continue
                    anchor = q90 if strand == "+" else q10
                    s_counts = {}
                    for sid, (sp, sc) in per_samp_pos.items():
                        i_lo = int(np.searchsorted(sp, cs1, side="left"))
                        i_hi = int(np.searchsorted(sp, ce1, side="right"))
                        s_counts[sid] = int(np.sum(sc[i_lo:i_hi])) if i_hi > i_lo else 0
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
                        }
                    )

            for gid, cand_list in raw_3p_by_gene.items():
                cond_totals = collections.defaultdict(int)
                for cand in cand_list:
                    for sid, cnt in cand["s_counts"].items():  # type: ignore[union-attr]
                        cond_totals[sample_conditions.get(sid, "cohort")] += cnt

                l_exons = last_exons_by_gene.get(gid, [])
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

                    # Annotated if overlapping last exon of same gene (matching make_3pgtf.R)
                    is_annot = any(
                        cs1 <= (te + 25) and ce1 >= (ts - 25) for ts, te in l_exons
                    )

                    # Downstream (+1..+25) genomic internal-priming check (matching make_3pgtf.R)
                    cleavage_site = ce1 if strand == "+" else cs1
                    down_seq = _fetch_tx_oriented_window(fa, chrom, strand, cleavage_site, -1, 25)
                    has_a_tract = (
                        false_pa_len > 0 and ("A" * false_pa_len) in down_seq
                    )
                    has_a_rich10 = (
                        false_pa_len > 0
                        and len(down_seq) >= 10
                        and down_seq[:10].count("A") >= 7
                    )
                    false_polya = (has_a_tract or has_a_rich10) and (
                        tag_r < max(3, int(0.25 * tot_r))
                    )

                    # CPA hexamer scoring in [-50, +10] around cleavage_site
                    cpa_win = _fetch_tx_oriented_window(fa, chrom, strand, cleavage_site, 50, 10)
                    if any(m in cpa_win for m in CANONICAL_CPA_MOTIFS):
                        cpa_tier = 2
                    elif any(m in cpa_win for m in VARIANT_CPA_MOTIFS):
                        cpa_tier = 1
                    else:
                        cpa_tier = 0

                    if not is_annot:
                        if false_polya:
                            continue
                        if req_cpa and cpa_tier < 2:
                            continue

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
                    )
                    cpas_by_gene[gid].append(pk)
                    peak_rows.append(
                        {
                            "peak_id": pk.peak_id,
                            "gene_id": gid,
                            "kind": "CPAS",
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
                            "motif_tier": cpa_tier,
                            "false_priming_flag": false_polya,
                        }
                    )
    finally:
        fa.close()

    direct_links = extract_direct_end_intron_links(direct_link_bams) if direct_link_bams else {}
    return EndPeakCatalog(
        tss_by_gene=dict(tss_by_gene),
        cpas_by_gene=dict(cpas_by_gene),
        direct_intron_links=direct_links,
        all_peaks_df=pd.DataFrame(peak_rows),
    )
