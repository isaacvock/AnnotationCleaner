"""Single-pass BAM digest producing RLE stranded base coverage, 5'/3'-end pileups, and 6-column splice-junction tables."""

from __future__ import annotations

import collections
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numba as nb
import numpy as np
import pysam


@nb.njit(cache=True)
def _events_to_rle(
    pos: np.ndarray, delta: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Convert sorted coordinate delta events into compact non-zero RLE intervals `[start_0, end_0)` + cumulative area."""
    n = len(pos)
    if n == 0:
        empty_i = np.empty(0, dtype=np.int32)
        empty_f = np.empty(0, dtype=np.float64)
        return empty_i, empty_i, np.empty(0, dtype=np.float32), empty_f

    # Collapse identical event coordinates
    u_pos = np.empty(n, dtype=np.int32)
    u_del = np.empty(n, dtype=np.float64)
    k = 0
    u_pos[0] = pos[0]
    u_del[0] = delta[0]
    for i in range(1, n):
        if pos[i] == u_pos[k]:
            u_del[k] += delta[i]
        else:
            k += 1
            u_pos[k] = pos[i]
            u_del[k] = delta[i]
    m = k + 1

    r_starts = np.empty(m, dtype=np.int32)
    r_ends = np.empty(m, dtype=np.int32)
    r_vals = np.empty(m, dtype=np.float32)
    out_idx = 0
    running = 0.0
    for i in range(m - 1):
        running += u_del[i]
        nxt = u_pos[i + 1]
        cur = u_pos[i]
        if running > 1e-6 and nxt > cur:
            val32 = np.float32(running)
            if out_idx > 0 and r_ends[out_idx - 1] == cur and abs(r_vals[out_idx - 1] - val32) < 1e-5:
                r_ends[out_idx - 1] = nxt
            else:
                r_starts[out_idx] = cur
                r_ends[out_idx] = nxt
                r_vals[out_idx] = val32
                out_idx += 1

    r_starts = r_starts[:out_idx]
    r_ends = r_ends[:out_idx]
    r_vals = r_vals[:out_idx]
    cum_area = np.zeros(out_idx + 1, dtype=np.float64)
    for i in range(out_idx):
        cum_area[i + 1] = cum_area[i] + float(r_vals[i]) * float(r_ends[i] - r_starts[i])
    return r_starts, r_ends, r_vals, cum_area


@nb.njit(cache=True)
def query_rle_intervals_area(
    r_starts: np.ndarray,
    r_ends: np.ndarray,
    r_vals: np.ndarray,
    cum_area: np.ndarray,
    q_starts_0: np.ndarray,
    q_ends_0: np.ndarray,
) -> np.ndarray:
    """Compute exact base-coverage integral over `M` query intervals `[q_starts_0, q_ends_0)` in `O(M log R)` time."""
    m = len(q_starts_0)
    out = np.zeros(m, dtype=np.float64)
    n_r = len(r_starts)
    if n_r == 0 or m == 0:
        return out

    for qi in range(m):
        qs = q_starts_0[qi]
        qe = q_ends_0[qi]
        if qe <= qs:
            continue
        # Binary search first run with r_ends > qs
        lo = 0
        hi = n_r
        while lo < hi:
            mid = (lo + hi) >> 1
            if r_ends[mid] <= qs:
                lo = mid + 1
            else:
                hi = mid
        i_first = lo
        if i_first >= n_r or r_starts[i_first] >= qe:
            continue

        # Binary search last run with r_starts < qe
        lo2 = i_first
        hi2 = n_r
        while lo2 < hi2:
            mid = (lo2 + hi2) >> 1
            if r_starts[mid] < qe:
                lo2 = mid + 1
            else:
                hi2 = mid
        i_last = lo2 - 1

        if i_first == i_last:
            ov = min(qe, r_ends[i_first]) - max(qs, r_starts[i_first])
            if ov > 0:
                out[qi] = float(ov) * float(r_vals[i_first])
        else:
            # First partial run + interior full runs via cum_area + last partial run
            ov_first = min(qe, r_ends[i_first]) - max(qs, r_starts[i_first])
            ov_last = min(qe, r_ends[i_last]) - max(qs, r_starts[i_last])
            area = 0.0
            if ov_first > 0:
                area += float(ov_first) * float(r_vals[i_first])
            if i_last > i_first + 1:
                area += cum_area[i_last] - cum_area[i_first + 1]
            if ov_last > 0:
                area += float(ov_last) * float(r_vals[i_last])
            out[qi] = area
    return out


@nb.njit(cache=True)
def expand_rle_to_dense_1b(
    r_starts: np.ndarray,
    r_ends: np.ndarray,
    r_vals: np.ndarray,
    region_start_1b: int,
    region_end_1b: int,
) -> np.ndarray:
    """Materialize a 1-bp dense float64 coverage vector on 1-based closed `[region_start_1b, region_end_1b]`."""
    qs = region_start_1b - 1
    qe = region_end_1b
    width = qe - qs
    if width <= 0:
        return np.zeros(0, dtype=np.float64)
    dense = np.zeros(width, dtype=np.float64)
    n_r = len(r_starts)
    if n_r == 0:
        return dense

    lo = 0
    hi = n_r
    while lo < hi:
        mid = (lo + hi) >> 1
        if r_ends[mid] <= qs:
            lo = mid + 1
        else:
            hi = mid

    for idx in range(lo, n_r):
        rs = r_starts[idx]
        if rs >= qe:
            break
        re = r_ends[idx]
        s_rel = max(0, rs - qs)
        e_rel = min(width, re - qs)
        if e_rel > s_rel:
            dense[s_rel:e_rel] = float(r_vals[idx])
    return dense


def _infer_record_rna_strand(
    read: pysam.AlignedSegment, strandedness: str
) -> str:
    """Determine biological RNA strand ('+', '-', or '.') for one aligned segment."""
    if strandedness == "unstranded":
        for tag_name in ("XS", "ts"):
            if read.has_tag(tag_name):
                tv = str(read.get_tag(tag_name))
                if tag_name == "ts" and tv in ("+", "-"):
                    if read.is_reverse:
                        return "-" if tv == "+" else "+"
                    return tv
                if tv in ("+", "-"):
                    return tv
        return "."

    aln_neg = read.is_reverse
    if read.is_paired:
        if read.is_read1:
            same = strandedness == "forward"
        elif read.is_read2:
            same = strandedness == "reverse"
        else:
            same = strandedness == "forward"
    else:
        same = strandedness == "forward"

    if same:
        return "-" if aln_neg else "+"
    return "+" if aln_neg else "-"


def _is_informative_end_read(read: pysam.AlignedSegment, end_kind: str) -> bool:
    """Identify whether `read` carries the biological 5' or 3' end of the RNA molecule.

    For single-end reads, every primary alignment carries its sequenced end.
    For paired-end protocols:
      - In `forward` (ISF, e.g. RAMPAGE / CAGE PE / QuantSeq REV), R1 starts at the 5' end and R2 starts at the 3' end.
      - In `reverse` (ISR), R2 starts at the 5' end and R1 starts at the 3' end.
    """
    if not read.is_paired:
        return True
    # Standard informative mate convention (matching SnakeVerse nrseq_3putr.smk)
    if end_kind == "5p":
        return read.is_read1
    return read.is_read1


def _count_softclip_end_features(
    read: pysam.AlignedSegment, rna_strand: str
) -> Tuple[bool, int]:
    """Detect untemplated 5'-cap G addition and 3'-poly(A) tail length (from soft-clips or BAM poly(A) tags)."""
    cigar = read.cigartuples
    seq = read.query_sequence
    if not cigar or rna_strand not in ("+", "-"):
        return False, 0

    has_cap_g = False
    polya_len = 0

    if seq:
        if rna_strand == "+":
            # Biological 5' is left (cigar[0]), biological 3' is right (cigar[-1])
            if cigar[0][0] == 4 and 1 <= cigar[0][1] <= 3:
                clip5 = seq[: cigar[0][1]].upper()
                if clip5.endswith("G"):
                    has_cap_g = True
            if cigar[-1][0] == 4 and cigar[-1][1] >= 4:
                clip3 = seq[-cigar[-1][1] :].upper()
                a_cnt = clip3.count("A")
                if a_cnt >= max(4, int(0.8 * len(clip3))):
                    polya_len = a_cnt
        else:
            # Biological 5' is genomic right (cigar[-1], complement C -> RNA G), biological 3' is genomic left (cigar[0], complement T -> RNA A)
            if cigar[-1][0] == 4 and 1 <= cigar[-1][1] <= 3:
                clip5 = seq[-cigar[-1][1] :].upper()
                if clip5.startswith("C"):
                    has_cap_g = True
            if cigar[0][0] == 4 and cigar[0][1] >= 4:
                clip3 = seq[: cigar[0][1]].upper()
                t_cnt = clip3.count("T")
                if t_cnt >= max(4, int(0.8 * len(clip3))):
                    polya_len = t_cnt

    # Check basecaller / Iso-Seq / Dorado poly(A) tail length BAM tags (pt:i:, tl:i:, pa:f:, pA:i:)
    if polya_len < 5:
        for tag_name in ("pt", "tl", "pa", "pA"):
            if read.has_tag(tag_name):
                try:
                    tval = float(read.get_tag(tag_name))  # type: ignore[arg-type]
                    if tval >= 5.0:
                        polya_len = max(polya_len, int(round(tval)))
                        break
                except (TypeError, ValueError):
                    continue

    return has_cap_g, polya_len


def _scan_chrom_worker(
    args: Tuple[str, Optional[str], str, bool]
) -> Dict[str, object]:
    """Scan one chromosome (or entire unindexed BAM when `chrom is None`) into raw RLE/SJ/end accumulators."""
    bam_path, chrom, strandedness, collect_ends = args

    pos_events: Dict[Tuple[str, str], List[int]] = collections.defaultdict(list)
    del_events: Dict[Tuple[str, str], List[float]] = collections.defaultdict(list)
    sj_counts: Dict[Tuple[str, int, int, str], List[float]] = {}
    end5_counts: Dict[Tuple[str, str, int], List[int]] = {}
    end3_counts: Dict[Tuple[str, str, int], List[int]] = {}

    rlen_sum = 0
    n_primary = 0
    n_paired = 0

    with pysam.AlignmentFile(bam_path, "rb") as sf:
        iterator = sf.fetch(chrom) if chrom is not None else sf.fetch(until_eof=True)
        for read in iterator:
            flag = read.flag
            # Skip unmapped (0x4), QC-fail (0x200), PCR dup (0x400), supplementary (0x800)
            if flag & 0xE04:
                continue
            ref_name = read.reference_name
            if not ref_name:
                continue
            cigar = read.cigartuples
            if not cigar or read.reference_start < 0:
                continue

            is_secondary = bool(flag & 0x100)
            nh = int(read.get_tag("NH")) if read.has_tag("NH") else (2 if is_secondary else 1)
            if nh < 1:
                nh = 1
            weight = 1.0 / float(nh)

            if not is_secondary:
                n_primary += 1
                if flag & 0x1:
                    n_paired += 1
                qlen = read.query_alignment_length
                rlen_sum += qlen if qlen > 0 else 100

            rna_strand = _infer_record_rna_strand(read, strandedness)

            # Parse CIGAR into exon blocks [b_start_0, b_end_0) and introns [j_start_1b, j_end_1b]
            r_pos = read.reference_start
            b_start: Optional[int] = None
            first_block_start_0 = -1
            last_block_end_0 = -1

            ev_p_plus = pos_events[(ref_name, "+")] if rna_strand in ("+", ".") else None
            ev_d_plus = del_events[(ref_name, "+")] if rna_strand in ("+", ".") else None
            ev_p_minus = pos_events[(ref_name, "-")] if rna_strand in ("-", ".") else None
            ev_d_minus = del_events[(ref_name, "-")] if rna_strand in ("-", ".") else None
            strand_w = weight * (0.5 if rna_strand == "." else 1.0)

            for op, length in cigar:
                if op in (0, 2, 7, 8):
                    if b_start is None:
                        b_start = r_pos
                    r_pos += length
                elif op == 3:  # N splice junction
                    if b_start is not None and r_pos > b_start:
                        if first_block_start_0 < 0:
                            first_block_start_0 = b_start
                        last_block_end_0 = r_pos
                        if ev_p_plus is not None:
                            ev_p_plus.append(b_start)
                            ev_d_plus.append(strand_w)  # type: ignore[union-attr]
                            ev_p_plus.append(r_pos)
                            ev_d_plus.append(-strand_w)  # type: ignore[union-attr]
                        if ev_p_minus is not None:
                            ev_p_minus.append(b_start)
                            ev_d_minus.append(strand_w)  # type: ignore[union-attr]
                            ev_p_minus.append(r_pos)
                            ev_d_minus.append(-strand_w)  # type: ignore[union-attr]
                        b_start = None

                    # Record splice junction once (avoid double counting secondary hits if primary + secondary both present:
                    # STAR SJ.out.tab counts unique alignments once and each multimapper alignment locus with NH>1)
                    j_s1 = r_pos + 1
                    j_e1 = r_pos + length
                    sj_strand = rna_strand
                    if sj_strand == "." and read.has_tag("XS"):
                        xs = str(read.get_tag("XS"))
                        if xs in ("+", "-"):
                            sj_strand = xs
                    sj_key = (ref_name, j_s1, j_e1, sj_strand)
                    entry = sj_counts.get(sj_key)
                    if entry is None:
                        entry = [0.0, 0.0]
                        sj_counts[sj_key] = entry
                    if nh == 1 and not is_secondary:
                        entry[0] += 1.0
                    elif not is_secondary:
                        entry[1] += 1.0
                    r_pos += length

            if b_start is not None and r_pos > b_start:
                if first_block_start_0 < 0:
                    first_block_start_0 = b_start
                last_block_end_0 = r_pos
                if ev_p_plus is not None:
                    ev_p_plus.append(b_start)
                    ev_d_plus.append(strand_w)  # type: ignore[union-attr]
                    ev_p_plus.append(r_pos)
                    ev_d_plus.append(-strand_w)  # type: ignore[union-attr]
                if ev_p_minus is not None:
                    ev_p_minus.append(b_start)
                    ev_d_minus.append(strand_w)  # type: ignore[union-attr]
                    ev_p_minus.append(r_pos)
                    ev_d_minus.append(-strand_w)  # type: ignore[union-attr]

            if (
                collect_ends
                and not is_secondary
                and first_block_start_0 >= 0
                and rna_strand in ("+", "-")
            ):
                has_cap_g, polya_len = _count_softclip_end_features(read, rna_strand)
                if rna_strand == "+":
                    p5_1b = first_block_start_0 + 1
                    p3_1b = last_block_end_0
                else:
                    p5_1b = last_block_end_0
                    p3_1b = first_block_start_0 + 1

                # Record 5' end when single-end, or R1 in forward / R2 in reverse, or cap-G tagged
                rec_5p = (
                    (not (flag & 0x1))
                    or (strandedness == "forward" and bool(flag & 0x40))
                    or (strandedness == "reverse" and bool(flag & 0x80))
                    or has_cap_g
                )
                rec_3p = (
                    (not (flag & 0x1))
                    or (strandedness == "forward" and bool(flag & 0x80))
                    or (strandedness == "reverse" and bool(flag & 0x40))
                    or polya_len >= 4
                )
                # Note: QuantSeq FWD is single-end `forward` (3' end is biological 3' end or 5' start of fragment; handled specifically in end_caller as well)
                if rec_5p:
                    k5 = (ref_name, rna_strand, p5_1b)
                    e5 = end5_counts.get(k5)
                    if e5 is None:
                        end5_counts[k5] = [1, 1 if has_cap_g else 0]
                    else:
                        e5[0] += 1
                        if has_cap_g:
                            e5[1] += 1
                if rec_3p:
                    k3 = (ref_name, rna_strand, p3_1b)
                    e3 = end3_counts.get(k3)
                    if e3 is None:
                        end3_counts[k3] = [1, 1 if polya_len >= 4 else 0]
                    else:
                        e3[0] += 1
                        if polya_len >= 4:
                            e3[1] += 1

    # Compress per-(chrom, strand) events into RLE arrays right inside worker
    rle_out: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    for cs_key, p_list in pos_events.items():
        if not p_list:
            continue
        p_arr = np.asarray(p_list, dtype=np.int32)
        d_arr = np.asarray(del_events[cs_key], dtype=np.float64)
        order = np.argsort(p_arr, kind="mergesort")
        rle_out[cs_key] = _events_to_rle(p_arr[order], d_arr[order])

    return {
        "rle": rle_out,
        "sj": sj_counts,
        "end5": end5_counts,
        "end3": end3_counts,
        "rlen_sum": rlen_sum,
        "n_primary": n_primary,
        "n_paired": n_paired,
    }


def auto_detect_bam_strandedness(
    bam_path: str | Path,
    guide_exons_by_chrom: Optional[Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray]]] = None,
    max_reads: int = 50_000,
) -> str:
    """Infer 'reverse', 'forward', or 'unstranded' from XS/ts tags or guide exon overlaps."""
    fwd_votes = 0
    rev_votes = 0
    seen = 0
    with pysam.AlignmentFile(str(bam_path), "rb") as sf:
        for read in sf.fetch(until_eof=True):
            if read.flag & 0xF04:
                continue
            seen += 1
            tx_strand: Optional[str] = None
            if read.has_tag("XS"):
                xs = str(read.get_tag("XS"))
                if xs in ("+", "-"):
                    tx_strand = xs
            elif guide_exons_by_chrom and read.reference_name in guide_exons_by_chrom:
                ex_s, ex_e, ex_st = guide_exons_by_chrom[read.reference_name]
                pos1 = read.reference_start + 1
                idx = int(np.searchsorted(ex_e, pos1))
                if idx < len(ex_s) and int(ex_s[idx]) <= pos1 <= int(ex_e[idx]):
                    tx_strand = "+" if int(ex_st[idx]) > 0 else "-"

            if tx_strand in ("+", "-"):
                aln_strand = "-" if read.is_reverse else "+"
                if read.is_paired and read.is_read2:
                    same_means_rev = True
                else:
                    same_means_rev = False
                matches = aln_strand == tx_strand
                if same_means_rev:
                    if matches:
                        rev_votes += 1
                    else:
                        fwd_votes += 1
                else:
                    if matches:
                        fwd_votes += 1
                    else:
                        rev_votes += 1
            if seen >= max_reads and (fwd_votes + rev_votes) >= 500:
                break

    tot = fwd_votes + rev_votes
    if tot < 20:
        return "unstranded"
    frac_rev = rev_votes / float(tot)
    if frac_rev >= 0.75:
        return "reverse"
    if frac_rev <= 0.25:
        return "forward"
    return "unstranded"


@dataclass
class SampleBamDigest:
    """In-memory handle to a sample's single-pass RLE coverage, splice junctions, and 5'/3' end tracks."""

    sample_id: str
    strandedness: str
    is_paired: bool
    mean_read_length: float
    n_primary_reads: int
    # Keyed by (chrom, strand in {'+', '-'}) -> (r_starts_0, r_ends_0, r_vals_f32, cum_area_f64)
    rle_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]
    # Keyed by (chrom, j_start_1b, j_end_1b, strand) -> (uniq_reads, mm_reads)
    sj_table: Dict[Tuple[str, int, int, str], Tuple[float, float]]
    # Keyed by (chrom, strand) -> (pos_1b_int32, total_cnt_int32, tagged_cnt_int32)
    end5_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]]
    end3_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]]

    def query_intervals_read_counts(
        self, chrom: str, strand: str, starts_1b: np.ndarray, ends_1b: np.ndarray
    ) -> np.ndarray:
        """Return effective overlapping read counts `base_area / mean_read_length` on 1-based closed intervals."""
        rle = self.rle_by_cs.get((chrom, strand))
        if rle is None or len(starts_1b) == 0:
            return np.zeros(len(starts_1b), dtype=np.float64)
        q_s0 = np.asarray(starts_1b, dtype=np.int32) - 1
        q_e0 = np.asarray(ends_1b, dtype=np.int32)
        areas = query_rle_intervals_area(rle[0], rle[1], rle[2], rle[3], q_s0, q_e0)
        return areas / max(1.0, self.mean_read_length)

    def dense_coverage_1b(
        self, chrom: str, strand: str, start_1b: int, end_1b: int
    ) -> np.ndarray:
        rle = self.rle_by_cs.get((chrom, strand))
        if rle is None:
            return np.zeros(max(0, end_1b - start_1b + 1), dtype=np.float64)
        return expand_rle_to_dense_1b(rle[0], rle[1], rle[2], int(start_1b), int(end_1b))

    def write_sj_tsv(self, path: str | Path) -> None:
        """Write 9-column STAR-compatible SJ.out.tab table directly consumable by `fastJCC --sj`."""
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        with p.open("w", encoding="utf-8", newline="\n") as fh:
            for (chrom, js, je, st), (u_cnt, m_cnt) in sorted(self.sj_table.items()):
                st_code = "1" if st == "+" else ("2" if st == "-" else "0")
                fh.write(f"{chrom}\t{js}\t{je}\t{st_code}\t1\t0\t{u_cnt:.6g}\t{m_cnt:.6g}\t50\n")

    def save_npz(self, path: str | Path) -> None:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        arrays: Dict[str, np.ndarray] = {}
        cs_keys = sorted(self.rle_by_cs.keys())
        for idx, cs in enumerate(cs_keys):
            rs, re, rv, ca = self.rle_by_cs[cs]
            arrays[f"rle_s_{idx}"] = rs
            arrays[f"rle_e_{idx}"] = re
            arrays[f"rle_v_{idx}"] = rv
            arrays[f"rle_c_{idx}"] = ca

        e5_keys = sorted(self.end5_by_cs.keys())
        for idx, cs in enumerate(e5_keys):
            p5, c5, t5 = self.end5_by_cs[cs]
            arrays[f"e5_p_{idx}"] = p5
            arrays[f"e5_c_{idx}"] = c5
            arrays[f"e5_t_{idx}"] = t5

        e3_keys = sorted(self.end3_by_cs.keys())
        for idx, cs in enumerate(e3_keys):
            p3, c3, t3 = self.end3_by_cs[cs]
            arrays[f"e3_p_{idx}"] = p3
            arrays[f"e3_c_{idx}"] = c3
            arrays[f"e3_t_{idx}"] = t3

        sj_items = sorted(self.sj_table.items())
        arrays["sj_starts"] = np.array([k[1] for k, _ in sj_items], dtype=np.int32)
        arrays["sj_ends"] = np.array([k[2] for k, _ in sj_items], dtype=np.int32)
        arrays["sj_uniq"] = np.array([v[0] for _, v in sj_items], dtype=np.float64)
        arrays["sj_mm"] = np.array([v[1] for _, v in sj_items], dtype=np.float64)
        sj_chroms = [k[0] for k, _ in sj_items]
        sj_strands = [k[3] for k, _ in sj_items]

        meta = {
            "sample_id": self.sample_id,
            "strandedness": self.strandedness,
            "is_paired": self.is_paired,
            "mean_read_length": self.mean_read_length,
            "n_primary_reads": self.n_primary_reads,
            "rle_keys": cs_keys,
            "e5_keys": e5_keys,
            "e3_keys": e3_keys,
            "sj_chroms": sj_chroms,
            "sj_strands": sj_strands,
        }
        arrays["meta"] = np.array([json.dumps(meta)])
        np.savez_compressed(p, **arrays)

    @classmethod
    def load_npz(cls, path: str | Path) -> "SampleBamDigest":
        with np.load(path, allow_pickle=False) as arc:
            meta = json.loads(str(arc["meta"][0]))
            rle_by_cs = {}
            for idx, (chrom, strand) in enumerate(meta["rle_keys"]):
                rle_by_cs[(chrom, strand)] = (
                    np.array(arc[f"rle_s_{idx}"], dtype=np.int32),
                    np.array(arc[f"rle_e_{idx}"], dtype=np.int32),
                    np.array(arc[f"rle_v_{idx}"], dtype=np.float32),
                    np.array(arc[f"rle_c_{idx}"], dtype=np.float64),
                )
            end5_by_cs = {}
            for idx, (chrom, strand) in enumerate(meta["e5_keys"]):
                end5_by_cs[(chrom, strand)] = (
                    np.array(arc[f"e5_p_{idx}"], dtype=np.int32),
                    np.array(arc[f"e5_c_{idx}"], dtype=np.int32),
                    np.array(arc[f"e5_t_{idx}"], dtype=np.int32),
                )
            end3_by_cs = {}
            for idx, (chrom, strand) in enumerate(meta["e3_keys"]):
                end3_by_cs[(chrom, strand)] = (
                    np.array(arc[f"e3_p_{idx}"], dtype=np.int32),
                    np.array(arc[f"e3_c_{idx}"], dtype=np.int32),
                    np.array(arc[f"e3_t_{idx}"], dtype=np.int32),
                )
            sj_starts = arc["sj_starts"]
            sj_ends = arc["sj_ends"]
            sj_uniq = arc["sj_uniq"]
            sj_mm = arc["sj_mm"]
            sj_table = {
                (c, int(s), int(e), st): (float(u), float(m))
                for c, s, e, st, u, m in zip(
                    meta["sj_chroms"],
                    sj_starts,
                    sj_ends,
                    meta["sj_strands"],
                    sj_uniq,
                    sj_mm,
                )
            }
            return cls(
                sample_id=str(meta["sample_id"]),
                strandedness=str(meta["strandedness"]),
                is_paired=bool(meta["is_paired"]),
                mean_read_length=float(meta["mean_read_length"]),
                n_primary_reads=int(meta["n_primary_reads"]),
                rle_by_cs=rle_by_cs,
                sj_table=sj_table,
                end5_by_cs=end5_by_cs,
                end3_by_cs=end3_by_cs,
            )


def build_sample_bam_digest(
    bam_path: str | Path,
    sample_id: str,
    strandedness: str = "auto",
    collect_ends: bool = True,
    threads: int = 4,
) -> SampleBamDigest:
    """Scan an indexed or unindexed genome BAM in one pass into a `SampleBamDigest`."""
    bam_str = str(bam_path)
    norm_strand = strandedness.strip().lower()
    if norm_strand == "auto":
        norm_strand = auto_detect_bam_strandedness(bam_str)

    has_idx = False
    chroms: List[str] = []
    with pysam.AlignmentFile(bam_str, "rb") as sf:
        try:
            has_idx = sf.has_index()
        except ValueError:
            has_idx = False
        if has_idx:
            try:
                idx_stats = sf.get_index_statistics()
                chroms = [st.contig for st in idx_stats if st.mapped > 0]
            except Exception:
                chroms = list(sf.references)

    if has_idx and len(chroms) > 1 and threads > 1:
        n_workers = min(int(threads), len(chroms))
        tasks = [(bam_str, c, norm_strand, collect_ends) for c in chroms]
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            partials = list(pool.map(_scan_chrom_worker, tasks))
    elif has_idx and chroms:
        partials = [_scan_chrom_worker((bam_str, c, norm_strand, collect_ends)) for c in chroms]
    else:
        partials = [_scan_chrom_worker((bam_str, None, norm_strand, collect_ends))]

    rle_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    sj_merged: Dict[Tuple[str, int, int, str], List[float]] = {}
    e5_merged: Dict[Tuple[str, str], Dict[int, List[int]]] = collections.defaultdict(dict)
    e3_merged: Dict[Tuple[str, str], Dict[int, List[int]]] = collections.defaultdict(dict)

    tot_rlen = 0
    tot_prim = 0
    tot_paired = 0

    for part in partials:
        tot_rlen += int(part["rlen_sum"])  # type: ignore[arg-type]
        tot_prim += int(part["n_primary"])  # type: ignore[arg-type]
        tot_paired += int(part["n_paired"])  # type: ignore[arg-type]
        for cs_key, rle_tup in part["rle"].items():  # type: ignore[union-attr]
            rle_by_cs[cs_key] = rle_tup
        for sj_k, (u_v, m_v) in part["sj"].items():  # type: ignore[union-attr]
            cur = sj_merged.get(sj_k)
            if cur is None:
                sj_merged[sj_k] = [u_v, m_v]
            else:
                cur[0] += u_v
                cur[1] += m_v
        for (c, st, pos), (cnt, tag_cnt) in part["end5"].items():  # type: ignore[union-attr]
            d5 = e5_merged[(c, st)]
            cur5 = d5.get(pos)
            if cur5 is None:
                d5[pos] = [cnt, tag_cnt]
            else:
                cur5[0] += cnt
                cur5[1] += tag_cnt
        for (c, st, pos), (cnt, tag_cnt) in part["end3"].items():  # type: ignore[union-attr]
            d3 = e3_merged[(c, st)]
            cur3 = d3.get(pos)
            if cur3 is None:
                d3[pos] = [cnt, tag_cnt]
            else:
                cur3[0] += cnt
                cur3[1] += tag_cnt

    end5_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for cs, pos_map in e5_merged.items():
        if not pos_map:
            continue
        ordered_p = sorted(pos_map.keys())
        end5_by_cs[cs] = (
            np.array(ordered_p, dtype=np.int32),
            np.array([pos_map[p][0] for p in ordered_p], dtype=np.int32),
            np.array([pos_map[p][1] for p in ordered_p], dtype=np.int32),
        )

    end3_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for cs, pos_map in e3_merged.items():
        if not pos_map:
            continue
        ordered_p = sorted(pos_map.keys())
        end3_by_cs[cs] = (
            np.array(ordered_p, dtype=np.int32),
            np.array([pos_map[p][0] for p in ordered_p], dtype=np.int32),
            np.array([pos_map[p][1] for p in ordered_p], dtype=np.int32),
        )

    mean_rlen = (float(tot_rlen) / float(tot_prim)) if tot_prim > 0 else 100.0
    is_paired = (tot_paired > 0.5 * tot_prim) if tot_prim > 0 else False

    return SampleBamDigest(
        sample_id=sample_id,
        strandedness=norm_strand,
        is_paired=is_paired,
        mean_read_length=mean_rlen,
        n_primary_reads=tot_prim,
        rle_by_cs=rle_by_cs,
        sj_table={k: (v[0], v[1]) for k, v in sj_merged.items()},
        end5_by_cs=end5_by_cs,
        end3_by_cs=end3_by_cs,
    )
