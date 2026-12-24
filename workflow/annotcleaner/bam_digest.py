"""Single-pass BAM digest producing RLE stranded base coverage, 5'/3'-end pileups, and 6-column splice-junction tables."""

from __future__ import annotations

import array
import collections
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
import json
import multiprocessing as mp
import os
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

import numba as nb
import numpy as np
import pysam

_INT32_ARRAY_CODE = "i" if array.array("i").itemsize == 4 else "l"
_DEFAULT_RLE_WINDOW_BP = 4_194_304  # 4 Mbp -> 32 MB float64 buffer per active strand
_STAGE_BATCH_CAP = 65_536
_END_INC_PLAIN = 1 << 32
_END_INC_TAGGED = (1 << 32) | 1
_END_TAG_MASK = 0xFFFFFFFF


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
    cum_area = _compute_cum_area(r_starts, r_ends, r_vals)
    return r_starts, r_ends, r_vals, cum_area


@nb.njit(cache=True)
def _compute_cum_area(
    r_starts: np.ndarray, r_ends: np.ndarray, r_vals: np.ndarray
) -> np.ndarray:
    n = len(r_starts)
    cum_area = np.zeros(n + 1, dtype=np.float64)
    for i in range(n):
        cum_area[i + 1] = cum_area[i] + float(r_vals[i]) * float(r_ends[i] - r_starts[i])
    return cum_area


@nb.njit(cache=True)
def _scatter_blocks_to_window(
    starts: np.ndarray,
    ends: np.ndarray,
    weights: np.ndarray,
    win_start: int,
    win_end: int,
    buf: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, int]:
    """Scatter coordinate-sorted `[start, end)` block deltas into `[win_start, win_end)` and return `>= win_end` overflow."""
    n = len(starts)
    n_ov = 0
    for i in range(n):
        s = starts[i]
        e = ends[i]
        w = weights[i]
        if s < win_end:
            buf[s - win_start] += w
        else:
            n_ov += 1
        if e < win_end:
            buf[e - win_start] -= w
        else:
            n_ov += 1

    if n_ov == 0:
        return np.empty(0, dtype=np.int32), np.empty(0, dtype=np.float64), 2 * n

    ov_pos = np.empty(n_ov, dtype=np.int32)
    ov_del = np.empty(n_ov, dtype=np.float64)
    k = 0
    for i in range(n):
        s = starts[i]
        e = ends[i]
        w = weights[i]
        if s >= win_end:
            ov_pos[k] = s
            ov_del[k] = w
            k += 1
        if e >= win_end:
            ov_pos[k] = e
            ov_del[k] = -w
            k += 1
    return ov_pos, ov_del, 2 * n - n_ov


@nb.njit(cache=True)
def _flush_delta_window_inplace(
    buf: np.ndarray,
    active_len: int,
    win_start: int,
    running: float,
    r_starts: np.ndarray,
    r_ends: np.ndarray,
    r_vals: np.ndarray,
    out_idx: int,
) -> Tuple[float, int]:
    """Sweep one coordinate delta window into compact RLE runs while zeroing `buf` in place."""
    rel_start = 0
    for i in range(active_len):
        d = buf[i]
        if d != 0.0:
            if i > rel_start and running > 1e-6:
                cur_s = win_start + rel_start
                cur_e = win_start + i
                val32 = np.float32(running)
                if (
                    out_idx > 0
                    and r_ends[out_idx - 1] == cur_s
                    and abs(r_vals[out_idx - 1] - val32) < 1e-5
                ):
                    r_ends[out_idx - 1] = cur_e
                else:
                    r_starts[out_idx] = cur_s
                    r_ends[out_idx] = cur_e
                    r_vals[out_idx] = val32
                    out_idx += 1
            running += d
            if abs(running) <= 1e-9:
                running = 0.0
            buf[i] = 0.0
            rel_start = i

    if active_len > rel_start and running > 1e-6:
        cur_s = win_start + rel_start
        cur_e = win_start + active_len
        val32 = np.float32(running)
        if (
            out_idx > 0
            and r_ends[out_idx - 1] == cur_s
            and abs(r_vals[out_idx - 1] - val32) < 1e-5
        ):
            r_ends[out_idx - 1] = cur_e
        else:
            r_starts[out_idx] = cur_s
            r_ends[out_idx] = cur_e
            r_vals[out_idx] = val32
            out_idx += 1

    return running, out_idx


class _StreamingRleAccumulator:
    """Bounded-memory `O(window_bp)` RLE coverage accumulator for coordinate-sorted BAM streams."""

    __slots__ = (
        "win_cap",
        "win_start",
        "win_end",
        "buf",
        "win_ops",
        "running",
        "overflow",
        "st_s",
        "st_e",
        "st_w",
        "r_starts",
        "r_ends",
        "r_vals",
        "n_runs",
    )

    def __init__(self, contig_len: int = 0, window_bp: int = _DEFAULT_RLE_WINDOW_BP) -> None:
        w_bp = max(64, int(window_bp))
        if contig_len > 0:
            self.win_cap = min(w_bp, max(64, int(contig_len) + 16))
        else:
            self.win_cap = w_bp
        self.win_start = 0
        self.win_end = 0
        self.buf: Optional[np.ndarray] = None
        self.win_ops = 0
        self.running = 0.0
        self.overflow: Dict[int, float] = {}
        self.st_s = array.array(_INT32_ARRAY_CODE)
        self.st_e = array.array(_INT32_ARRAY_CODE)
        self.st_w = array.array("d")
        init_cap = 4096
        self.r_starts = np.empty(init_cap, dtype=np.int32)
        self.r_ends = np.empty(init_cap, dtype=np.int32)
        self.r_vals = np.empty(init_cap, dtype=np.float32)
        self.n_runs = 0

    def _ensure_run_capacity(self, extra: int) -> None:
        needed = self.n_runs + extra
        cur_cap = len(self.r_starts)
        if needed <= cur_cap:
            return
        new_cap = max(needed, cur_cap * 2)
        ns = np.empty(new_cap, dtype=np.int32)
        ne = np.empty(new_cap, dtype=np.int32)
        nv = np.empty(new_cap, dtype=np.float32)
        if self.n_runs > 0:
            ns[: self.n_runs] = self.r_starts[: self.n_runs]
            ne[: self.n_runs] = self.r_ends[: self.n_runs]
            nv[: self.n_runs] = self.r_vals[: self.n_runs]
        self.r_starts = ns
        self.r_ends = ne
        self.r_vals = nv

    def _append_or_extend_run(self, start_0: int, end_0: int, val32: np.float32) -> None:
        if end_0 <= start_0:
            return
        n = self.n_runs
        if n > 0 and self.r_ends[n - 1] == start_0 and abs(float(self.r_vals[n - 1]) - float(val32)) < 1e-5:
            self.r_ends[n - 1] = end_0
            return
        self._ensure_run_capacity(1)
        self.r_starts[n] = start_0
        self.r_ends[n] = end_0
        self.r_vals[n] = val32
        self.n_runs = n + 1

    def _drain_staged(self) -> None:
        n_st = len(self.st_s)
        if n_st == 0:
            return
        if self.buf is None:
            first_pos = int(self.st_s[0])
            self.win_start = (first_pos // self.win_cap) * self.win_cap
            self.win_end = self.win_start + self.win_cap
            self.buf = np.zeros(self.win_cap, dtype=np.float64)

        s_arr = np.frombuffer(self.st_s, dtype=np.int32)
        e_arr = np.frombuffer(self.st_e, dtype=np.int32)
        w_arr = np.frombuffer(self.st_w, dtype=np.float64)
        ov_pos, ov_del, n_in_win = _scatter_blocks_to_window(
            s_arr, e_arr, w_arr, self.win_start, self.win_end, self.buf
        )
        del s_arr, e_arr, w_arr
        self.st_s = array.array(_INT32_ARRAY_CODE)
        self.st_e = array.array(_INT32_ARRAY_CODE)
        self.st_w = array.array("d")
        self.win_ops += int(n_in_win)
        if len(ov_pos) > 0:
            ov = self.overflow
            for idx in range(len(ov_pos)):
                p = int(ov_pos[idx])
                nv = ov.get(p, 0.0) + float(ov_del[idx])
                if abs(nv) <= 1e-12:
                    ov.pop(p, None)
                else:
                    ov[p] = nv

    def _load_overflow_for_current_window(self) -> None:
        if not self.overflow:
            return
        ws = self.win_start
        we = self.win_end
        buf = self.buf
        assert buf is not None
        to_del = []
        for pos, delta in self.overflow.items():
            if ws <= pos < we:
                if delta != 0.0:
                    buf[pos - ws] += delta
                    self.win_ops += 1
                to_del.append(pos)
        for pos in to_del:
            del self.overflow[pos]

    def _flush_current_window(self) -> None:
        assert self.buf is not None
        if self.win_ops > 0:
            extra_bound = min(self.win_cap + 1, self.win_ops + 2)
            self._ensure_run_capacity(extra_bound)
            self.running, self.n_runs = _flush_delta_window_inplace(
                self.buf,
                self.win_cap,
                self.win_start,
                self.running,
                self.r_starts,
                self.r_ends,
                self.r_vals,
                self.n_runs,
            )
            self.win_ops = 0
        elif self.running > 1e-6:
            self._append_or_extend_run(
                self.win_start, self.win_end, np.float32(self.running)
            )

    def advance_to(self, read_start: int) -> None:
        if self.buf is None:
            self.win_start = (read_start // self.win_cap) * self.win_cap
            self.win_end = self.win_start + self.win_cap
            self.buf = np.zeros(self.win_cap, dtype=np.float64)
            if len(self.st_s) > 0:
                self._drain_staged()
            return

        if read_start < self.win_end:
            return

        if len(self.st_s) > 0:
            self._drain_staged()

        target_ws = (read_start // self.win_cap) * self.win_cap
        self._flush_current_window()
        cur_pos = self.win_end

        while self.overflow:
            min_ov = min(self.overflow.keys())
            if min_ov >= target_ws:
                break
            next_ws = (min_ov // self.win_cap) * self.win_cap
            if next_ws > cur_pos and self.running > 1e-6:
                self._append_or_extend_run(cur_pos, next_ws, np.float32(self.running))
            self.win_start = next_ws
            self.win_end = next_ws + self.win_cap
            self._load_overflow_for_current_window()
            self._flush_current_window()
            cur_pos = self.win_end

        if target_ws > cur_pos and self.running > 1e-6:
            self._append_or_extend_run(cur_pos, target_ws, np.float32(self.running))

        self.win_start = target_ws
        self.win_end = target_ws + self.win_cap
        if self.overflow:
            self._load_overflow_for_current_window()

    def add_block(self, b_start: int, b_end: int, weight: float) -> None:
        self.st_s.append(b_start)
        self.st_e.append(b_end)
        self.st_w.append(weight)
        if len(self.st_s) >= _STAGE_BATCH_CAP:
            self._drain_staged()

    def finalize(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        if len(self.st_s) > 0:
            self._drain_staged()
        if self.buf is None:
            empty_i = np.empty(0, dtype=np.int32)
            empty_f = np.empty(0, dtype=np.float64)
            return empty_i, empty_i, np.empty(0, dtype=np.float32), empty_f

        self._flush_current_window()
        cur_pos = self.win_end
        while self.overflow:
            min_ov = min(self.overflow.keys())
            next_ws = (min_ov // self.win_cap) * self.win_cap
            if next_ws > cur_pos and self.running > 1e-6:
                self._append_or_extend_run(cur_pos, next_ws, np.float32(self.running))
            self.win_start = next_ws
            self.win_end = next_ws + self.win_cap
            self._load_overflow_for_current_window()
            self._flush_current_window()
            cur_pos = self.win_end

        n = self.n_runs
        rs = self.r_starts[:n].copy()
        re = self.r_ends[:n].copy()
        rv = self.r_vals[:n].copy()
        self.buf = None
        self.r_starts = np.empty(0, dtype=np.int32)
        self.r_ends = np.empty(0, dtype=np.int32)
        self.r_vals = np.empty(0, dtype=np.float32)
        ca = _compute_cum_area(rs, re, rv)
        return rs, re, rv, ca


def _pack_end_dict_to_arrays(
    pos_map: Dict[int, int]
) -> Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]]:
    if not pos_map:
        return None
    ordered_p = sorted(pos_map.keys())
    n = len(ordered_p)
    p_arr = np.empty(n, dtype=np.int32)
    c_arr = np.empty(n, dtype=np.int32)
    t_arr = np.empty(n, dtype=np.int32)
    for i, p in enumerate(ordered_p):
        packed = pos_map[p]
        p_arr[i] = p
        c_arr[i] = packed >> 32
        t_arr[i] = packed & _END_TAG_MASK
    return p_arr, c_arr, t_arr


def _merge_end_array_tuples(
    a: Tuple[np.ndarray, np.ndarray, np.ndarray],
    b: Tuple[np.ndarray, np.ndarray, np.ndarray],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    merged: Dict[int, int] = {}
    for p_arr, c_arr, t_arr in (a, b):
        for i in range(len(p_arr)):
            p = int(p_arr[i])
            merged[p] = merged.get(p, 0) + ((int(c_arr[i]) << 32) | int(t_arr[i]))
    res = _pack_end_dict_to_arrays(merged)
    assert res is not None
    return res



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
    args: Tuple[str, Optional[str], str, bool, int]
) -> Dict[str, object]:
    """Scan one chromosome (or entire unindexed BAM when `chrom is None`) into compact RLE/SJ/end arrays."""
    bam_path, chrom, strandedness, collect_ends, window_bp = args

    stream_acc: Dict[Tuple[str, str], _StreamingRleAccumulator] = {}
    pos_events: Dict[Tuple[str, str], List[int]] = collections.defaultdict(list)
    del_events: Dict[Tuple[str, str], List[float]] = collections.defaultdict(list)
    sj_counts: Dict[Tuple[str, int, int, str], List[float]] = {}
    end5_packed: Dict[Tuple[str, str], Dict[int, int]] = collections.defaultdict(dict)
    end3_packed: Dict[Tuple[str, str], Dict[int, int]] = collections.defaultdict(dict)

    rlen_sum = 0
    n_primary = 0
    n_paired = 0

    with pysam.AlignmentFile(bam_path, "rb") as sf:
        if chrom is not None:
            use_streaming = True
        else:
            hd = (sf.header.to_dict().get("HD") or {}) if sf.header is not None else {}
            use_streaming = str(hd.get("SO", "")).lower() == "coordinate"

        ref_lens: Dict[str, int] = {}
        if use_streaming:
            for r_name in sf.references:
                try:
                    ref_lens[r_name] = int(sf.get_reference_length(r_name))
                except Exception:
                    ref_lens[r_name] = 0

        def _get_acc(r_name: str, st_char: str) -> _StreamingRleAccumulator:
            key = (r_name, st_char)
            acc = stream_acc.get(key)
            if acc is None:
                acc = _StreamingRleAccumulator(
                    contig_len=ref_lens.get(r_name, 0), window_bp=window_bp
                )
                stream_acc[key] = acc
            return acc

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
            read_start = read.reference_start
            if not cigar or read_start < 0:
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
            strand_w = weight * (0.5 if rna_strand == "." else 1.0)

            acc_plus: Optional[_StreamingRleAccumulator] = None
            acc_minus: Optional[_StreamingRleAccumulator] = None
            ev_p_plus: Optional[List[int]] = None
            ev_d_plus: Optional[List[float]] = None
            ev_p_minus: Optional[List[int]] = None
            ev_d_minus: Optional[List[float]] = None

            if use_streaming:
                if rna_strand in ("+", "."):
                    acc_plus = _get_acc(ref_name, "+")
                    if read_start < acc_plus.win_start:
                        raise ValueError(
                            f"Out-of-order read at {ref_name}:{read_start} < {acc_plus.win_start}; BAM must be coordinate-sorted."
                        )
                    if read_start >= acc_plus.win_end:
                        acc_plus.advance_to(read_start)
                if rna_strand in ("-", "."):
                    acc_minus = _get_acc(ref_name, "-")
                    if read_start < acc_minus.win_start:
                        raise ValueError(
                            f"Out-of-order read at {ref_name}:{read_start} < {acc_minus.win_start}; BAM must be coordinate-sorted."
                        )
                    if read_start >= acc_minus.win_end:
                        acc_minus.advance_to(read_start)
            else:
                if rna_strand in ("+", "."):
                    ev_p_plus = pos_events[(ref_name, "+")]
                    ev_d_plus = del_events[(ref_name, "+")]
                if rna_strand in ("-", "."):
                    ev_p_minus = pos_events[(ref_name, "-")]
                    ev_d_minus = del_events[(ref_name, "-")]

            # Parse CIGAR into exon blocks [b_start_0, b_end_0) and introns [j_start_1b, j_end_1b]
            r_pos = read_start
            b_start: Optional[int] = None
            first_block_start_0 = -1
            last_block_end_0 = -1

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
                        if acc_plus is not None:
                            acc_plus.add_block(b_start, r_pos, strand_w)
                        elif ev_p_plus is not None:
                            ev_p_plus.append(b_start)
                            ev_d_plus.append(strand_w)  # type: ignore[union-attr]
                            ev_p_plus.append(r_pos)
                            ev_d_plus.append(-strand_w)  # type: ignore[union-attr]
                        if acc_minus is not None:
                            acc_minus.add_block(b_start, r_pos, strand_w)
                        elif ev_p_minus is not None:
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
                if acc_plus is not None:
                    acc_plus.add_block(b_start, r_pos, strand_w)
                elif ev_p_plus is not None:
                    ev_p_plus.append(b_start)
                    ev_d_plus.append(strand_w)  # type: ignore[union-attr]
                    ev_p_plus.append(r_pos)
                    ev_d_plus.append(-strand_w)  # type: ignore[union-attr]
                if acc_minus is not None:
                    acc_minus.add_block(b_start, r_pos, strand_w)
                elif ev_p_minus is not None:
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
                cs_key = (ref_name, rna_strand)
                if rec_5p:
                    d5 = end5_packed[cs_key]
                    d5[p5_1b] = d5.get(p5_1b, 0) + (
                        _END_INC_TAGGED if has_cap_g else _END_INC_PLAIN
                    )
                if rec_3p:
                    d3 = end3_packed[cs_key]
                    d3[p3_1b] = d3.get(p3_1b, 0) + (
                        _END_INC_TAGGED if polya_len >= 4 else _END_INC_PLAIN
                    )

    # Compress per-(chrom, strand) tracks into compact RLE & end arrays right inside worker
    rle_out: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    if use_streaming:
        for cs_key in list(stream_acc.keys()):
            acc = stream_acc.pop(cs_key)
            rle_tup = acc.finalize()
            if len(rle_tup[0]) > 0:
                rle_out[cs_key] = rle_tup
    else:
        for cs_key in list(pos_events.keys()):
            p_list = pos_events.pop(cs_key)
            d_list = del_events.pop(cs_key)
            if not p_list:
                continue
            p_arr = np.asarray(p_list, dtype=np.int32)
            d_arr = np.asarray(d_list, dtype=np.float64)
            del p_list, d_list
            order = np.argsort(p_arr, kind="mergesort")
            rle_out[cs_key] = _events_to_rle(p_arr[order], d_arr[order])

    end5_out: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for cs_key in list(end5_packed.keys()):
        arr_tup = _pack_end_dict_to_arrays(end5_packed.pop(cs_key))
        if arr_tup is not None:
            end5_out[cs_key] = arr_tup

    end3_out: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for cs_key in list(end3_packed.keys()):
        arr_tup = _pack_end_dict_to_arrays(end3_packed.pop(cs_key))
        if arr_tup is not None:
            end3_out[cs_key] = arr_tup

    return {
        "rle": rle_out,
        "sj": sj_counts,
        "end5": end5_out,
        "end3": end3_out,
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


class SampleBamDigest:
    """In-memory handle to a sample's single-pass RLE coverage, splice junctions, and 5'/3' end tracks.

    Stores splice junctions in compact coordinate-sorted NumPy arrays per `(chrom, strand)` (`sj_by_cs`,
    24 bytes/junction) when loaded from `.digest.npz`, materializing the legacy `sj_table` dict lazily
    only if accessed directly.
    """

    def __init__(
        self,
        sample_id: str,
        strandedness: str,
        is_paired: bool,
        mean_read_length: float,
        n_primary_reads: int,
        rle_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
        sj_table: Optional[Dict[Tuple[str, int, int, str], Tuple[float, float]]] = None,
        end5_by_cs: Optional[Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]]] = None,
        end3_by_cs: Optional[Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]]] = None,
        *,
        sj_by_cs: Optional[
            Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]
        ] = None,
    ) -> None:
        self.sample_id = sample_id
        self.strandedness = strandedness
        self.is_paired = is_paired
        self.mean_read_length = mean_read_length
        self.n_primary_reads = n_primary_reads
        self.rle_by_cs = rle_by_cs
        self._sj_table = sj_table
        self._sj_by_cs = sj_by_cs
        self.end5_by_cs = end5_by_cs if end5_by_cs is not None else {}
        self.end3_by_cs = end3_by_cs if end3_by_cs is not None else {}

    @property
    def sj_table(self) -> Dict[Tuple[str, int, int, str], Tuple[float, float]]:
        if self._sj_table is None:
            tbl: Dict[Tuple[str, int, int, str], Tuple[float, float]] = {}
            if self._sj_by_cs:
                for (chrom, st), (s_arr, e_arr, u_arr, m_arr) in self._sj_by_cs.items():
                    for js, je, u_v, m_v in zip(
                        s_arr.tolist(), e_arr.tolist(), u_arr.tolist(), m_arr.tolist()
                    ):
                        tbl[(chrom, int(js), int(je), st)] = (float(u_v), float(m_v))
            self._sj_table = tbl
        return self._sj_table

    @sj_table.setter
    def sj_table(self, value: Dict[Tuple[str, int, int, str], Tuple[float, float]]) -> None:
        self._sj_table = value
        self._sj_by_cs = None

    @property
    def sj_by_cs(
        self,
    ) -> Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
        if self._sj_by_cs is None:
            grouped: Dict[Tuple[str, str], List[Tuple[int, int, float, float]]] = (
                collections.defaultdict(list)
            )
            if self._sj_table:
                for (chrom, js, je, st), (u_v, m_v) in self._sj_table.items():
                    grouped[(chrom, st)].append((int(js), int(je), float(u_v), float(m_v)))
            built: Dict[
                Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]
            ] = {}
            for cs, rows in grouped.items():
                rows.sort(key=lambda r: (r[0], r[1]))
                built[cs] = (
                    np.array([r[0] for r in rows], dtype=np.int32),
                    np.array([r[1] for r in rows], dtype=np.int32),
                    np.array([r[2] for r in rows], dtype=np.float64),
                    np.array([r[3] for r in rows], dtype=np.float64),
                )
            self._sj_by_cs = built
        return self._sj_by_cs

    def get_sj(self, chrom: str, js1: int, je1: int, strand: str) -> Tuple[float, float]:
        """Binary-search `(uniq_reads, mm_reads)` for `(chrom, js1, je1, strand)` in `O(log J)` time."""
        if self._sj_table is not None and self._sj_by_cs is None:
            return self._sj_table.get((chrom, js1, je1, strand), (0.0, 0.0))
        arrs = self.sj_by_cs.get((chrom, strand))
        if arrs is None:
            return (0.0, 0.0)
        s_arr, e_arr, u_arr, m_arr = arrs
        lo = int(np.searchsorted(s_arr, js1, side="left"))
        hi = int(np.searchsorted(s_arr, js1, side="right"))
        for idx in range(lo, hi):
            if int(e_arr[idx]) == je1:
                return (float(u_arr[idx]), float(m_arr[idx]))
        return (0.0, 0.0)

    def iter_sjs_in_region(
        self, chrom: str, strand: str, start_1b: int, end_1b: int
    ) -> Iterable[Tuple[int, int, float, float]]:
        """Yield `(js1, je1, uniq_reads, mm_reads)` within `[start_1b, end_1b]` via binary search."""
        arrs = self.sj_by_cs.get((chrom, strand))
        if arrs is None:
            return
        s_arr, e_arr, u_arr, m_arr = arrs
        lo = int(np.searchsorted(s_arr, int(start_1b), side="left"))
        hi = int(np.searchsorted(s_arr, int(end_1b), side="right"))
        for idx in range(lo, hi):
            je = int(e_arr[idx])
            if je <= end_1b:
                yield (int(s_arr[idx]), je, float(u_arr[idx]), float(m_arr[idx]))

    def accumulate_sjs(
        self,
        tot_max_map: Optional[Dict[Tuple[str, int, int, str], float]] = None,
        tot_sum_map: Optional[Dict[Tuple[str, int, int, str], float]] = None,
        uniq_max_map: Optional[Dict[Tuple[str, int, int, str], float]] = None,
        whitelist_by_cs: Optional[Dict[Tuple[str, str], Set[Tuple[int, int]]]] = None,
    ) -> None:
        """Accumulate splice-junction counts into target dicts without materializing `sj_table`."""
        for (chrom, st), (s_arr, e_arr, u_arr, m_arr) in self.sj_by_cs.items():
            target_strands = (st,) if st in ("+", "-") else ("+", "-")
            for s_char in target_strands:
                wl: Optional[Set[Tuple[int, int]]] = None
                if whitelist_by_cs is not None:
                    wl = whitelist_by_cs.get((chrom, s_char))
                    if not wl:
                        continue
                for js, je, u_cnt, m_cnt in zip(
                    s_arr.tolist(), e_arr.tolist(), u_arr.tolist(), m_arr.tolist()
                ):
                    if wl is not None and (js, je) not in wl:
                        continue
                    k = (chrom, js, je, s_char)
                    tot = u_cnt + 0.5 * m_cnt
                    if uniq_max_map is not None and u_cnt > uniq_max_map[k]:
                        uniq_max_map[k] = u_cnt
                    if tot_max_map is not None and tot > tot_max_map[k]:
                        tot_max_map[k] = tot
                    if tot_sum_map is not None:
                        tot_sum_map[k] += tot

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
        rows: List[Tuple[str, int, int, str, float, float]] = []
        for (chrom, st), (s_arr, e_arr, u_arr, m_arr) in self.sj_by_cs.items():
            for js, je, u_cnt, m_cnt in zip(
                s_arr.tolist(), e_arr.tolist(), u_arr.tolist(), m_arr.tolist()
            ):
                rows.append((chrom, js, je, st, u_cnt, m_cnt))
        rows.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
        with p.open("w", encoding="utf-8", newline="\n") as fh:
            for chrom, js, je, st, u_cnt, m_cnt in rows:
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

        sj_cs_map = self.sj_by_cs
        sj_keys = sorted(sj_cs_map.keys())
        for idx, cs in enumerate(sj_keys):
            s_a, e_a, u_a, m_a = sj_cs_map[cs]
            arrays[f"sj_s_{idx}"] = s_a
            arrays[f"sj_e_{idx}"] = e_a
            arrays[f"sj_u_{idx}"] = u_a
            arrays[f"sj_m_{idx}"] = m_a

        meta = {
            "sample_id": self.sample_id,
            "strandedness": self.strandedness,
            "is_paired": self.is_paired,
            "mean_read_length": self.mean_read_length,
            "n_primary_reads": self.n_primary_reads,
            "rle_keys": cs_keys,
            "e5_keys": e5_keys,
            "e3_keys": e3_keys,
            "sj_keys": sj_keys,
        }
        arrays["meta"] = np.array([json.dumps(meta)])
        np.savez_compressed(p, **arrays)

    @classmethod
    def load_npz(
        cls,
        path: str | Path,
        *,
        load_rle: bool = True,
        load_sjs: bool = True,
        load_ends: bool = True,
        chrom_filter: Optional[str] = None,
    ) -> "SampleBamDigest":
        with np.load(path, allow_pickle=False) as arc:
            meta = json.loads(str(arc["meta"][0]))
            rle_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
            if load_rle:
                for idx, (chrom, strand) in enumerate(meta["rle_keys"]):
                    if chrom_filter is not None and chrom != chrom_filter:
                        continue
                    rle_by_cs[(chrom, strand)] = (
                        np.asarray(arc[f"rle_s_{idx}"], dtype=np.int32),
                        np.asarray(arc[f"rle_e_{idx}"], dtype=np.int32),
                        np.asarray(arc[f"rle_v_{idx}"], dtype=np.float32),
                        np.asarray(arc[f"rle_c_{idx}"], dtype=np.float64),
                    )

            end5_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
            end3_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
            if load_ends:
                for idx, (chrom, strand) in enumerate(meta["e5_keys"]):
                    if chrom_filter is not None and chrom != chrom_filter:
                        continue
                    end5_by_cs[(chrom, strand)] = (
                        np.asarray(arc[f"e5_p_{idx}"], dtype=np.int32),
                        np.asarray(arc[f"e5_c_{idx}"], dtype=np.int32),
                        np.asarray(arc[f"e5_t_{idx}"], dtype=np.int32),
                    )
                for idx, (chrom, strand) in enumerate(meta["e3_keys"]):
                    if chrom_filter is not None and chrom != chrom_filter:
                        continue
                    end3_by_cs[(chrom, strand)] = (
                        np.asarray(arc[f"e3_p_{idx}"], dtype=np.int32),
                        np.asarray(arc[f"e3_c_{idx}"], dtype=np.int32),
                        np.asarray(arc[f"e3_t_{idx}"], dtype=np.int32),
                    )

            sj_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
            if load_sjs:
                if "sj_keys" in meta:
                    for idx, (chrom, strand) in enumerate(meta["sj_keys"]):
                        if chrom_filter is not None and chrom != chrom_filter:
                            continue
                        sj_by_cs[(chrom, strand)] = (
                            np.asarray(arc[f"sj_s_{idx}"], dtype=np.int32),
                            np.asarray(arc[f"sj_e_{idx}"], dtype=np.int32),
                            np.asarray(arc[f"sj_u_{idx}"], dtype=np.float64),
                            np.asarray(arc[f"sj_m_{idx}"], dtype=np.float64),
                        )
                else:
                    # Backwards-compatible loader for pre-existing `.digest.npz` archives
                    sj_starts = np.asarray(arc["sj_starts"], dtype=np.int32)
                    sj_ends = np.asarray(arc["sj_ends"], dtype=np.int32)
                    sj_uniq = np.asarray(arc["sj_uniq"], dtype=np.float64)
                    sj_mm = np.asarray(arc["sj_mm"], dtype=np.float64)
                    buckets: Dict[Tuple[str, str], array.array] = {}
                    for i, (c, st) in enumerate(zip(meta["sj_chroms"], meta["sj_strands"])):
                        if chrom_filter is not None and c != chrom_filter:
                            continue
                        b = buckets.get((c, st))
                        if b is None:
                            b = array.array(_INT32_ARRAY_CODE)
                            buckets[(c, st)] = b
                        b.append(i)
                    for cs, buf in buckets.items():
                        idxs = np.frombuffer(buf, dtype=np.int32)
                        s_sub = sj_starts[idxs].copy()
                        e_sub = sj_ends[idxs].copy()
                        u_sub = sj_uniq[idxs].copy()
                        m_sub = sj_mm[idxs].copy()
                        # `sj_items` in legacy archives was sorted by `(chrom, start, end, strand)`
                        sj_by_cs[cs] = (s_sub, e_sub, u_sub, m_sub)

            return cls(
                sample_id=str(meta["sample_id"]),
                strandedness=str(meta["strandedness"]),
                is_paired=bool(meta["is_paired"]),
                mean_read_length=float(meta["mean_read_length"]),
                n_primary_reads=int(meta["n_primary_reads"]),
                rle_by_cs=rle_by_cs,
                sj_table=None,
                end5_by_cs=end5_by_cs,
                end3_by_cs=end3_by_cs,
                sj_by_cs=sj_by_cs,
            )


@dataclass(frozen=True)
class LazyBamDigest:
    """Lightweight handle to a `.digest.npz` on disk so cohort stages stream one sample at a time."""

    path: Path
    sample_id: str

    def load(
        self,
        *,
        load_rle: bool = True,
        load_sjs: bool = True,
        load_ends: bool = False,
        chrom_filter: Optional[str] = None,
    ) -> SampleBamDigest:
        return SampleBamDigest.load_npz(
            self.path,
            load_rle=load_rle,
            load_sjs=load_sjs,
            load_ends=load_ends,
            chrom_filter=chrom_filter,
        )


DigestInput = Union[SampleBamDigest, LazyBamDigest]


def open_digest(
    item: DigestInput,
    *,
    load_rle: bool = True,
    load_sjs: bool = True,
    load_ends: bool = False,
    chrom_filter: Optional[str] = None,
) -> SampleBamDigest:
    """Return an in-memory `SampleBamDigest`, loading selectively from disk when `item` is a `LazyBamDigest`."""
    if isinstance(item, SampleBamDigest):
        return item
    return item.load(
        load_rle=load_rle,
        load_sjs=load_sjs,
        load_ends=load_ends,
        chrom_filter=chrom_filter,
    )


def build_sample_bam_digest(
    bam_path: str | Path,
    sample_id: str,
    strandedness: str = "auto",
    collect_ends: bool = True,
    threads: int = 4,
    window_bp: int = _DEFAULT_RLE_WINDOW_BP,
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
                idx_stats = sorted(
                    (st for st in sf.get_index_statistics() if st.mapped > 0),
                    key=lambda st: st.mapped,
                    reverse=True,
                )
                chroms = [st.contig for st in idx_stats]
            except Exception:
                chroms = list(sf.references)

    rle_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    sj_merged: Dict[Tuple[str, int, int, str], List[float]] = {}
    end5_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    end3_by_cs: Dict[Tuple[str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

    tot_rlen = 0
    tot_prim = 0
    tot_paired = 0

    def _fold_partial(part: Dict[str, object]) -> None:
        nonlocal tot_rlen, tot_prim, tot_paired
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
        for cs_key, e5_tup in part["end5"].items():  # type: ignore[union-attr]
            prev5 = end5_by_cs.get(cs_key)
            end5_by_cs[cs_key] = (
                e5_tup if prev5 is None else _merge_end_array_tuples(prev5, e5_tup)
            )
        for cs_key, e3_tup in part["end3"].items():  # type: ignore[union-attr]
            prev3 = end3_by_cs.get(cs_key)
            end3_by_cs[cs_key] = (
                e3_tup if prev3 is None else _merge_end_array_tuples(prev3, e3_tup)
            )

    if has_idx and len(chroms) > 1 and threads > 1:
        n_workers = min(int(threads), len(chroms))
        tasks = [(bam_str, c, norm_strand, collect_ends, int(window_bp)) for c in chroms]
        ctx_method = "forkserver" if (os.name != "nt" and "forkserver" in mp.get_all_start_methods()) else "spawn"
        with ProcessPoolExecutor(max_workers=n_workers, mp_context=mp.get_context(ctx_method)) as pool:
            futures = [pool.submit(_scan_chrom_worker, t) for t in tasks]
            for fut in as_completed(futures):
                _fold_partial(fut.result())
    elif has_idx and chroms:
        for c in chroms:
            _fold_partial(_scan_chrom_worker((bam_str, c, norm_strand, collect_ends, int(window_bp))))
    else:
        _fold_partial(_scan_chrom_worker((bam_str, None, norm_strand, collect_ends, int(window_bp))))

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
