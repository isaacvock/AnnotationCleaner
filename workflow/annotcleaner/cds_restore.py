"""Tiered CDS/ORF calling and guide/catalog metadata inheritance.

Supports a 100% self-contained 4-tier native caller (`engine: native`, default):
  - Tier 1 (`exact_chain`): exact intron-chain CDS transfer from `guide_gtf` / `catalog_gtf`
  - Tier 2 (`projected_atg`): canonical donor start-codon projection + 50-nt EJC NMD classification
  - Tier 3 (`shared_exon_frame_projection`): `ORFanage`-style in-frame coding overlap (`ILPI`) maximization
    for novel isoforms where alternative 5' TSSs or exon skipping remove the canonical start codon
  - Tier 4 (`ab_initio_native`): empirical in-frame hexamer LLR + Fickett TESTCODE periodicity + Kozak +
    GC-adjusted random-ORF extreme-value length caller for novel unannotated loci (`MSTRG.*`)

Also supports optional external engines (`orfanage`, `td2`, and `orfanage_then_td2`) either via
pre-executed Snakemake rule outputs (`orfanage_gtf_path` / `td2_pep_path`) or direct CLI invocation.
"""

from __future__ import annotations

import collections
from dataclasses import dataclass
import math
from pathlib import Path
import re
import shlex
import subprocess
import tempfile
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numba as nb
import numpy as np
import pandas as pd
import pyfaidx

from .gtf_graph import (
    GeneLocus,
    TranscriptModel,
    TranscriptomeGTF,
    load_gtf,
    merge_closed_intervals,
)


STOP_CODONS = {"TAA", "TAG", "TGA"}
RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")

NONCODING_BIOTYPE_KEYWORDS = (
    "lncrna",
    "lincrna",
    "antisense",
    "pseudogene",
    "mirna",
    "snrna",
    "snorna",
    "rrna",
    "misc_rna",
    "scRNA",
    "scarna",
    "vault_rna",
    "ribozyme",
    "srna",
    "tec",
    "non_coding",
)

# Fickett (1982) Nucleic Acids Research 10(17):5303-5318 TESTCODE tables
_FICKETT_POS_BINS = np.array([1.9, 1.8, 1.7, 1.6, 1.5, 1.4, 1.3, 1.2, 1.1, 0.0], dtype=np.float64)
_FICKETT_POS_PROB = {
    "A": np.array([0.94, 0.68, 0.84, 0.93, 0.58, 0.68, 0.45, 0.34, 0.20, 0.22], dtype=np.float64),
    "C": np.array([0.80, 0.70, 0.70, 0.81, 0.66, 0.48, 0.51, 0.33, 0.30, 0.23], dtype=np.float64),
    "G": np.array([0.90, 0.88, 0.74, 0.64, 0.53, 0.48, 0.27, 0.16, 0.08, 0.08], dtype=np.float64),
    "T": np.array([0.97, 0.97, 0.91, 0.68, 0.69, 0.44, 0.54, 0.20, 0.09, 0.09], dtype=np.float64),
}
_FICKETT_COMP_BINS = np.array([0.33, 0.31, 0.29, 0.27, 0.25, 0.23, 0.21, 0.17, 0.0], dtype=np.float64)
_FICKETT_COMP_PROB = {
    "A": np.array([0.28, 0.49, 0.44, 0.55, 0.62, 0.49, 0.67, 0.65, 0.81], dtype=np.float64),
    "C": np.array([0.82, 0.64, 0.51, 0.64, 0.59, 0.59, 0.43, 0.44, 0.39], dtype=np.float64),
    "G": np.array([0.40, 0.54, 0.47, 0.64, 0.64, 0.73, 0.41, 0.41, 0.33], dtype=np.float64),
    "T": np.array([0.28, 0.24, 0.39, 0.40, 0.55, 0.75, 0.56, 0.69, 0.51], dtype=np.float64),
}
_FICKETT_POS_WEIGHTS = {"A": 0.26, "C": 0.18, "G": 0.31, "T": 0.33}
_FICKETT_COMP_WEIGHTS = {"A": 0.11, "C": 0.12, "G": 0.15, "T": 0.14}


def _extract_spliced_rna_seq(
    fasta: pyfaidx.Fasta, chrom: str, strand: str, exons: Tuple[Tuple[int, int], ...]
) -> str:
    if chrom not in fasta:
        alt = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
        if alt not in fasta:
            return ""
        chrom = alt
    chunks = [str(fasta[chrom][s - 1 : e]) for s, e in exons]
    genomic = "".join(chunks).upper()
    if strand == "-":
        return genomic.translate(RC_TABLE)[::-1]
    return genomic


def _genomic_pos_to_rna_offset(
    exons: Tuple[Tuple[int, int], ...], strand: str, genomic_pos_1b: int
) -> Optional[int]:
    """Map a 1-based genomic exonic coordinate to 0-based 5'->3' spliced RNA offset."""
    cum = 0
    total_len = sum(e - s + 1 for s, e in exons)
    for s, e in exons:
        if s <= genomic_pos_1b <= e:
            g_off = cum + (genomic_pos_1b - s)
            return g_off if strand == "+" else (total_len - 1 - g_off)
        cum += e - s + 1
    return None


def _rna_offset_to_genomic_pos(
    exons: Tuple[Tuple[int, int], ...], strand: str, rna_offset_0b: int
) -> Optional[int]:
    total_len = sum(e - s + 1 for s, e in exons)
    if rna_offset_0b < 0 or rna_offset_0b >= total_len:
        return None
    g_off = rna_offset_0b if strand == "+" else (total_len - 1 - rna_offset_0b)
    cum = 0
    for s, e in exons:
        w = e - s + 1
        if g_off < cum + w:
            return s + (g_off - cum)
        cum += w
    return None


def _last_ejc_rna_offset(tx: TranscriptModel, rna_len: int) -> Optional[int]:
    if len(tx.exons) < 2:
        return None
    if tx.strand == "+":
        last_exon_len = tx.exons[-1][1] - tx.exons[-1][0] + 1
    else:
        last_exon_len = tx.exons[0][1] - tx.exons[0][0] + 1
    return rna_len - last_exon_len - 1


def _is_nmd_by_50nt_rule(
    tx: TranscriptModel, rna_len: int, cds_end_rna_excl_stop: int
) -> bool:
    """Return True when the 3'-most base of the stop codon lies >50 nt upstream of the last exon-exon junction."""
    last_ejc = _last_ejc_rna_offset(tx, rna_len)
    if last_ejc is None:
        return False
    stop_end_rna = min(rna_len - 1, cds_end_rna_excl_stop + 3)
    return stop_end_rna < (last_ejc - 50)


def _kozak_score(rna_seq: str, atg_pos: int) -> float:
    """Score eukaryotic Kozak initiation context around `atg_pos` (`0.0` to `1.0`)."""
    score = 0.15
    if atg_pos >= 3:
        b_m3 = rna_seq[atg_pos - 3]
        if b_m3 == "A":
            score += 0.50
        elif b_m3 == "G":
            score += 0.45
    if atg_pos + 3 < len(rna_seq) and rna_seq[atg_pos + 3] == "G":
        score += 0.25
    for off in (-4, -2, -1):
        p = atg_pos + off
        if 0 <= p < len(rna_seq) and rna_seq[p] in ("C", "G"):
            score += 0.05
    return min(1.0, score)


def _fickett_testcode_score(orf_seq: str) -> float:
    """Compute Fickett (1982) 3-periodic base-position asymmetry + composition coding score."""
    n = len(orf_seq)
    if n < 30:
        return 0.5
    p0 = orf_seq[0::3]
    p1 = orf_seq[1::3]
    p2 = orf_seq[2::3]
    valid_n = float(sum(orf_seq.count(b) for b in "ACGT"))
    if valid_n < 15.0:
        return 0.5

    total = 0.0
    for base in ("A", "C", "G", "T"):
        c0 = p0.count(base)
        c1 = p1.count(base)
        c2 = p2.count(base)
        pos_val = float(max(c0, c1, c2)) / float(min(c0, c1, c2) + 1)
        comp_val = float(c0 + c1 + c2) / valid_n

        pos_idx = 0
        while pos_idx < len(_FICKETT_POS_BINS) - 1 and pos_val < _FICKETT_POS_BINS[pos_idx]:
            pos_idx += 1
        comp_idx = 0
        while comp_idx < len(_FICKETT_COMP_BINS) - 1 and comp_val < _FICKETT_COMP_BINS[comp_idx]:
            comp_idx += 1

        total += (
            _FICKETT_POS_PROB[base][pos_idx] * _FICKETT_POS_WEIGHTS[base]
            + _FICKETT_COMP_PROB[base][comp_idx] * _FICKETT_COMP_WEIGHTS[base]
        )
    return float(total)


@nb.njit(cache=True)
def _accumulate_hexamers_numba(
    seq_u8: np.ndarray, step: int, counts: np.ndarray
) -> int:
    """Accumulate base-4 hexamer indices (`0..4095`) along `seq_u8` (`A=0,C=1,G=2,T=3,other>=4`)."""
    n = len(seq_u8)
    added = 0
    for i in range(0, n - 5, step):
        b0 = seq_u8[i]
        b1 = seq_u8[i + 1]
        b2 = seq_u8[i + 2]
        b3 = seq_u8[i + 3]
        b4 = seq_u8[i + 4]
        b5 = seq_u8[i + 5]
        if (b0 | b1 | b2 | b3 | b4 | b5) < 4:
            idx = (
                (int(b0) << 10)
                | (int(b1) << 8)
                | (int(b2) << 6)
                | (int(b3) << 4)
                | (int(b4) << 2)
                | int(b5)
            )
            counts[idx] += 1.0
            added += 1
    return added


@nb.njit(cache=True)
def _score_inframe_hexamer_llr_numba(seq_u8: np.ndarray, llr_table: np.ndarray) -> float:
    """Compute mean in-frame hexamer log-likelihood ratio across codons (`step = 3`)."""
    n = len(seq_u8)
    acc = 0.0
    cnt = 0
    for i in range(0, n - 5, 3):
        b0 = seq_u8[i]
        b1 = seq_u8[i + 1]
        b2 = seq_u8[i + 2]
        b3 = seq_u8[i + 3]
        b4 = seq_u8[i + 4]
        b5 = seq_u8[i + 5]
        if (b0 | b1 | b2 | b3 | b4 | b5) < 4:
            idx = (
                (int(b0) << 10)
                | (int(b1) << 8)
                | (int(b2) << 6)
                | (int(b3) << 4)
                | (int(b4) << 2)
                | int(b5)
            )
            acc += llr_table[idx]
            cnt += 1
    return (acc / float(cnt)) if cnt > 0 else 0.0


_ASCII_BASE_LUT = np.full(256, 4, dtype=np.uint8)
_ASCII_BASE_LUT[ord("A")] = 0
_ASCII_BASE_LUT[ord("C")] = 1
_ASCII_BASE_LUT[ord("G")] = 2
_ASCII_BASE_LUT[ord("T")] = 3


def _encode_seq_u8(seq: str) -> np.ndarray:
    return _ASCII_BASE_LUT[np.frombuffer(seq.encode("ascii", errors="replace"), dtype=np.uint8)]


@dataclass
class EmpiricalCodingModel:
    """Calibrated empirical hexamer + Fickett + Kozak + GC-extreme-value ORF coding scorer."""

    llr_table: np.ndarray
    has_empirical_hexamers: bool
    n_coding_tx: int
    n_bg_hexamers: int

    @classmethod
    def fit(
        cls,
        fasta: Optional[pyfaidx.Fasta],
        reference_gtfs: Sequence[Optional[TranscriptomeGTF]],
        max_train_tx: int = 8000,
    ) -> "EmpiricalCodingModel":
        coding_counts = np.ones(4096, dtype=np.float64)
        bg_counts = np.ones(4096, dtype=np.float64)
        if fasta is None:
            return cls(
                llr_table=np.zeros(4096, dtype=np.float64),
                has_empirical_hexamers=False,
                n_coding_tx=0,
                n_bg_hexamers=0,
            )

        seen_struct: Set[int] = set()
        n_cod_tx = 0
        n_cod_hex = 0
        n_bg_hex = 0

        for src in reference_gtfs:
            if src is None:
                continue
            for tx in src.iter_transcripts():
                if n_cod_tx >= max_train_tx and n_bg_hex >= 250_000:
                    break
                sh = tx.struct_hash
                if sh in seen_struct:
                    continue
                seen_struct.add(sh)

                if tx.cds_genomic_range is not None and tx.cds_length >= 150:
                    cds_b = tx.cds_blocks
                    cds_seq = _extract_spliced_rna_seq(fasta, tx.chrom, tx.strand, cds_b)
                    init_off = (3 - (tx.cds_initial_phase % 3)) % 3
                    if len(cds_seq) - init_off >= 120:
                        arr_c = _encode_seq_u8(cds_seq[init_off:])
                        n_cod_hex += int(_accumulate_hexamers_numba(arr_c, 3, coding_counts))
                        n_cod_tx += 1

                    # Extract 3'-UTR sequence as realistic background non-coding sequence
                    rna_seq = _extract_spliced_rna_seq(fasta, tx.chrom, tx.strand, tx.exons)
                    cds_end_coord = cds_b[-1][1] if tx.strand == "+" else cds_b[0][0]
                    end_off = _genomic_pos_to_rna_offset(tx.exons, tx.strand, cds_end_coord)
                    if end_off is not None and len(rna_seq) - (end_off + 4) >= 80:
                        utr3_arr = _encode_seq_u8(rna_seq[end_off + 4 :])
                        n_bg_hex += int(_accumulate_hexamers_numba(utr3_arr, 1, bg_counts))
                else:
                    bio_low = (tx.transcript_biotype or tx.gene_biotype or "").lower()
                    if any(kw in bio_low for kw in NONCODING_BIOTYPE_KEYWORDS) and tx.spliced_length >= 150:
                        nc_seq = _extract_spliced_rna_seq(fasta, tx.chrom, tx.strand, tx.exons)
                        if len(nc_seq) >= 150:
                            n_bg_hex += int(_accumulate_hexamers_numba(_encode_seq_u8(nc_seq), 1, bg_counts))

        has_hex = n_cod_tx >= 20 and n_cod_hex >= 1000 and n_bg_hex >= 1000
        if has_hex:
            p_cod = coding_counts / np.sum(coding_counts)
            p_bg = bg_counts / np.sum(bg_counts)
            llr = np.log(p_cod) - np.log(p_bg)
        else:
            llr = np.zeros(4096, dtype=np.float64)

        return cls(
            llr_table=llr,
            has_empirical_hexamers=has_hex,
            n_coding_tx=n_cod_tx,
            n_bg_hexamers=n_bg_hex,
        )

    def score_candidate_orf(
        self, rna_seq: str, atg_pos: int, stop_pos: int
    ) -> Tuple[float, float, float, float]:
        """Return `(coding_prob, hex_llr, fickett_score, kozak_score)` for `rna_seq[atg_pos:stop_pos]`."""
        orf_seq = rna_seq[atg_pos:stop_pos]
        orf_nt = len(orf_seq)
        rna_nt = max(orf_nt, len(rna_seq))

        gc_cnt = rna_seq.count("G") + rna_seq.count("C")
        at_cnt = rna_seq.count("A") + rna_seq.count("T")
        gc_frac = float(gc_cnt) / float(max(1, gc_cnt + at_cnt))
        gc_frac = min(0.85, max(0.15, gc_frac))

        # Exact per-codon random stop probability under transcript GC content
        p_stop = ((1.0 - gc_frac) ** 2) * (1.0 + gc_frac) / 8.0
        n_codons = max(1, orf_nt // 3)
        surv_one = (1.0 - p_stop) ** max(1, n_codons - 1)
        n_trials = max(1.0, float(rna_nt) / 64.0)
        # Extreme-value p-value for maximum random ATG->STOP ORF in a non-coding transcript of length rna_nt
        if surv_one < 1e-7:
            p_len = min(1.0, n_trials * surv_one)
        else:
            p_len = 1.0 - ((1.0 - min(0.999999, surv_one)) ** n_trials)
        z_len = -math.log10(max(1e-12, p_len))

        fickett = _fickett_testcode_score(orf_seq)
        kozak = _kozak_score(rna_seq, atg_pos)
        z_fickett = (fickett - 0.74) / 0.15
        z_kozak = kozak - 0.35

        if self.has_empirical_hexamers:
            hex_llr = float(_score_inframe_hexamer_llr_numba(_encode_seq_u8(orf_seq), self.llr_table))
            z_hex = hex_llr / 0.15
            logit = -1.60 + 0.85 * z_len + 0.75 * z_fickett + 0.90 * z_hex + 0.45 * z_kozak
        else:
            hex_llr = 0.0
            logit = -1.50 + 1.05 * z_len + 0.85 * z_fickett + 0.50 * z_kozak

        logit = max(-30.0, min(30.0, logit))
        prob = 1.0 / (1.0 + math.exp(-logit))
        return float(prob), float(hex_llr), float(fickett), float(kozak)


def _shared_inframe_segments_on_tx(
    tx: TranscriptModel, donor: TranscriptModel
) -> Tuple[Dict[int, List[Tuple[int, int]]], int]:
    """Compute exact 0-based RNA segments on `tx` sharing `donor`'s coding reading frame in `O(|E|)` time.

    Returns `(frame_0_1_2 -> [(rna_start_0b, rna_end_0b), ...], donor_effective_cds_nt)`.
    """
    d_blocks = donor.cds_blocks
    if not d_blocks:
        return {}, 0

    t_exons = tx.exons
    tx_total = tx.spliced_length
    d_total = sum(e - s + 1 for s, e in d_blocks)

    # Precompute cumulative genomic block offsets
    t_cum = [0] * len(t_exons)
    acc = 0
    for i, (s, e) in enumerate(t_exons):
        t_cum[i] = acc
        acc += e - s + 1

    d_cum = [0] * len(d_blocks)
    acc_d = 0
    for j, (s, e) in enumerate(d_blocks):
        d_cum[j] = acc_d
        acc_d += e - s + 1

    init_codon_off = (3 - (donor.cds_initial_phase % 3)) % 3
    by_frame: Dict[int, List[Tuple[int, int]]] = {0: [], 1: [], 2: []}

    i = 0
    j = 0
    while i < len(t_exons) and j < len(d_blocks):
        ts, te = t_exons[i]
        ds, de = d_blocks[j]
        if te < ds:
            i += 1
            continue
        if de < ts:
            j += 1
            continue

        ov_s = max(ts, ds)
        ov_e = min(te, de)
        if ov_e >= ov_s:
            ov_len = ov_e - ov_s + 1
            if tx.strand == "+":
                r0 = t_cum[i] + (ov_s - ts)
                d0 = d_cum[j] + (ov_s - ds)
            else:
                r0 = tx_total - 1 - (t_cum[i] + (ov_e - ts))
                d0 = d_total - 1 - (d_cum[j] + (ov_e - ds))
            r1 = r0 + ov_len - 1
            c0 = (init_codon_off + d0) % 3
            req_frame = (r0 - c0) % 3
            by_frame[req_frame].append((r0, r1))

        if te <= de:
            i += 1
        else:
            j += 1

    for f in (0, 1, 2):
        if len(by_frame[f]) > 1:
            by_frame[f].sort()
    return by_frame, d_total


def _overlap_bp_with_segments(
    orf_start_0b: int, orf_end_0b: int, segs: Sequence[Tuple[int, int]]
) -> int:
    tot = 0
    for s0, s1 in segs:
        if s1 < orf_start_0b:
            continue
        if s0 > orf_end_0b:
            break
        tot += min(orf_end_0b, s1) - max(orf_start_0b, s0) + 1
    return tot


def _build_cds_updated_tx(
    tx: TranscriptModel,
    cds_start_rna_0b: int,
    cds_end_rna_excl_stop_0b: int,
    rna_len: int,
    cds_origin: str,
    donor: Optional[TranscriptModel] = None,
    initial_phase: int = 0,
    extra_updates: Optional[Dict[str, str]] = None,
) -> Optional[TranscriptModel]:
    g_pos1 = _rna_offset_to_genomic_pos(tx.exons, tx.strand, cds_start_rna_0b)
    g_pos2 = _rna_offset_to_genomic_pos(tx.exons, tx.strand, cds_end_rna_excl_stop_0b)
    if g_pos1 is None or g_pos2 is None:
        return None
    cds_range = (min(g_pos1, g_pos2), max(g_pos1, g_pos2))
    is_nmd = _is_nmd_by_50nt_rule(tx, rna_len, cds_end_rna_excl_stop_0b)
    if is_nmd:
        biotype = "nonsense_mediated_decay"
    elif tx.transcript_biotype in ("", "novel_spliced", "novel_single_exon"):
        biotype = (donor.transcript_biotype if (donor and donor.transcript_biotype) else "") or "protein_coding"
    else:
        biotype = tx.transcript_biotype

    extra = dict(tx.extra_attrs)
    extra["cds_origin"] = cds_origin
    if extra_updates:
        extra.update(extra_updates)

    return TranscriptModel(
        transcript_id=tx.transcript_id,
        gene_id=tx.gene_id,
        chrom=tx.chrom,
        strand=tx.strand,
        exons=tx.exons,
        source=tx.source,
        gene_name=tx.gene_name or (donor.gene_name if donor else ""),
        gene_biotype=tx.gene_biotype or (donor.gene_biotype if donor else ""),
        transcript_name=tx.transcript_name,
        transcript_biotype=biotype,
        tags=tx.tags,
        cds_genomic_range=cds_range,
        cds_initial_phase=initial_phase,
        extra_attrs=extra,
    )


def project_guide_cds_onto_transcript(
    tx: TranscriptModel,
    donor_txs: List[TranscriptModel],
    fasta: Optional[pyfaidx.Fasta] = None,
    min_orf_nt: int = 90,
    min_ilpi: float = 0.20,
    min_inframe_bp: int = 45,
    allow_non_aug: bool = False,
) -> TranscriptModel:
    """Project a reference CDS onto `tx` using Tiers 1–3 (`exact_chain` -> `projected_atg` -> `frame_projected`)."""
    if tx.cds_genomic_range is not None or not donor_txs:
        return tx

    coding_donors = [
        d for d in donor_txs if d.cds_genomic_range is not None and d.cds_length >= 60
    ]
    if not coding_donors:
        return tx

    coding_donors.sort(key=lambda d: d.canonical_priority_key(), reverse=True)

    # --- Tier 1: Exact intron-chain match (or single-exon containment) ---
    for donor in coding_donors:
        if donor.cds_genomic_range is None:
            continue
        same_structure = (
            (tx.is_multi_exon and donor.introns == tx.introns)
            or (not tx.is_multi_exon and not donor.is_multi_exon)
        )
        if same_structure:
            cs, ce = donor.cds_genomic_range
            if cs >= tx.start and ce <= tx.end:
                extra = dict(tx.extra_attrs)
                extra["cds_origin"] = f"exact_chain:{donor.transcript_id}"
                return TranscriptModel(
                    transcript_id=tx.transcript_id,
                    gene_id=tx.gene_id,
                    chrom=tx.chrom,
                    strand=tx.strand,
                    exons=tx.exons,
                    source=tx.source,
                    gene_name=tx.gene_name or donor.gene_name,
                    gene_biotype=tx.gene_biotype or donor.gene_biotype,
                    transcript_name=tx.transcript_name,
                    transcript_biotype=tx.transcript_biotype
                    or donor.transcript_biotype
                    or "protein_coding",
                    tags=tx.tags,
                    cds_genomic_range=(cs, ce),
                    cds_initial_phase=donor.cds_initial_phase,
                    extra_attrs=extra,
                )

    if fasta is None:
        return tx

    rna_seq = _extract_spliced_rna_seq(fasta, tx.chrom, tx.strand, tx.exons)
    rna_len = len(rna_seq)
    if rna_len < max(60, min_orf_nt):
        return tx

    # --- Tier 2: Canonical donor start-codon projection ---
    tier2_result: Optional[Tuple[TranscriptModel, float, bool]] = None
    for donor in coding_donors:
        assert donor.cds_genomic_range is not None
        if donor.cds_initial_phase != 0:
            continue
        start_codon_genomic = (
            donor.cds_genomic_range[0]
            if tx.strand == "+"
            else donor.cds_genomic_range[1]
        )
        atg_rna = _genomic_pos_to_rna_offset(tx.exons, tx.strand, start_codon_genomic)
        if atg_rna is None or atg_rna + max(60, min_orf_nt) > rna_len:
            continue
        if rna_seq[atg_rna : atg_rna + 3] not in ("ATG", "CTG", "GTG"):
            continue

        stop_rna: Optional[int] = None
        for pos in range(atg_rna + 3, rna_len - 2, 3):
            if rna_seq[pos : pos + 3] in STOP_CODONS:
                stop_rna = pos
                break
        if stop_rna is None:
            continue

        cds_end_rna = stop_rna - 1
        cds_nt = cds_end_rna - atg_rna + 1
        if cds_nt < max(60, min_orf_nt):
            continue

        segs_by_f, d_len = _shared_inframe_segments_on_tx(tx, donor)
        inframe_bp = _overlap_bp_with_segments(atg_rna, cds_end_rna, segs_by_f.get(atg_rna % 3, ()))
        ilpi = float(inframe_bp) / float(max(1, d_len))
        built = _build_cds_updated_tx(
            tx=tx,
            cds_start_rna_0b=atg_rna,
            cds_end_rna_excl_stop_0b=cds_end_rna,
            rna_len=rna_len,
            cds_origin=f"projected_atg:{donor.transcript_id}",
            donor=donor,
        )
        if built is not None:
            is_nmd = built.transcript_biotype == "nonsense_mediated_decay"
            # Accept immediately unless it hits a tiny early frameshift stop (<150 nt, low ILPI, NMD)
            if not (is_nmd and cds_nt < 150 and ilpi < min_ilpi):
                return built
            if tier2_result is None:
                tier2_result = (built, ilpi, is_nmd)

    # --- Tier 3: ORFanage-style shared-exon reading-frame projection (ILPI maximization) ---
    valid_starts = ("ATG", "CTG", "GTG") if allow_non_aug else ("ATG",)
    best_t3_key: Optional[Tuple[int, float, int, Tuple[int, int, int, int, int], int, float]] = None
    best_t3_tx: Optional[TranscriptModel] = None
    best_t3_ilpi = 0.0

    for donor in coding_donors:
        segs_by_frame, d_cds_nt = _shared_inframe_segments_on_tx(tx, donor)
        if d_cds_nt < 60:
            continue

        for frame, segs in segs_by_frame.items():
            if not segs:
                continue
            max_possible_bp = sum(s1 - s0 + 1 for s0, s1 in segs)
            if max_possible_bp < min_inframe_bp or (max_possible_bp / float(d_cds_nt)) < min_ilpi:
                continue

            # Partition `frame` into maximal stop-codon-terminated windows
            window_start = frame
            for pos in range(frame, rna_len - 2, 3):
                codon = rna_seq[pos : pos + 3]
                if codon not in STOP_CODONS:
                    continue
                stop_rna = pos
                cds_end_rna = stop_rna - 1
                if cds_end_rna - window_start + 1 >= min_orf_nt:
                    # Quick overlap check between [window_start, cds_end_rna] and shared coding segments
                    win_bp = _overlap_bp_with_segments(window_start, cds_end_rna, segs)
                    if win_bp >= min_inframe_bp:
                        # Scanning ribosome rule (ORFanage FIRST tie-breaker within stop-free frame):
                        # check ATGs from 5'-most to 3'-most inside [window_start, stop_rna - min_orf_nt]
                        for cand_atg in range(window_start, stop_rna - min_orf_nt + 1, 3):
                            if rna_seq[cand_atg : cand_atg + 3] not in valid_starts:
                                continue
                            inframe_bp = _overlap_bp_with_segments(cand_atg, cds_end_rna, segs)
                            ilpi = float(inframe_bp) / float(d_cds_nt)
                            if inframe_bp < min_inframe_bp or ilpi < min_ilpi:
                                break
                            is_nmd = _is_nmd_by_50nt_rule(tx, rna_len, cds_end_rna)
                            kozak = _kozak_score(rna_seq, cand_atg)
                            rank_key = (
                                0 if is_nmd else 1,
                                round(ilpi, 4),
                                inframe_bp,
                                donor.canonical_priority_key(),
                                -cand_atg,
                                round(kozak, 3),
                            )
                            if best_t3_key is None or rank_key > best_t3_key:
                                built = _build_cds_updated_tx(
                                    tx=tx,
                                    cds_start_rna_0b=cand_atg,
                                    cds_end_rna_excl_stop_0b=cds_end_rna,
                                    rna_len=rna_len,
                                    cds_origin=f"frame_projected:{donor.transcript_id}:ilpi={ilpi:.3f}",
                                    donor=donor,
                                )
                                if built is not None:
                                    best_t3_key = rank_key
                                    best_t3_tx = built
                                    best_t3_ilpi = ilpi
                            # In the same stop-free interval, upstream-most ATG strictly dominates inframe_bp & scanning order
                            break
                window_start = stop_rna + 3

    if tier2_result is not None:
        t2_tx, t2_ilpi, _ = tier2_result
        if (
            best_t3_tx is not None
            and best_t3_tx.transcript_biotype != "nonsense_mediated_decay"
            and best_t3_ilpi >= max(0.50, 3.0 * t2_ilpi)
        ):
            return best_t3_tx
        return t2_tx

    if best_t3_tx is not None:
        return best_t3_tx

    return tx


def _is_eligible_for_ab_initio_cds(
    tx: TranscriptModel,
    gloc: GeneLocus,
    has_coding_donors: bool,
    call_on_noncoding_genes: bool = False,
) -> bool:
    """Prevent *ab initio* ORF callers from inventing CDSs on known non-coding reference transcripts."""
    if tx.cds_genomic_range is not None:
        return False
    origin = str(tx.extra_attrs.get("cleaner_origin", "")).strip().lower()
    if origin in ("guide", "guide_end_updated", "catalog_promoted", "catalog_rescued"):
        return False
    # If origin wasn't tagged (e.g. Route A pruning of an off-the-shelf reference GTF), never invent CDSs on reference transcripts!
    if not origin and not tx.transcript_id.startswith("MSTRG."):
        return False
    if not call_on_noncoding_genes and not has_coding_donors:
        bio_low = f"{gloc.gene_biotype} {tx.gene_biotype} {tx.transcript_biotype}".lower()
        if any(kw in bio_low for kw in NONCODING_BIOTYPE_KEYWORDS):
            return False
    return True


def call_ab_initio_cds_on_transcript(
    tx: TranscriptModel,
    fasta: pyfaidx.Fasta,
    coding_model: EmpiricalCodingModel,
    min_ab_initio_orf_nt: int = 150,
    min_coding_prob: float = 0.70,
) -> Tuple[TranscriptModel, float]:
    """Tier-4 native *ab initio* ORF caller for novel transcripts lacking homologous reference CDSs."""
    if tx.cds_genomic_range is not None:
        return tx, 1.0
    rna_seq = _extract_spliced_rna_seq(fasta, tx.chrom, tx.strand, tx.exons)
    rna_len = len(rna_seq)
    if rna_len < min_ab_initio_orf_nt + 3:
        return tx, 0.0

    best_cand: Optional[Tuple[float, bool, int, int]] = None  # (eff_score, is_nmd, atg_pos, cds_end_rna)
    best_raw_prob = 0.0

    for frame in (0, 1, 2):
        window_start = frame
        for pos in range(frame, rna_len - 2, 3):
            if rna_seq[pos : pos + 3] not in STOP_CODONS:
                continue
            stop_rna = pos
            cds_end_rna = stop_rna - 1
            if cds_end_rna - window_start + 1 >= min_ab_initio_orf_nt:
                # Locate 5'-most canonical ATG in this stop-free reading frame interval
                for cand_atg in range(window_start, stop_rna - min_ab_initio_orf_nt + 1, 3):
                    if rna_seq[cand_atg : cand_atg + 3] == "ATG":
                        prob, _, _, _ = coding_model.score_candidate_orf(rna_seq, cand_atg, stop_rna)
                        is_nmd = _is_nmd_by_50nt_rule(tx, rna_len, cds_end_rna)
                        eff_score = prob - (0.03 if is_nmd else 0.0)
                        if prob > best_raw_prob:
                            best_raw_prob = prob
                        if prob >= min_coding_prob and (
                            best_cand is None or eff_score > best_cand[0]
                        ):
                            best_cand = (eff_score, is_nmd, cand_atg, cds_end_rna)
                        break
            window_start = stop_rna + 3

    if best_cand is None:
        return tx, best_raw_prob

    _, _, atg_pos, cds_end_rna = best_cand
    prob_final, _, _, _ = coding_model.score_candidate_orf(rna_seq, atg_pos, cds_end_rna + 1)
    built = _build_cds_updated_tx(
        tx=tx,
        cds_start_rna_0b=atg_pos,
        cds_end_rna_excl_stop_0b=cds_end_rna,
        rna_len=rna_len,
        cds_origin=f"ab_initio_native:prob={prob_final:.3f}",
        extra_updates={"coding_prob": f"{prob_final:.3f}"},
    )
    if built is None:
        return tx, best_raw_prob
    return built, prob_final


def _index_reference_donors(
    guide_gtf: Optional[TranscriptomeGTF],
    catalog_gtf: Optional[TranscriptomeGTF],
) -> Tuple[
    Dict[str, List[TranscriptModel]],
    Dict[Tuple[str, str], List[Tuple[int, int, Tuple[Tuple[int, int], ...], GeneLocus]]],
]:
    """Index donor transcripts both by `gene_id` and by `(chrom, strand)` merged exonic intervals."""
    by_gene: Dict[str, List[TranscriptModel]] = collections.defaultdict(list)
    spatial: Dict[Tuple[str, str], List[Tuple[int, int, Tuple[Tuple[int, int], ...], GeneLocus]]] = (
        collections.defaultdict(list)
    )
    seen_gene_src: Set[Tuple[int, str]] = set()
    for src_idx, src in enumerate((guide_gtf, catalog_gtf)):
        if src is None:
            continue
        for gid, gloc in src.genes.items():
            by_gene[gid].extend(gloc.transcripts)
            if (src_idx, gid) not in seen_gene_src:
                seen_gene_src.add((src_idx, gid))
                merged_ex = merge_closed_intervals(
                    [ex for t in gloc.transcripts for ex in t.exons], merge_abutting=True
                )
                if merged_ex:
                    spatial[(gloc.chrom, gloc.strand)].append(
                        (merged_ex[0][0], merged_ex[-1][1], merged_ex, gloc)
                    )
    for cs in spatial:
        spatial[cs].sort(key=lambda item: (item[0], item[1]))
    return by_gene, spatial


def _intervals_overlap_bp(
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


def _find_spatial_donors_for_locus(
    gloc: GeneLocus,
    spatial_index: Dict[Tuple[str, str], List[Tuple[int, int, Tuple[Tuple[int, int], ...], GeneLocus]]],
) -> Tuple[List[TranscriptModel], Optional[GeneLocus]]:
    entries = spatial_index.get((gloc.chrom, gloc.strand))
    if not entries:
        return [], None
    g_ex = merge_closed_intervals([ex for t in gloc.transcripts for ex in t.exons], merge_abutting=True)
    if not g_ex:
        return [], None
    gs, ge = g_ex[0][0], g_ex[-1][1]
    best_ov = 0
    best_ref: Optional[GeneLocus] = None
    donors: List[TranscriptModel] = []
    for es, ee, ref_ex, ref_g in entries:
        if ee < gs:
            continue
        if es > ge:
            break
        ov = _intervals_overlap_bp(g_ex, ref_ex)
        if ov > 0:
            donors.extend(ref_g.transcripts)
            if ov > best_ov:
                best_ov = ov
                best_ref = ref_g
    return donors, best_ref


def write_coding_template_gtf(
    output_path: str | Path,
    guide_gtf: Optional[TranscriptomeGTF],
    catalog_gtf: Optional[TranscriptomeGTF],
) -> int:
    """Write a deduplicated reference template GTF containing only coding transcripts for `ORFanage`."""
    genes: Dict[str, GeneLocus] = {}
    chrom_order: List[str] = []
    seen_chroms: Set[str] = set()
    seen_tx_ids: Set[str] = set()
    seen_struct: Set[Tuple[int, Tuple[int, int], int]] = set()
    n_written = 0

    for src in (guide_gtf, catalog_gtf):
        if src is None:
            continue
        for c in src.chrom_order:
            if c not in seen_chroms:
                seen_chroms.add(c)
                chrom_order.append(c)
        for gid, gloc in src.genes.items():
            for tx in gloc.transcripts:
                if tx.cds_genomic_range is None or tx.cds_length < 60:
                    continue
                sig = (tx.struct_hash, tx.cds_genomic_range, tx.cds_initial_phase)
                if sig in seen_struct:
                    continue
                seen_struct.add(sig)
                tid = tx.transcript_id
                if tid in seen_tx_ids:
                    sfx = 2
                    while f"{tid}_tmpl{sfx}" in seen_tx_ids:
                        sfx += 1
                    tid = f"{tid}_tmpl{sfx}"
                seen_tx_ids.add(tid)
                t_copy = TranscriptModel(
                    transcript_id=tid,
                    gene_id=gloc.gene_id,
                    chrom=tx.chrom,
                    strand=tx.strand,
                    exons=tx.exons,
                    source=tx.source,
                    gene_name=tx.gene_name or gloc.gene_name,
                    gene_biotype=tx.gene_biotype or gloc.gene_biotype,
                    transcript_name=tx.transcript_name,
                    transcript_biotype=tx.transcript_biotype,
                    tags=tx.tags,
                    cds_genomic_range=tx.cds_genomic_range,
                    cds_initial_phase=tx.cds_initial_phase,
                )
                if gid not in genes:
                    genes[gid] = GeneLocus(
                        gene_id=gid,
                        chrom=gloc.chrom,
                        strand=gloc.strand,
                        transcripts=[],
                        gene_name=gloc.gene_name,
                        gene_biotype=gloc.gene_biotype,
                    )
                genes[gid].transcripts.append(t_copy)
                n_written += 1

    TranscriptomeGTF(genes=genes, chrom_order=chrom_order).write_gtf(output_path, emit_utrs=False)
    return n_written


def export_cdsless_transcripts_fasta(
    gtf: TranscriptomeGTF,
    fasta_path: str | Path,
    output_fasta: str | Path,
    guide_gtf: Optional[TranscriptomeGTF] = None,
    catalog_gtf: Optional[TranscriptomeGTF] = None,
    override_reference: bool = False,
) -> int:
    """Export sense-strand spliced mRNA FASTA for transcripts eligible for `TD2` ORF calling."""
    donors_by_gene, spatial_idx = _index_reference_donors(guide_gtf, catalog_gtf)
    out_p = Path(output_fasta)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    n_exported = 0

    fa = pyfaidx.Fasta(str(fasta_path), as_raw=True, sequence_always_upper=True)
    try:
        with out_p.open("w", encoding="utf-8", newline="\n") as fh:
            for gid, gloc in gtf.genes.items():
                donors = donors_by_gene.get(gid, [])
                if not donors:
                    donors, _ = _find_spatial_donors_for_locus(gloc, spatial_idx)
                has_cod_donors = any(d.cds_genomic_range is not None for d in donors)
                for tx in gloc.transcripts:
                    if not override_reference:
                        if not _is_eligible_for_ab_initio_cds(tx, gloc, has_cod_donors):
                            continue
                    elif tx.cds_genomic_range is not None:
                        continue
                    seq = _extract_spliced_rna_seq(fa, tx.chrom, tx.strand, tx.exons)
                    if len(seq) < 90:
                        continue
                    fh.write(f">{tx.transcript_id}\n")
                    for i in range(0, len(seq), 80):
                        fh.write(seq[i : i + 80] + "\n")
                    n_exported += 1
    finally:
        fa.close()
    return n_exported


def apply_orfanage_cds_gtf(
    target_gtf: TranscriptomeGTF,
    orfanage_gtf_path: str | Path,
    fasta: Optional[pyfaidx.Fasta] = None,
) -> int:
    """Import `ORFanage` CDS coordinates onto CDS-less transcripts in `target_gtf`, normalizing trailing stop codons."""
    orf_p = Path(orfanage_gtf_path)
    if not orf_p.exists() or orf_p.stat().st_size == 0:
        return 0
    orf_gtf = load_gtf(orf_p, drop_unstranded=False, min_spliced_length=1)
    orf_by_tid = orf_gtf.transcript_map()
    n_applied = 0

    for gloc in target_gtf.genes.values():
        new_txs: List[TranscriptModel] = []
        for tx in gloc.transcripts:
            if tx.cds_genomic_range is not None:
                new_txs.append(tx)
                continue
            otx = orf_by_tid.get(tx.transcript_id)
            if otx is None or otx.cds_genomic_range is None:
                new_txs.append(tx)
                continue

            cs, ce = otx.cds_genomic_range
            init_ph = otx.cds_initial_phase
            biotype = tx.transcript_biotype

            if fasta is not None:
                rna_seq = _extract_spliced_rna_seq(fasta, tx.chrom, tx.strand, tx.exons)
                start_g = cs if tx.strand == "+" else ce
                end_g = ce if tx.strand == "+" else cs
                r_s = _genomic_pos_to_rna_offset(tx.exons, tx.strand, start_g)
                r_e = _genomic_pos_to_rna_offset(tx.exons, tx.strand, end_g)
                if r_s is not None and r_e is not None and r_e > r_s + 5:
                    # ORFanage / gclib CDS spans through the 3-nt stop codon; strip trailing stop codon for uniformity
                    if rna_seq[r_e - 2 : r_e + 1] in STOP_CODONS:
                        r_e -= 3
                        g1 = _rna_offset_to_genomic_pos(tx.exons, tx.strand, r_s)
                        g2 = _rna_offset_to_genomic_pos(tx.exons, tx.strand, r_e)
                        if g1 is not None and g2 is not None:
                            cs, ce = min(g1, g2), max(g1, g2)
                    is_nmd = _is_nmd_by_50nt_rule(tx, len(rna_seq), r_e)
                    biotype = "nonsense_mediated_decay" if is_nmd else (
                        "protein_coding"
                        if biotype in ("", "novel_spliced", "novel_single_exon")
                        else biotype
                    )

            if biotype in ("", "novel_spliced", "novel_single_exon"):
                biotype = "protein_coding"
            extra = dict(tx.extra_attrs)
            extra["cds_origin"] = "orfanage"
            new_txs.append(
                TranscriptModel(
                    transcript_id=tx.transcript_id,
                    gene_id=tx.gene_id,
                    chrom=tx.chrom,
                    strand=tx.strand,
                    exons=tx.exons,
                    source=tx.source,
                    gene_name=tx.gene_name,
                    gene_biotype=tx.gene_biotype,
                    transcript_name=tx.transcript_name,
                    transcript_biotype=biotype,
                    tags=tx.tags,
                    cds_genomic_range=(cs, ce),
                    cds_initial_phase=init_ph,
                    extra_attrs=extra,
                )
            )
            n_applied += 1
        gloc.transcripts = new_txs
    return n_applied


_TD2_SCORE_RE = re.compile(r"psauron_score=([0-9.eE+-]+)")
_TD2_TYPE_RE = re.compile(r"ORF\s+type:([A-Za-z0-9_]+)")


def apply_td2_pep_predictions(
    target_gtf: TranscriptomeGTF,
    td2_pep_path: str | Path,
    fasta: pyfaidx.Fasta,
    allow_partial_orfs: bool = False,
) -> int:
    """Parse `TD2.Predict` `.TD2.pep` headers and project spliced mRNA ORFs onto genomic `TranscriptModel`s."""
    pep_p = Path(td2_pep_path)
    if not pep_p.exists() or pep_p.stat().st_size == 0:
        return 0

    best_by_tx: Dict[str, Tuple[float, int, int, str]] = {}
    with pep_p.open("r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            if not raw.startswith(">"):
                continue
            line = raw.strip()
            parts = line.split(" ")
            if len(parts) < 2:
                continue
            loc_tok = parts[-1]
            if ":" not in loc_tok or not loc_tok.endswith(")"):
                continue
            # Match TD2/Predict.py:337-346 header parsing
            tx_id = ":".join(loc_tok.split(":")[:-1])
            coord_part = loc_tok.split(":")[-1]
            orf_strand = coord_part[-2]
            if orf_strand != "+":
                continue
            rng_str = coord_part[:-3]
            if "-" not in rng_str:
                continue
            try:
                c_a, c_b = (int(x) for x in rng_str.split("-", 1))
            except ValueError:
                continue
            low_1b, high_1b = min(c_a, c_b), max(c_a, c_b)

            m_type = _TD2_TYPE_RE.search(line)
            orf_type = m_type.group(1) if m_type else "complete"
            if not allow_partial_orfs and orf_type != "complete":
                continue

            m_sc = _TD2_SCORE_RE.search(line)
            score = float(m_sc.group(1)) if m_sc else 1.0

            prev = best_by_tx.get(tx_id)
            if prev is None or (score, high_1b - low_1b) > (prev[0], prev[2] - prev[1]):
                best_by_tx[tx_id] = (score, low_1b, high_1b, orf_type)

    if not best_by_tx:
        return 0

    n_applied = 0
    for gloc in target_gtf.genes.values():
        new_txs: List[TranscriptModel] = []
        for tx in gloc.transcripts:
            if tx.cds_genomic_range is not None or tx.transcript_id not in best_by_tx:
                new_txs.append(tx)
                continue
            score, low_1b, high_1b, orf_type = best_by_tx[tx.transcript_id]
            rna_seq = _extract_spliced_rna_seq(fasta, tx.chrom, tx.strand, tx.exons)
            rna_len = len(rna_seq)
            start_0b = max(0, low_1b - 1)
            end_0b = min(rna_len - 1, high_1b - 1)
            if end_0b - start_0b + 1 < 60:
                new_txs.append(tx)
                continue

            # TD2 includes the 3-nt stop codon in high_1b for complete / 5prime_partial ORFs
            if end_0b - start_0b + 1 >= 63 and rna_seq[end_0b - 2 : end_0b + 1] in STOP_CODONS:
                end_0b -= 3

            built = _build_cds_updated_tx(
                tx=tx,
                cds_start_rna_0b=start_0b,
                cds_end_rna_excl_stop_0b=end_0b,
                rna_len=rna_len,
                cds_origin=f"td2:{orf_type}:psauron={score:.3f}",
                initial_phase=0,
                extra_updates={"coding_prob": f"{score:.3f}"},
            )
            if built is not None:
                new_txs.append(built)
                n_applied += 1
            else:
                new_txs.append(tx)
        gloc.transcripts = new_txs
    return n_applied


def invoke_orfanage_cli(
    query_gtf: str | Path,
    template_gtf: str | Path,
    fasta_path: str | Path,
    output_gtf: str | Path,
    binary: str = "orfanage",
    mode: str = "BEST",
    minlen: int = 90,
    non_aug: bool = False,
    use_id: bool = False,
    threads: int = 4,
    extra: str = "",
) -> None:
    """Invoke `orfanage` respecting its double-dash-only, options-before-positional CLI contract."""
    out_p = Path(output_gtf)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    cmd: List[str] = [
        binary or "orfanage",
        "--reference",
        str(fasta_path),
        "--query",
        str(query_gtf),
        "--output",
        str(out_p),
        "--threads",
        str(max(1, int(threads))),
        "--keep_all_cds",
        "--minlen",
        str(max(3, int(minlen))),
    ]
    if mode:
        cmd.extend(["--mode", str(mode)])
    if non_aug:
        cmd.append("--non_aug")
    if use_id:
        cmd.append("--use_id")
    if extra:
        cmd.extend(shlex.split(extra))
    # Positional templates MUST come last for ORFanage's custom ArgParse
    cmd.append(str(template_gtf))
    subprocess.run(cmd, check=True)


def invoke_td2_cli(
    transcripts_fasta: str | Path,
    work_dir: str | Path,
    output_pep: str | Path,
    longorfs_binary: str = "TD2.LongOrfs",
    predict_binary: str = "TD2.Predict",
    min_aa_len: int = 90,
    abs_min_aa_len: int = 50,
    psauron_cutoff: float = 0.50,
    complete_orfs_only: bool = True,
    threads: int = 4,
    extra_longorfs: str = "",
    extra_predict: str = "",
) -> None:
    """Run `TD2.LongOrfs` + `TD2.Predict` (`cwd=work_dir` since `TD2.Predict` writes final `.TD2.pep` to CWD)."""
    tx_fa = Path(transcripts_fasta).resolve()
    wdir = Path(work_dir).resolve()
    out_pep = Path(output_pep).resolve()
    wdir.mkdir(parents=True, exist_ok=True)
    out_pep.parent.mkdir(parents=True, exist_ok=True)

    if not tx_fa.exists() or tx_fa.stat().st_size == 0:
        out_pep.write_text("", encoding="utf-8")
        return

    cmd_lo: List[str] = [
        longorfs_binary or "TD2.LongOrfs",
        "-t",
        str(tx_fa),
        "-O",
        str(wdir),
        "-S",
        "-m",
        str(max(10, int(min_aa_len))),
        "-M",
        str(max(10, int(abs_min_aa_len))),
        "-@",
        str(max(1, int(threads))),
    ]
    if extra_longorfs:
        cmd_lo.extend(shlex.split(extra_longorfs))
    subprocess.run(cmd_lo, cwd=str(wdir), check=True)

    longest_pep = wdir / "longest_orfs.pep"
    if not longest_pep.exists() or longest_pep.stat().st_size == 0:
        out_pep.write_text("", encoding="utf-8")
        return

    cmd_pr: List[str] = [
        predict_binary or "TD2.Predict",
        "-t",
        str(tx_fa),
        "-O",
        str(wdir),
        "-P",
        str(float(psauron_cutoff)),
    ]
    if complete_orfs_only:
        cmd_pr.append("--complete-orfs-only")
    if extra_predict:
        cmd_pr.extend(shlex.split(extra_predict))
    subprocess.run(cmd_pr, cwd=str(wdir), check=True)

    produced_pep = wdir / f"{tx_fa.name}.TD2.pep"
    if produced_pep.exists() and produced_pep != out_pep:
        out_pep.write_bytes(produced_pep.read_bytes())
    elif not out_pep.exists():
        out_pep.write_text("", encoding="utf-8")


def call_transcriptome_cds(
    target_gtf: TranscriptomeGTF,
    guide_gtf: Optional[TranscriptomeGTF] = None,
    catalog_gtf: Optional[TranscriptomeGTF] = None,
    fasta_path: Optional[str | Path] = None,
    engine: str = "native",
    min_orf_nt: int = 90,
    min_ilpi: float = 0.20,
    min_inframe_bp: int = 45,
    ab_initio_novel: bool = True,
    min_ab_initio_orf_nt: int = 150,
    min_coding_prob: float = 0.70,
    allow_non_aug: bool = False,
    allow_partial_orfs: bool = False,
    td2_override_reference: bool = False,
    orfanage_gtf_path: Optional[str | Path] = None,
    td2_pep_path: Optional[str | Path] = None,
    run_external_subprocesses: bool = False,
    orfanage_opts: Optional[Dict[str, object]] = None,
    td2_opts: Optional[Dict[str, object]] = None,
    threads: int = 4,
) -> Tuple[TranscriptomeGTF, pd.DataFrame]:
    """Unified CDS/ORF calling dispatcher supporting `native`, `orfanage`, `td2`, and `orfanage_then_td2`."""
    eng = (engine or "native").strip().lower()
    donors_by_gene, spatial_idx = _index_reference_donors(guide_gtf, catalog_gtf)

    fa = (
        pyfaidx.Fasta(str(fasta_path), as_raw=True, sequence_always_upper=True)
        if (fasta_path is not None and Path(fasta_path).exists())
        else None
    )

    try:
        # Clear provisional native Stage-1 CDS projections when an external engine (ORFanage / TD2) is active
        # so the external engine genuinely evaluates all non-exact novel isoforms rather than seeing pre-filled CDSs.
        if eng in ("orfanage", "orfanage_then_td2") and orfanage_gtf_path is None:
            reset_prefixes = ("projected_atg:", "frame_projected:", "ab_initio_native:")
        elif eng == "td2" and td2_pep_path is None:
            reset_prefixes = (
                ("projected_atg:", "frame_projected:", "ab_initio_native:")
                if td2_override_reference
                else ("ab_initio_native:",)
            )
        else:
            reset_prefixes = ()

        if reset_prefixes:
            for gloc in target_gtf.genes.values():
                for tx in gloc.transcripts:
                    orig = str(tx.extra_attrs.get("cds_origin", ""))
                    if orig and orig.startswith(reset_prefixes):
                        tx.cds_genomic_range = None
                        tx.cds_initial_phase = 0
                        tx.extra_attrs.pop("cds_origin", None)
                        tx.extra_attrs.pop("coding_prob", None)

        # 1. Always propagate gene_name / gene_biotype + Tier-1 exact-chain CDS matches first
        has_coding_donors_by_gid: Dict[str, bool] = {}
        for gid, gloc in target_gtf.genes.items():
            donors = donors_by_gene.get(gid, [])
            spatial_ref: Optional[GeneLocus] = None
            if not donors:
                donors, spatial_ref = _find_spatial_donors_for_locus(gloc, spatial_idx)
            has_coding_donors_by_gid[gid] = any(
                d.cds_genomic_range is not None and d.cds_length >= 60 for d in donors
            )

            if donors:
                if not gloc.gene_name:
                    gloc.gene_name = (
                        (spatial_ref.gene_name if spatial_ref and spatial_ref.gene_name else "")
                        or next((d.gene_name for d in donors if d.gene_name), "")
                    )
                if not gloc.gene_biotype:
                    gloc.gene_biotype = (
                        (spatial_ref.gene_biotype if spatial_ref and spatial_ref.gene_biotype else "")
                        or next((d.gene_biotype for d in donors if d.gene_biotype), "")
                    )

                if eng in ("native", "td2") and not (eng == "td2" and td2_override_reference):
                    # Apply full reference-guided Tiers 1–3
                    gloc.transcripts = [
                        project_guide_cds_onto_transcript(
                            tx,
                            donors,
                            fasta=fa,
                            min_orf_nt=min_orf_nt,
                            min_ilpi=min_ilpi,
                            min_inframe_bp=min_inframe_bp,
                            allow_non_aug=allow_non_aug,
                        )
                        for tx in gloc.transcripts
                    ]
                else:
                    # For `orfanage` / `orfanage_then_td2`, apply exact-chain Tier 1 (`fasta=None`), letting ORFanage handle homology projection
                    gloc.transcripts = [
                        project_guide_cds_onto_transcript(tx, donors, fasta=None)
                        for tx in gloc.transcripts
                    ]

        # 2. Apply external `ORFanage` predictions if engine uses ORFanage
        if eng in ("orfanage", "orfanage_then_td2"):
            if orfanage_gtf_path is not None and Path(orfanage_gtf_path).exists():
                apply_orfanage_cds_gtf(target_gtf, orfanage_gtf_path, fasta=fa)
            elif run_external_subprocesses and fasta_path is not None:
                o_opts = orfanage_opts or {}
                with tempfile.TemporaryDirectory(prefix="annotcleaner_orfanage_") as tmpd:
                    tmp_dir = Path(tmpd)
                    q_gtf = tmp_dir / "query.gtf"
                    t_gtf = tmp_dir / "templates.gtf"
                    o_gtf = tmp_dir / "orfanage_out.gtf"
                    target_gtf.write_gtf(q_gtf, emit_utrs=False)
                    n_tmpl = write_coding_template_gtf(t_gtf, guide_gtf, catalog_gtf)
                    if n_tmpl > 0:
                        invoke_orfanage_cli(
                            query_gtf=q_gtf,
                            template_gtf=t_gtf,
                            fasta_path=fasta_path,
                            output_gtf=o_gtf,
                            binary=str(o_opts.get("binary") or "orfanage"),
                            mode=str(o_opts.get("mode") or "BEST"),
                            minlen=int(o_opts.get("minlen") or min_orf_nt),  # type: ignore[arg-type]
                            non_aug=bool(o_opts.get("non_aug", allow_non_aug)),
                            use_id=bool(o_opts.get("use_id", False)),
                            threads=threads,
                            extra=str(o_opts.get("extra") or ""),
                        )
                        apply_orfanage_cds_gtf(target_gtf, o_gtf, fasta=fa)

        # 3. Apply external `TD2` predictions if engine uses TD2
        if eng in ("td2", "orfanage_then_td2") and fa is not None and fasta_path is not None:
            if td2_pep_path is not None and Path(td2_pep_path).exists():
                apply_td2_pep_predictions(
                    target_gtf, td2_pep_path, fasta=fa, allow_partial_orfs=allow_partial_orfs
                )
            elif run_external_subprocesses:
                t_opts = td2_opts or {}
                with tempfile.TemporaryDirectory(prefix="annotcleaner_td2_") as tmpd:
                    tmp_dir = Path(tmpd)
                    cand_fa = tmp_dir / "candidates.fa"
                    out_pep = tmp_dir / "candidates.fa.TD2.pep"
                    n_exp = export_cdsless_transcripts_fasta(
                        target_gtf,
                        fasta_path=fasta_path,
                        output_fasta=cand_fa,
                        guide_gtf=guide_gtf,
                        catalog_gtf=catalog_gtf,
                        override_reference=td2_override_reference,
                    )
                    if n_exp > 0:
                        invoke_td2_cli(
                            transcripts_fasta=cand_fa,
                            work_dir=tmp_dir / "td2_work",
                            output_pep=out_pep,
                            longorfs_binary=str(t_opts.get("longorfs_binary") or "TD2.LongOrfs"),
                            predict_binary=str(t_opts.get("predict_binary") or "TD2.Predict"),
                            min_aa_len=int(t_opts.get("min_aa_len") or max(30, min_ab_initio_orf_nt // 3)),  # type: ignore[arg-type]
                            abs_min_aa_len=int(t_opts.get("abs_min_aa_len") or max(30, min_orf_nt // 3)),  # type: ignore[arg-type]
                            psauron_cutoff=float(t_opts.get("psauron_cutoff") or 0.50),  # type: ignore[arg-type]
                            complete_orfs_only=not allow_partial_orfs,
                            threads=threads,
                            extra_longorfs=str(t_opts.get("extra_longorfs") or ""),
                            extra_predict=str(t_opts.get("extra_predict") or ""),
                        )
                        apply_td2_pep_predictions(
                            target_gtf, out_pep, fasta=fa, allow_partial_orfs=allow_partial_orfs
                        )

        # 4. Native Tier-4 *ab initio* ORF calling on remaining eligible novel transcripts
        if ab_initio_novel and eng in ("native", "orfanage") and fa is not None:
            coding_model = EmpiricalCodingModel.fit(fa, (guide_gtf, catalog_gtf))
            for gid, gloc in target_gtf.genes.items():
                has_cod = has_coding_donors_by_gid.get(gid, False)
                updated_list: List[TranscriptModel] = []
                for tx in gloc.transcripts:
                    if _is_eligible_for_ab_initio_cds(tx, gloc, has_cod):
                        tx_called, _ = call_ab_initio_cds_on_transcript(
                            tx,
                            fasta=fa,
                            coding_model=coding_model,
                            min_ab_initio_orf_nt=min_ab_initio_orf_nt,
                            min_coding_prob=min_coding_prob,
                        )
                        updated_list.append(tx_called)
                    else:
                        updated_list.append(tx)
                gloc.transcripts = updated_list

        # 5. Build concise per-transcript CDS audit DataFrame
        audit_rows: List[Dict[str, object]] = []
        for gid, gloc in target_gtf.genes.items():
            for tx in gloc.transcripts:
                has_cds = tx.cds_genomic_range is not None and tx.cds_length > 0
                cds_orig = (
                    tx.extra_attrs.get("cds_origin", "annotated")
                    if has_cds
                    else "noncoding"
                )
                is_nmd = tx.transcript_biotype == "nonsense_mediated_decay"
                audit_rows.append(
                    {
                        "gene_id": gid,
                        "transcript_id": tx.transcript_id,
                        "coding": "coding" if has_cds else "non_coding",
                        "cds_origin": cds_orig,
                        "cds_length_nt": tx.cds_length if has_cds else 0,
                        "predicted_NMD": is_nmd if has_cds else False,
                        "transcript_biotype": tx.transcript_biotype or ("protein_coding" if has_cds else "non_coding"),
                        "coding_prob": tx.extra_attrs.get("coding_prob", ""),
                    }
                )
    finally:
        if fa is not None:
            fa.close()

    return target_gtf, pd.DataFrame(audit_rows)


def restore_transcriptome_cds_and_metadata(
    target_gtf: TranscriptomeGTF,
    guide_gtf: Optional[TranscriptomeGTF] = None,
    catalog_gtf: Optional[TranscriptomeGTF] = None,
    fasta_path: Optional[str | Path] = None,
    engine: str = "native",
    ab_initio_novel: bool = True,
    min_orf_nt: int = 90,
    min_ilpi: float = 0.20,
    min_ab_initio_orf_nt: int = 150,
    min_coding_prob: float = 0.70,
) -> TranscriptomeGTF:
    """Enrich novel/modified transcripts in `target_gtf` with CDS & gene metadata (backward-compatible wrapper)."""
    enriched, _ = call_transcriptome_cds(
        target_gtf=target_gtf,
        guide_gtf=guide_gtf,
        catalog_gtf=catalog_gtf,
        fasta_path=fasta_path,
        engine=engine,
        min_orf_nt=min_orf_nt,
        min_ilpi=min_ilpi,
        ab_initio_novel=ab_initio_novel,
        min_ab_initio_orf_nt=min_ab_initio_orf_nt,
        min_coding_prob=min_coding_prob,
    )
    return enriched
