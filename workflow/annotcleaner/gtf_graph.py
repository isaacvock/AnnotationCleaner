"""Lossless GTF transcriptome representation with CDS/UTR projection, locus disambiguation, and structural hashing."""

from __future__ import annotations

import collections
from dataclasses import dataclass, field
import gzip
import hashlib
from pathlib import Path
import re
import sys
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple


STRAND_ORDER = {"+": 0, "-": 1}
_GID_RE = re.compile(r'gene_id\s+"([^"]+)"')
_TID_RE = re.compile(r'transcript_id\s+"([^"]+)"')
_STD_ATTR_RE = re.compile(r'([A-Za-z0-9_.-]+)\s+(?:"([^"]*)"|([^;\s"]+))\s*(?:;|$)')


def _parse_gtf_attributes(attr_str: str) -> Tuple[Dict[str, str], List[str]]:
    """Parse GTF attribute column into a primary key->value dict plus all `tag` values."""
    if "\\" not in attr_str and (' "' in attr_str or "=" not in attr_str):
        attrs_fast: Dict[str, str] = {}
        tags_fast: List[str] = []
        for m in _STD_ATTR_RE.finditer(attr_str):
            key = sys.intern(m.group(1))
            val = m.group(2) if m.group(2) is not None else (m.group(3) or "")
            if key == "tag":
                tags_fast.append(sys.intern(val))
            elif key not in attrs_fast:
                attrs_fast[key] = val
        if attrs_fast or tags_fast:
            return attrs_fast, tags_fast

    attrs: Dict[str, str] = {}
    tags: List[str] = []
    in_quotes = False
    escape = False
    start = 0
    n = len(attr_str)

    clauses: List[str] = []
    for idx, ch in enumerate(attr_str):
        if escape:
            escape = False
            continue
        if ch == "\\" and in_quotes:
            escape = True
            continue
        if ch == '"':
            in_quotes = not in_quotes
        elif ch == ";" and not in_quotes:
            c = attr_str[start:idx].strip()
            if c:
                clauses.append(c)
            start = idx + 1
    if start < n:
        c = attr_str[start:].strip()
        if c:
            clauses.append(c)

    for clause in clauses:
        eq_p = clause.find("=")
        sp_p = clause.find(" ")
        tb_p = clause.find("\t")
        cands = [p for p in (eq_p, sp_p, tb_p) if p > 0]
        if not cands:
            continue
        sep = min(cands)
        key = clause[:sep].strip()
        val = clause[sep:].lstrip(" \t=").strip()
        if len(val) >= 2 and val[0] == '"' and val[-1] == '"':
            val = val[1:-1]
        if key == "tag":
            tags.append(val)
        elif key not in attrs:
            attrs[key] = val
    return attrs, tags


def merge_closed_intervals(
    intervals: Sequence[Tuple[int, int]], merge_abutting: bool = True
) -> Tuple[Tuple[int, int], ...]:
    """Sort and merge 1-based closed intervals `[start, end]`."""
    if not intervals:
        return ()
    ordered = sorted((int(s), int(e)) for s, e in intervals if int(e) >= int(s))
    if not ordered:
        return ()
    gap = 1 if merge_abutting else 0
    merged: List[Tuple[int, int]] = [ordered[0]]
    for s, e in ordered[1:]:
        ps, pe = merged[-1]
        if s <= pe + gap:
            if e > pe:
                merged[-1] = (ps, e)
        else:
            merged.append((s, e))
    return tuple(merged)


def compute_struct_hash(
    chrom: str, strand: str, exons: Tuple[Tuple[int, int], ...]
) -> int:
    """Deterministic 64-bit structural hash over `(chrom, strand, exons)`."""
    payload = f"{chrom}|{strand}|" + ",".join(f"{s}-{e}" for s, e in exons)
    digest = hashlib.blake2b(payload.encode("utf-8"), digest_size=8).digest()
    return int.from_bytes(digest, "little", signed=False)


def compute_intron_chain_hash(
    chrom: str, strand: str, introns: Tuple[Tuple[int, int], ...]
) -> int:
    payload = f"{chrom}|{strand}|" + ",".join(f"{s}-{e}" for s, e in introns)
    digest = hashlib.blake2b(payload.encode("utf-8"), digest_size=8).digest()
    return int.from_bytes(digest, "little", signed=False)


def _intersect_intervals(
    exons: Tuple[Tuple[int, int], ...], clip_start: int, clip_end: int
) -> Tuple[Tuple[int, int], ...]:
    if clip_end < clip_start:
        return ()
    out: List[Tuple[int, int]] = []
    for s, e in exons:
        if e < clip_start:
            continue
        if s > clip_end:
            break
        ns = max(s, clip_start)
        ne = min(e, clip_end)
        if ne >= ns:
            out.append((ns, ne))
    return tuple(out)


def _compute_cds_frames(
    cds_blocks: Tuple[Tuple[int, int], ...], strand: str, initial_phase: int = 0
) -> Tuple[int, ...]:
    """Compute GTF phase (0, 1, 2) for each CDS block in genomic coordinate order."""
    if not cds_blocks:
        return ()
    ordered = list(cds_blocks) if strand == "+" else list(reversed(cds_blocks))
    phases_tx: List[int] = []
    rem = int(initial_phase) % 3
    for s, e in ordered:
        phases_tx.append(rem)
        length = e - s + 1
        rem = (3 - ((length - rem) % 3)) % 3
    if strand == "-":
        phases_tx.reverse()
    return tuple(phases_tx)


@dataclass(slots=True)
class TranscriptModel:
    """Lossless transcript record supporting terminal trimming/extension with automatic CDS/UTR projection."""

    transcript_id: str
    gene_id: str
    chrom: str
    strand: str
    exons: Tuple[Tuple[int, int], ...]
    source: str = "AnnotationCleaner"
    gene_name: str = ""
    gene_biotype: str = ""
    transcript_name: str = ""
    transcript_biotype: str = ""
    tags: Tuple[str, ...] = ()
    cds_genomic_range: Optional[Tuple[int, int]] = None
    cds_initial_phase: int = 0
    extra_attrs: Dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.exons = merge_closed_intervals(self.exons, merge_abutting=True)
        if not self.exons:
            raise ValueError(f"Transcript '{self.transcript_id}' has no valid exons.")
        if self.cds_genomic_range is not None:
            cs, ce = int(self.cds_genomic_range[0]), int(self.cds_genomic_range[1])
            cds_proj = _intersect_intervals(self.exons, cs, ce)
            if not cds_proj:
                self.cds_genomic_range = None
            else:
                self.cds_genomic_range = (cds_proj[0][0], cds_proj[-1][1])

    @property
    def start(self) -> int:
        return self.exons[0][0]

    @property
    def end(self) -> int:
        return self.exons[-1][1]

    @property
    def spliced_length(self) -> int:
        return sum(e - s + 1 for s, e in self.exons)

    @property
    def is_multi_exon(self) -> bool:
        return len(self.exons) > 1

    @property
    def introns(self) -> Tuple[Tuple[int, int], ...]:
        if len(self.exons) < 2:
            return ()
        return tuple(
            (self.exons[i][1] + 1, self.exons[i + 1][0] - 1)
            for i in range(len(self.exons) - 1)
        )

    @property
    def five_prime_coord(self) -> int:
        return self.start if self.strand == "+" else self.end

    @property
    def three_prime_coord(self) -> int:
        return self.end if self.strand == "+" else self.start

    @property
    def first_splice_donor(self) -> Optional[int]:
        if not self.is_multi_exon:
            return None
        return self.exons[0][1] if self.strand == "+" else self.exons[-1][0]

    @property
    def last_splice_acceptor(self) -> Optional[int]:
        if not self.is_multi_exon:
            return None
        return self.exons[-1][0] if self.strand == "+" else self.exons[0][1]

    @property
    def struct_hash(self) -> int:
        return compute_struct_hash(self.chrom, self.strand, self.exons)

    @property
    def chain_hash(self) -> int:
        return compute_intron_chain_hash(self.chrom, self.strand, self.introns)

    @property
    def cds_blocks(self) -> Tuple[Tuple[int, int], ...]:
        if self.cds_genomic_range is None:
            return ()
        return _intersect_intervals(
            self.exons, self.cds_genomic_range[0], self.cds_genomic_range[1]
        )

    @property
    def cds_length(self) -> int:
        return sum(e - s + 1 for s, e in self.cds_blocks)

    def canonical_priority_key(self) -> Tuple[int, int, int, int, str]:
        """Higher tuple wins when selecting 1 canonical anchor isoform for a gene."""
        tag_set = set(self.tags)
        is_mane_sel = 1 if "MANE_Select" in tag_set else 0
        is_mane_clin = 1 if "MANE_Plus_Clinical" in tag_set else 0
        is_ens_canon = 1 if ("Ensembl_canonical" in tag_set or "basic" in tag_set) else 0
        appris_score = 0
        for t in tag_set:
            if t.startswith("appris_principal"):
                appris_score = max(appris_score, 6 - int(t[-1]) if t[-1].isdigit() else 5)
        tier = (
            (is_mane_sel << 4)
            | (is_mane_clin << 3)
            | (is_ens_canon << 2)
            | (1 if appris_score > 0 else 0)
        )
        is_coding = 1 if (self.cds_length > 0 or self.transcript_biotype == "protein_coding") else 0
        # Negate transcript_id only via reverse lexicographic tie-breaker if needed; prefer smaller ID
        return (tier, appris_score, is_coding, self.cds_length, self.spliced_length)

    def with_updated_ends(
        self,
        new_five_prime: Optional[int] = None,
        new_three_prime: Optional[int] = None,
        new_id: Optional[str] = None,
        extra_updates: Optional[Dict[str, str]] = None,
    ) -> "TranscriptModel":
        """Return a copy with modified biological 5' and/or 3' terminal exon coordinates.

        Never alters internal splice junctions: clamps 5' edits strictly upstream of the
        first splice donor and 3' edits strictly downstream of the last splice acceptor.
        """
        ex_list = list(self.exons)
        if self.strand == "+":
            if new_five_prime is not None:
                lim = ex_list[0][1]
                s0 = min(int(new_five_prime), lim)
                ex_list[0] = (max(1, s0), lim)
            if new_three_prime is not None:
                lim = ex_list[-1][0]
                e_last = max(int(new_three_prime), lim)
                ex_list[-1] = (lim, e_last)
        else:
            if new_five_prime is not None:
                lim = ex_list[-1][0]
                e_last = max(int(new_five_prime), lim)
                ex_list[-1] = (lim, e_last)
            if new_three_prime is not None:
                lim = ex_list[0][1]
                s0 = min(int(new_three_prime), lim)
                ex_list[0] = (max(1, s0), lim)

        new_exons = merge_closed_intervals(ex_list, merge_abutting=True)
        new_cds = self.cds_genomic_range
        if new_cds is not None:
            cs, ce = new_cds
            # If terminal trimming cut into the annotated CDS, drop CDS rather than emitting broken frame
            if cs < new_exons[0][0] or ce > new_exons[-1][1]:
                new_cds = None

        merged_extra = dict(self.extra_attrs)
        if extra_updates:
            merged_extra.update(extra_updates)

        return TranscriptModel(
            transcript_id=new_id or self.transcript_id,
            gene_id=self.gene_id,
            chrom=self.chrom,
            strand=self.strand,
            exons=new_exons,
            source=self.source,
            gene_name=self.gene_name,
            gene_biotype=self.gene_biotype,
            transcript_name=self.transcript_name,
            transcript_biotype=self.transcript_biotype,
            tags=self.tags,
            cds_genomic_range=new_cds,
            cds_initial_phase=self.cds_initial_phase,
            extra_attrs=merged_extra,
        )

    def split_or_truncate_at_internal_end(
        self,
        new_five_prime: Optional[int] = None,
        new_three_prime: Optional[int] = None,
        new_id: Optional[str] = None,
        extra_updates: Optional[Dict[str, str]] = None,
    ) -> Optional["TranscriptModel"]:
        """Construct an alternative first/last exon or intronic-APA truncated isoform at a given biological end."""
        g_start = self.start
        g_end = self.end
        if self.strand == "+":
            if new_five_prime is not None:
                g_start = int(new_five_prime)
            if new_three_prime is not None:
                g_end = int(new_three_prime)
        else:
            if new_five_prime is not None:
                g_end = int(new_five_prime)
            if new_three_prime is not None:
                g_start = int(new_three_prime)

        if g_end <= g_start:
            return None

        # Clip exons to [g_start, g_end], or extend into intron if intronic APA/TSS extends beyond an internal exon
        clipped: List[Tuple[int, int]] = []
        for idx, (s, e) in enumerate(self.exons):
            if e < g_start or s > g_end:
                continue
            clipped.append((max(s, g_start), min(e, g_end)))

        if not clipped:
            return None

        # If g_end falls inside an internal intron (e.g. + strand intronic APA downstream of last retained exon),
        # extend that terminal exon out to g_end! Symmetrically for g_start upstream of first retained exon.
        if g_start < clipped[0][0]:
            clipped[0] = (g_start, clipped[0][1])
        if g_end > clipped[-1][1]:
            clipped[-1] = (clipped[-1][0], g_end)

        new_exons = merge_closed_intervals(clipped, merge_abutting=True)
        new_cds = self.cds_genomic_range
        if new_cds is not None:
            cs, ce = new_cds
            # Retain CDS only if every CDS block remains intact inside new_exons
            old_cds_blocks = self.cds_blocks
            cand_cds_blocks = _intersect_intervals(new_exons, cs, ce)
            if cand_cds_blocks != old_cds_blocks:
                new_cds = None

        merged_extra = dict(self.extra_attrs)
        if extra_updates:
            merged_extra.update(extra_updates)

        return TranscriptModel(
            transcript_id=new_id or self.transcript_id,
            gene_id=self.gene_id,
            chrom=self.chrom,
            strand=self.strand,
            exons=new_exons,
            source=self.source,
            gene_name=self.gene_name,
            gene_biotype=self.gene_biotype,
            transcript_name=self.transcript_name,
            transcript_biotype=self.transcript_biotype,
            tags=self.tags,
            cds_genomic_range=new_cds,
            cds_initial_phase=self.cds_initial_phase,
            extra_attrs=merged_extra,
        )


@dataclass(slots=True)
class GeneLocus:
    """Single-chromosome, single-strand gene locus owning one or more TranscriptModels."""

    gene_id: str
    chrom: str
    strand: str
    transcripts: List[TranscriptModel]
    gene_name: str = ""
    gene_biotype: str = ""

    @property
    def start(self) -> int:
        return min(t.start for t in self.transcripts)

    @property
    def end(self) -> int:
        return max(t.end for t in self.transcripts)

    def canonical_transcript(self) -> TranscriptModel:
        return max(
            self.transcripts,
            key=lambda t: (t.canonical_priority_key(), -len(t.transcript_id)),
        )


@dataclass
class TranscriptomeGTF:
    """In-memory indexed transcriptome preserving genes, transcripts, exons, CDS, and provenance tags."""

    genes: Dict[str, GeneLocus]
    chrom_order: List[str]

    @property
    def n_genes(self) -> int:
        return len(self.genes)

    @property
    def n_transcripts(self) -> int:
        return sum(len(g.transcripts) for g in self.genes.values())

    def iter_transcripts(self) -> Iterable[TranscriptModel]:
        for g in self.genes.values():
            yield from g.transcripts

    def transcript_map(self) -> Dict[str, TranscriptModel]:
        return {t.transcript_id: t for t in self.iter_transcripts()}

    def intron_chain_index(self) -> Dict[Tuple[str, str, Tuple[Tuple[int, int], ...]], List[TranscriptModel]]:
        idx: Dict[Tuple[str, str, Tuple[Tuple[int, int], ...]], List[TranscriptModel]] = (
            collections.defaultdict(list)
        )
        for t in self.iter_transcripts():
            if t.is_multi_exon:
                idx[(t.chrom, t.strand, t.introns)].append(t)
        return idx

    def write_gtf(self, output_path: str | Path, emit_utrs: bool = True) -> None:
        """Write deterministic coordinate-sorted GTF with gene, transcript, exon, CDS, and UTR rows."""
        out_p = Path(output_path)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        chrom_rank = {c: i for i, c in enumerate(self.chrom_order)}

        ordered_genes = sorted(
            self.genes.values(),
            key=lambda g: (
                chrom_rank.get(g.chrom, 10**9),
                g.chrom,
                g.start,
                g.end,
                STRAND_ORDER.get(g.strand, 2),
                g.gene_id,
            ),
        )

        opener = (
            (lambda p: gzip.open(p, "wt", encoding="utf-8", newline="\n"))
            if str(out_p).endswith(".gz")
            else (lambda p: open(p, "w", encoding="utf-8", newline="\n", buffering=8 * 1024 * 1024))
        )

        def _fmt_attrs(pairs: Sequence[Tuple[str, str]], tags: Sequence[str] = ()) -> str:
            parts = [f'{k} "{v}";' for k, v in pairs if v != ""]
            for tg in tags:
                if tg:
                    parts.append(f'tag "{tg}";')
            return " ".join(parts)

        with opener(out_p) as fh:
            fh.write("# Generated by AnnotationCleaner v2\n")
            for gene in ordered_genes:
                if not gene.transcripts:
                    continue
                g_source = gene.transcripts[0].source or "AnnotationCleaner"
                g_attrs = [("gene_id", gene.gene_id)]
                if gene.gene_name:
                    g_attrs.append(("gene_name", gene.gene_name))
                if gene.gene_biotype:
                    g_attrs.append(("gene_type", gene.gene_biotype))
                fh.write(
                    f"{gene.chrom}\t{g_source}\tgene\t{gene.start}\t{gene.end}\t.\t{gene.strand}\t.\t"
                    f"{_fmt_attrs(g_attrs)}\n"
                )

                tx_sorted = sorted(
                    gene.transcripts,
                    key=lambda t: (t.start, t.end, t.transcript_id),
                )
                for tx in tx_sorted:
                    base_attrs: List[Tuple[str, str]] = [
                        ("gene_id", gene.gene_id),
                        ("transcript_id", tx.transcript_id),
                    ]
                    if gene.gene_name or tx.gene_name:
                        base_attrs.append(("gene_name", gene.gene_name or tx.gene_name))
                    if gene.gene_biotype or tx.gene_biotype:
                        base_attrs.append(("gene_type", gene.gene_biotype or tx.gene_biotype))
                    if tx.transcript_name:
                        base_attrs.append(("transcript_name", tx.transcript_name))
                    if tx.transcript_biotype:
                        base_attrs.append(("transcript_type", tx.transcript_biotype))

                    tx_attrs = list(base_attrs)
                    for ek, ev in sorted(tx.extra_attrs.items()):
                        tx_attrs.append((ek, str(ev)))

                    fh.write(
                        f"{tx.chrom}\t{tx.source}\ttranscript\t{tx.start}\t{tx.end}\t.\t{tx.strand}\t.\t"
                        f"{_fmt_attrs(tx_attrs, tx.tags)}\n"
                    )

                    n_ex = len(tx.exons)
                    for idx_0, (es, ee) in enumerate(tx.exons):
                        ex_num = (idx_0 + 1) if tx.strand == "+" else (n_ex - idx_0)
                        e_attrs = list(base_attrs) + [("exon_number", str(ex_num))]
                        fh.write(
                            f"{tx.chrom}\t{tx.source}\texon\t{es}\t{ee}\t.\t{tx.strand}\t.\t"
                            f"{_fmt_attrs(e_attrs)}\n"
                        )

                    cds_b = tx.cds_blocks
                    if cds_b:
                        frames = _compute_cds_frames(cds_b, tx.strand, tx.cds_initial_phase)
                        for (cs, ce), fr in zip(cds_b, frames):
                            fh.write(
                                f"{tx.chrom}\t{tx.source}\tCDS\t{cs}\t{ce}\t.\t{tx.strand}\t{fr}\t"
                                f"{_fmt_attrs(base_attrs)}\n"
                            )
                        if emit_utrs:
                            cds_min = cds_b[0][0]
                            cds_max = cds_b[-1][1]
                            left_utr = _intersect_intervals(tx.exons, tx.start, cds_min - 1)
                            right_utr = _intersect_intervals(tx.exons, cds_max + 1, tx.end)
                            utr5_blocks = left_utr if tx.strand == "+" else right_utr
                            utr3_blocks = right_utr if tx.strand == "+" else left_utr
                            for us, ue in utr5_blocks:
                                fh.write(
                                    f"{tx.chrom}\t{tx.source}\tfive_prime_utr\t{us}\t{ue}\t.\t{tx.strand}\t.\t"
                                    f"{_fmt_attrs(base_attrs)}\n"
                                )
                            for us, ue in utr3_blocks:
                                fh.write(
                                    f"{tx.chrom}\t{tx.source}\tthree_prime_utr\t{us}\t{ue}\t.\t{tx.strand}\t.\t"
                                    f"{_fmt_attrs(base_attrs)}\n"
                                )


RESERVED_ATTR_KEYS = {
    "gene_id",
    "transcript_id",
    "gene_name",
    "gene_type",
    "gene_biotype",
    "transcript_name",
    "transcript_type",
    "transcript_biotype",
    "exon_number",
    "exon_id",
    "tag",
}


def load_gtf(
    gtf_path: str | Path,
    drop_unstranded: bool = True,
    min_spliced_length: int = 1,
    locus_gap_bp: int = 250_000,
) -> TranscriptomeGTF:
    """Load a GTF/GTF.gz into a `TranscriptomeGTF`, disambiguating multi-strand/multi-chrom gene IDs."""
    p = Path(gtf_path)
    opener = (
        (lambda x: gzip.open(x, "rt", encoding="utf-8", errors="replace"))
        if str(p).endswith(".gz")
        else (lambda x: open(x, "r", encoding="utf-8", errors="replace", buffering=16 * 1024 * 1024))
    )

    chrom_order: List[str] = []
    seen_chroms: Set[str] = set()

    # Keyed by (chrom, strand, raw_gene_id, tx_id)
    tx_exons: Dict[Tuple[str, str, str, str], List[Tuple[int, int]]] = collections.defaultdict(list)
    tx_cds: Dict[Tuple[str, str, str, str], List[Tuple[int, int, int]]] = collections.defaultdict(list)
    tx_meta: Dict[Tuple[str, str, str, str], Dict[str, object]] = {}
    gene_meta: Dict[Tuple[str, str, str], Tuple[str, str]] = {}

    with opener(p) as fh:
        for raw_line in fh:
            if not raw_line or raw_line[0] == "#":
                continue
            parts = raw_line.rstrip("\r\n").split("\t", 8)
            if len(parts) < 9:
                continue
            feat = parts[2]
            if feat not in ("exon", "transcript", "CDS", "stop_codon", "gene"):
                continue

            chrom = sys.intern(parts[0])
            strand = sys.intern(parts[6])
            if drop_unstranded and strand not in ("+", "-"):
                continue
            if chrom not in seen_chroms:
                seen_chroms.add(chrom)
                chrom_order.append(chrom)

            try:
                s1 = int(parts[3])
                e1 = int(parts[4])
            except ValueError:
                continue
            if s1 < 1 or e1 < s1:
                continue

            attr_col = parts[8]
            if feat in ("exon", "CDS", "stop_codon"):
                tm_m = _TID_RE.search(attr_col)
                gm_m = _GID_RE.search(attr_col)
                if tm_m is not None:
                    fast_tid = tm_m.group(1)
                    fast_gid = sys.intern(gm_m.group(1)) if gm_m is not None else fast_tid
                    fast_key = (chrom, strand, fast_gid, fast_tid)
                    if fast_key in tx_meta:
                        if feat == "exon":
                            tx_exons[fast_key].append((s1, e1))
                        else:
                            ph = int(parts[7]) if parts[7] in ("0", "1", "2") else 0
                            tx_cds[fast_key].append((s1, e1, ph if feat == "CDS" else 0))
                        continue

            attrs, tags = _parse_gtf_attributes(attr_col)
            gid = attrs.get("gene_id", "").strip()
            tid = attrs.get("transcript_id", "").strip()

            if feat == "gene":
                if gid:
                    gid = sys.intern(gid)
                    gname = sys.intern(attrs.get("gene_name", ""))
                    gbio = sys.intern(attrs.get("gene_type") or attrs.get("gene_biotype", ""))
                    gene_meta[(chrom, strand, gid)] = (gname, gbio)
                continue

            if not tid:
                continue
            gid = sys.intern(gid if gid else tid)

            key = (chrom, strand, gid, tid)
            meta = tx_meta.get(key)
            if meta is None:
                gb_raw = attrs.get("gene_type") or attrs.get("gene_biotype", "")
                tb_raw = attrs.get("transcript_type") or attrs.get("transcript_biotype", "")
                meta = {
                    "source": sys.intern(parts[1] or "GTF"),
                    "gene_name": sys.intern(attrs.get("gene_name", "")),
                    "gene_biotype": sys.intern(gb_raw),
                    "transcript_name": attrs.get("transcript_name", ""),
                    "transcript_biotype": sys.intern(tb_raw),
                    "tags": list(tags),
                    "extra": {
                        sys.intern(k): v
                        for k, v in attrs.items()
                        if k not in RESERVED_ATTR_KEYS
                    },
                }
                tx_meta[key] = meta
            else:
                if tags:
                    existing_tags = meta["tags"]  # type: ignore[assignment]
                    for tg in tags:
                        if tg not in existing_tags:  # type: ignore[operator]
                            existing_tags.append(tg)  # type: ignore[union-attr]
                if feat == "transcript":
                    meta["source"] = sys.intern(parts[1] or str(meta["source"]))
                    if attrs.get("gene_name") and not meta["gene_name"]:
                        meta["gene_name"] = sys.intern(attrs["gene_name"])
                    gb = attrs.get("gene_type") or attrs.get("gene_biotype", "")
                    if gb and not meta["gene_biotype"]:
                        meta["gene_biotype"] = sys.intern(gb)
                    if attrs.get("transcript_name"):
                        meta["transcript_name"] = attrs["transcript_name"]
                    tb = attrs.get("transcript_type") or attrs.get("transcript_biotype", "")
                    if tb:
                        meta["transcript_biotype"] = sys.intern(tb)
                    extra_d = meta["extra"]  # type: ignore[assignment]
                    for k, v in attrs.items():
                        if k not in RESERVED_ATTR_KEYS:
                            extra_d[sys.intern(k)] = v  # type: ignore[index]

            if feat == "exon":
                tx_exons[key].append((s1, e1))
            elif feat in ("CDS", "stop_codon"):
                ph = int(parts[7]) if parts[7] in ("0", "1", "2") else 0
                tx_cds[key].append((s1, e1, ph if feat == "CDS" else 0))

    # Build TranscriptModels grouped by (chrom, strand, raw_gene_id)
    by_csg: Dict[Tuple[str, str, str], List[TranscriptModel]] = collections.defaultdict(list)
    all_raw_gids: Set[str] = set()

    for key, ex_list in tx_exons.items():
        chrom, strand, raw_gid, tid = key
        merged_ex = merge_closed_intervals(ex_list, merge_abutting=True)
        if not merged_ex:
            continue
        spliced_len = sum(e - s + 1 for s, e in merged_ex)
        if spliced_len < min_spliced_length:
            continue

        meta = tx_meta.get(key, {})
        g_fallback = gene_meta.get((chrom, strand, raw_gid), ("", ""))
        gname = str(meta.get("gene_name") or g_fallback[0] or "")
        gbio = str(meta.get("gene_biotype") or g_fallback[1] or "")

        cds_entries = tx_cds.get(key, [])
        cds_range: Optional[Tuple[int, int]] = None
        init_phase = 0
        if cds_entries:
            cds_min = min(c[0] for c in cds_entries)
            cds_max = max(c[1] for c in cds_entries)
            cds_range = (cds_min, cds_max)
            if strand == "+":
                first_block = min(cds_entries, key=lambda x: x[0])
            else:
                first_block = max(cds_entries, key=lambda x: x[1])
            init_phase = int(first_block[2])

        tm = TranscriptModel(
            transcript_id=tid,
            gene_id=raw_gid,
            chrom=chrom,
            strand=strand,
            exons=merged_ex,
            source=str(meta.get("source") or "GTF"),
            gene_name=gname,
            gene_biotype=gbio,
            transcript_name=str(meta.get("transcript_name") or ""),
            transcript_biotype=str(meta.get("transcript_biotype") or ""),
            tags=tuple(meta.get("tags", ())),  # type: ignore[arg-type]
            cds_genomic_range=cds_range,
            cds_initial_phase=init_phase,
            extra_attrs=dict(meta.get("extra", {})),  # type: ignore[arg-type]
        )
        by_csg[(chrom, strand, raw_gid)].append(tm)
        all_raw_gids.add(raw_gid)

    tx_exons.clear()
    tx_cds.clear()
    tx_meta.clear()

    # Partition distant same-ID transcripts (> locus_gap_bp) and disambiguate duplicate gene_ids across strands/chroms
    raw_loci_by_gid: Dict[str, List[Tuple[str, str, List[TranscriptModel]]]] = (
        collections.defaultdict(list)
    )
    for (chrom, strand, raw_gid), txs in by_csg.items():
        txs.sort(key=lambda t: (t.start, t.end, t.transcript_id))
        if (chrom, strand, raw_gid) in gene_meta or len(txs) == 1 or locus_gap_bp <= 0:
            raw_loci_by_gid[raw_gid].append((chrom, strand, txs))
        else:
            cluster = [txs[0]]
            cluster_end = txs[0].end
            for t in txs[1:]:
                if t.start <= cluster_end + locus_gap_bp:
                    cluster.append(t)
                    cluster_end = max(cluster_end, t.end)
                else:
                    raw_loci_by_gid[raw_gid].append((chrom, strand, cluster))
                    cluster = [t]
                    cluster_end = t.end
            raw_loci_by_gid[raw_gid].append((chrom, strand, cluster))

    used_gids = set(all_raw_gids)
    genes_out: Dict[str, GeneLocus] = {}
    chrom_rank = {c: i for i, c in enumerate(chrom_order)}

    for raw_gid in sorted(raw_loci_by_gid):
        loci = raw_loci_by_gid[raw_gid]
        if len(loci) == 1:
            chrom, strand, txs = loci[0]
            gname = next((t.gene_name for t in txs if t.gene_name), "")
            gbio = next((t.gene_biotype for t in txs if t.gene_biotype), "")
            genes_out[raw_gid] = GeneLocus(
                gene_id=raw_gid,
                chrom=chrom,
                strand=strand,
                transcripts=txs,
                gene_name=gname,
                gene_biotype=gbio,
            )
            continue

        loci.sort(
            key=lambda item: (
                chrom_rank.get(item[0], 10**9),
                item[0],
                STRAND_ORDER.get(item[1], 2),
                min(t.start for t in item[2]),
            )
        )
        loc_idx = 1
        for chrom, strand, txs in loci:
            while True:
                cand_gid = f"{raw_gid}_loc{loc_idx}"
                loc_idx += 1
                if cand_gid not in used_gids:
                    break
            used_gids.add(cand_gid)
            for t in txs:
                t.gene_id = cand_gid
            gname = next((t.gene_name for t in txs if t.gene_name), "")
            gbio = next((t.gene_biotype for t in txs if t.gene_biotype), "")
            genes_out[cand_gid] = GeneLocus(
                gene_id=cand_gid,
                chrom=chrom,
                strand=strand,
                transcripts=txs,
                gene_name=gname,
                gene_biotype=gbio,
            )

    return TranscriptomeGTF(genes=genes_out, chrom_order=chrom_order)
