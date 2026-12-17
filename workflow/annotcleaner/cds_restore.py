"""Guide/catalog metadata inheritance and sequence-verified CDS/ORF projection onto novel or modified transcripts."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pyfaidx

from .gtf_graph import GeneLocus, TranscriptModel, TranscriptomeGTF


STOP_CODONS = {"TAA", "TAG", "TGA"}
RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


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


def project_guide_cds_onto_transcript(
    tx: TranscriptModel,
    donor_txs: List[TranscriptModel],
    fasta: Optional[pyfaidx.Fasta] = None,
) -> TranscriptModel:
    """Project an annotated start codon & reading frame from `donor_txs` onto a novel transcript `tx`.

    - If `tx` already has a valid `cds_genomic_range`, leaves it unchanged.
    - If `fasta` is provided, translates from the donor's genomic start codon along `tx`'s spliced
      RNA sequence to locate the first in-frame stop codon, verifies ORF length >= 90 nt, and
      classifies `protein_coding` vs `nonsense_mediated_decay` (50-nt EJC rule).
    """
    if tx.cds_genomic_range is not None or not donor_txs:
        return tx

    coding_donors = [d for d in donor_txs if d.cds_genomic_range is not None and d.cds_length >= 60]
    if not coding_donors:
        return tx

    # Prefer canonical / MANE coding donor
    coding_donors.sort(key=lambda d: d.canonical_priority_key(), reverse=True)

    # Case 1: Exact intron-chain match to a coding donor whose CDS fits inside tx
    for donor in coding_donors:
        if donor.introns == tx.introns and donor.cds_genomic_range is not None:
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
                    transcript_biotype=tx.transcript_biotype or donor.transcript_biotype or "protein_coding",
                    tags=tx.tags,
                    cds_genomic_range=(cs, ce),
                    cds_initial_phase=donor.cds_initial_phase,
                    extra_attrs=extra,
                )

    if fasta is None:
        return tx

    rna_seq = _extract_spliced_rna_seq(fasta, tx.chrom, tx.strand, tx.exons)
    if len(rna_seq) < 90:
        return tx

    # Position of last exon-exon junction in 0-based 5'->3' RNA coordinates (for 50-nt NMD rule)
    last_ejc_rna: Optional[int] = None
    if len(tx.exons) >= 2:
        if tx.strand == "+":
            last_exon_len = tx.exons[-1][1] - tx.exons[-1][0] + 1
        else:
            last_exon_len = tx.exons[0][1] - tx.exons[0][0] + 1
        last_ejc_rna = len(rna_seq) - last_exon_len - 1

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
        if atg_rna is None or atg_rna + 90 > len(rna_seq):
            continue
        if rna_seq[atg_rna : atg_rna + 3] not in ("ATG", "CTG", "GTG"):
            continue

        stop_rna: Optional[int] = None
        for pos in range(atg_rna + 3, len(rna_seq) - 2, 3):
            if rna_seq[pos : pos + 3] in STOP_CODONS:
                stop_rna = pos
                break
        if stop_rna is None:
            continue

        # In GENCODE GTF convention, `CDS` excludes the 3-nt `stop_codon` (ends at stop_rna - 1)
        cds_end_rna = stop_rna - 1
        if cds_end_rna - atg_rna + 1 < 60:
            continue

        g_pos1 = _rna_offset_to_genomic_pos(tx.exons, tx.strand, atg_rna)
        g_pos2 = _rna_offset_to_genomic_pos(tx.exons, tx.strand, cds_end_rna)
        if g_pos1 is None or g_pos2 is None:
            continue

        cds_range = (min(g_pos1, g_pos2), max(g_pos1, g_pos2))
        is_nmd = (
            last_ejc_rna is not None and (stop_rna + 2) < (last_ejc_rna - 50)
        )
        biotype = (
            "nonsense_mediated_decay"
            if is_nmd
            else (tx.transcript_biotype or "protein_coding")
        )
        extra = dict(tx.extra_attrs)
        extra["cds_origin"] = f"projected_atg:{donor.transcript_id}"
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
            transcript_biotype=biotype,
            tags=tx.tags,
            cds_genomic_range=cds_range,
            cds_initial_phase=0,
            extra_attrs=extra,
        )

    return tx


def restore_transcriptome_cds_and_metadata(
    target_gtf: TranscriptomeGTF,
    guide_gtf: Optional[TranscriptomeGTF] = None,
    catalog_gtf: Optional[TranscriptomeGTF] = None,
    fasta_path: Optional[str | Path] = None,
) -> TranscriptomeGTF:
    """Enrich novel/modified transcripts in `target_gtf` with CDS & gene metadata from `guide_gtf` / `catalog_gtf`."""
    donors_by_gene: Dict[str, List[TranscriptModel]] = {}
    for src in (guide_gtf, catalog_gtf):
        if src is None:
            continue
        for gid, gloc in src.genes.items():
            donors_by_gene.setdefault(gid, []).extend(gloc.transcripts)

    fa = (
        pyfaidx.Fasta(str(fasta_path), as_raw=True, sequence_always_upper=True)
        if (fasta_path is not None and Path(fasta_path).exists())
        else None
    )
    try:
        for gid, gloc in target_gtf.genes.items():
            donors = donors_by_gene.get(gid, [])
            if not donors:
                continue
            if not gloc.gene_name:
                gloc.gene_name = next((d.gene_name for d in donors if d.gene_name), "")
            if not gloc.gene_biotype:
                gloc.gene_biotype = next(
                    (d.gene_biotype for d in donors if d.gene_biotype), ""
                )
            gloc.transcripts = [
                project_guide_cds_onto_transcript(tx, donors, fasta=fa)
                for tx in gloc.transcripts
            ]
    finally:
        if fa is not None:
            fa.close()

    return target_gtf
