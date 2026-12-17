from __future__ import annotations

import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import pysam
import pytest
import yaml

from annotcleaner.gtf_graph import load_gtf

REPO_ROOT = Path(__file__).resolve().parents[1]


def _build_tool_env() -> Tuple[Dict[str, str], Dict[str, Optional[str]]]:
    """Assemble PATH including active venv + cached Bioconda test binaries if present."""
    env = os.environ.copy()
    extra_bins = [
        str(Path(sys.executable).resolve().parent),
        "/home/isaac/.cache/annotcleaner_test_envs/stringtie/bin",
        "/home/isaac/miniforge3/envs/snakeverse-dev/bin",
    ]
    existing = [p for p in extra_bins if Path(p).is_dir()]
    env["PATH"] = ":".join(existing + [env.get("PATH", "")])
    env["FASTJCC_ROOT"] = str((REPO_ROOT.parent / "fastJCC").resolve())

    bins = {
        name: shutil.which(name, path=env["PATH"])
        for name in ("snakemake", "salmon", "stringtie", "samtools")
    }
    return env, bins


def _stage_temp_project(dst: Path) -> Path:
    proj = dst / "project"
    shutil.copytree(REPO_ROOT / "config", proj / "config")
    shutil.copytree(REPO_ROOT / "workflow", proj / "workflow")
    return proj


def _pos_list_to_cigar_and_seq(
    genome_seq: str, positions_0b: np.ndarray
) -> Tuple[List[Tuple[int, int]], str]:
    """Convert monotonically increasing 0-based genomic positions into BAM CIGAR + forward-strand SEQ."""
    cigar: List[Tuple[int, int]] = []
    run_start = int(positions_0b[0])
    prev = run_start
    for p in positions_0b[1:]:
        pi = int(p)
        if pi == prev + 1:
            prev = pi
        else:
            cigar.append((0, prev - run_start + 1))  # M
            cigar.append((3, pi - prev - 1))  # N
            run_start = pi
            prev = pi
    cigar.append((0, prev - run_start + 1))
    seq = "".join(genome_seq[int(p)] for p in positions_0b)
    return cigar, seq


def _write_coordinate_sorted_pe_bam(
    bam_path: Path,
    chrom: str,
    chrom_len: int,
    genome_seq: str,
    tx_specs: Sequence[Tuple[List[Tuple[int, int]], str, int]],
    read_len: int = 75,
    frag_len: int = 175,
    seed: int = 42,
) -> None:
    """Write a realistic reverse-stranded (ISR) paired-end coordinate-sorted + indexed BAM."""
    rng = np.random.default_rng(seed)
    unsorted = bam_path.with_suffix(".unsorted.bam")
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": chrom, "LN": chrom_len}]}

    q_idx = 0
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out_bam:
        for exons_1b, strand, n_pairs in tx_specs:
            tx_pos = np.concatenate([np.arange(s - 1, e, dtype=np.int32) for s, e in exons_1b])
            tx_len = len(tx_pos)
            eff_frag = min(frag_len, tx_len - 4)
            eff_read = min(read_len, eff_frag - 10)
            for _ in range(n_pairs):
                q_idx += 1
                qname = f"frag_{q_idx}"
                jitter = int(rng.integers(-10, 11))
                fl = max(eff_read + 10, min(tx_len - 2, eff_frag + jitter))
                f_start = int(rng.integers(0, max(1, tx_len - fl + 1)))
                f_end = f_start + fl

                left_pos = tx_pos[f_start : f_start + eff_read]
                right_pos = tx_pos[f_end - eff_read : f_end]

                left_cigar, left_seq = _pos_list_to_cigar_and_seq(genome_seq, left_pos)
                right_cigar, right_seq = _pos_list_to_cigar_and_seq(genome_seq, right_pos)

                left_start = int(left_pos[0])
                right_start = int(right_pos[0])
                tlen = int(right_pos[-1]) - left_start + 1

                # ISR (reverse-stranded):
                # On '+' transcript: left (5') is Read2 forward; right (3') is Read1 reverse.
                # On '-' transcript: left (3') is Read1 forward; right (5') is Read2 reverse.
                a_left = pysam.AlignedSegment()
                a_left.query_name = qname
                a_left.reference_id = 0
                a_left.reference_start = left_start
                a_left.mapping_quality = 60
                a_left.cigar = left_cigar
                a_left.query_sequence = left_seq
                a_left.query_qualities = pysam.qualitystring_to_array("I" * len(left_seq))
                a_left.next_reference_id = 0
                a_left.next_reference_start = right_start
                a_left.template_length = tlen
                a_left.flag = 0x1 | 0x2 | 0x20 | (0x80 if strand == "+" else 0x40)

                a_right = pysam.AlignedSegment()
                a_right.query_name = qname
                a_right.reference_id = 0
                a_right.reference_start = right_start
                a_right.mapping_quality = 60
                a_right.cigar = right_cigar
                a_right.query_sequence = right_seq
                a_right.query_qualities = pysam.qualitystring_to_array("I" * len(right_seq))
                a_right.next_reference_id = 0
                a_right.next_reference_start = left_start
                a_right.template_length = -tlen
                a_right.flag = 0x1 | 0x2 | 0x10 | (0x40 if strand == "+" else 0x80)

                for seg, cig in ((a_left, left_cigar), (a_right, right_cigar)):
                    tags = [("NH", 1), ("HI", 1), ("NM", 0)]
                    if any(op == 3 for op, _ in cig):
                        tags.append(("XS", strand))
                    seg.set_tags(tags)

                out_bam.write(a_left)
                out_bam.write(a_right)

    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink(missing_ok=True)


def _write_3p_end_bam(
    bam_path: Path,
    chrom: str,
    chrom_len: int,
    genome_seq: str,
    cleavage_sites_1b: Sequence[Tuple[int, str, int]],
    read_len: int = 60,
) -> None:
    """Write a forward-stranded single-end 3'-seq (QuantSeq FWD style) BAM anchored at exact CPAS sites."""
    unsorted = bam_path.with_suffix(".unsorted.bam")
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": chrom, "LN": chrom_len}]}
    idx = 0
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out_bam:
        for site_1b, strand, count in cleavage_sites_1b:
            if strand == "+":
                # Forward-stranded 3'-seq on '+': read aligns forward ending at site_1b (0-based [site_1b - read_len, site_1b))
                start_0b = site_1b - read_len
                is_rev = False
            else:
                # On '-': RNA 3' end is leftmost genomic coord (0-based site_1b - 1), read aligns reverse [site_1b - 1, site_1b - 1 + read_len)
                start_0b = site_1b - 1
                is_rev = True
            seq = genome_seq[start_0b : start_0b + read_len]
            for _ in range(count):
                idx += 1
                seg = pysam.AlignedSegment()
                seg.query_name = f"end3_{idx}"
                seg.reference_id = 0
                seg.reference_start = start_0b
                seg.mapping_quality = 60
                seg.cigar = [(0, read_len)]
                seg.query_sequence = seq
                seg.query_qualities = pysam.qualitystring_to_array("I" * read_len)
                seg.flag = 0x10 if is_rev else 0x0
                seg.set_tags([("NH", 1), ("HI", 1), ("NM", 0)])
                out_bam.write(seg)

    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink(missing_ok=True)


def _build_synthetic_cohort_dataset(base_dir: Path) -> Dict[str, Path]:
    """Build a synthetic 45 kb genome, GTF suite, 4 PE short_rna BAMs, and 2 end_3p BAMs."""
    data_dir = base_dir / "synth_data"
    data_dir.mkdir(parents=True, exist_ok=True)
    chrom = "chrTest"
    chrom_len = 48000

    rng = np.random.default_rng(2026)
    bases = np.array(list("ACGT"))
    seq_arr = bases[rng.integers(0, 4, size=chrom_len)]

    def stamp(pos_1b: int, motif: str) -> None:
        seq_arr[pos_1b - 1 : pos_1b - 1 + len(motif)] = list(motif)

    def make_canonical_intron(intron_start_1b: int, intron_end_1b: int, strand: str) -> None:
        if strand == "+":
            stamp(intron_start_1b, "GT")
            stamp(intron_end_1b - 1, "AG")
        else:
            stamp(intron_start_1b, "CT")
            stamp(intron_end_1b - 1, "AC")

    # Target multi-isoform locus G_TARGET ('+'):
    # Exon 1: [1001, 1300], Exon 2 (cassette): [2001, 2240] (240 bp = 80 codons!),
    # Dead exon: [2551, 2700], Exon 3 (true): [3001, 3600] (overextended in Route A to 4700).
    make_canonical_intron(1301, 2000, "+")
    make_canonical_intron(2241, 3000, "+")
    make_canonical_intron(1301, 3000, "+")
    make_canonical_intron(1301, 2550, "+")
    make_canonical_intron(2701, 3000, "+")
    # Canonical PAS AATAAA 22 bp upstream of true cleavage site 3600, and non-A downstream so no internal priming veto!
    stamp(3576, "AATAAA")
    stamp(3601, "CGTACGTACGTACGTACGTA")

    # Stamp a clean in-frame ORF across G_TARGET exons (no premature stops in frame!):
    # CDS starts at 1101 in Exon 1 (200 bp -> 200 % 3 = 2), Exon 2 is 240 bp (divisible by 3!),
    # CDS ends at 3199 in Exon 3 (199 bp -> (200 + 240 + 199) = 639 bp = 213 codons, or without Exon 2: 399 bp = 133 codons!).
    sense_codons = ["GCT", "GCC", "GCA", "CGT", "CGC", "AAC", "GAC", "TGC", "CAG", "GAA", "GGT", "CAT", "ATC", "CTG", "AAG", "TTC"]
    orf_full = "ATG" + "".join(sense_codons[i % len(sense_codons)] for i in range(211)) + "TAA"
    assert len(orf_full) == 639
    stamp(1101, orf_full[:200])
    stamp(2001, orf_full[200:440])
    stamp(3001, orf_full[440:639])

    # Unexpressed silent locus G_SILENT ('+') at 6001..7200
    make_canonical_intron(6301, 6800, "+")
    make_canonical_intron(6201, 6800, "+")

    # Four clean single-isoform 3-exon background genes G_BG1..G_BG4 for Salmon & fastJCC bias learning
    bg_genes = []
    for idx in range(4):
        base = 10000 + idx * 7500
        e1 = (base + 1, base + 350)
        e2 = (base + 1201, base + 1550)
        e3 = (base + 2401, base + 3000)
        make_canonical_intron(e1[1] + 1, e2[0] - 1, "+")
        make_canonical_intron(e2[1] + 1, e3[0] - 1, "+")
        stamp(e3[1] - 24, "AATAAA")
        stamp(e3[1] + 1, "CGATCGATCGATCGATCGAT")
        bg_genes.append((f"G_BG{idx+1}", f"TX_BG{idx+1}", [e1, e2, e3]))

    genome_seq = "".join(seq_arr)
    fasta_p = data_dir / "genome.fa"
    fasta_p.write_text(f">{chrom}\n{genome_seq}\n", encoding="utf-8")
    pysam.faidx(str(fasta_p))

    def fmt_tx_gtf(
        gid: str,
        tid: str,
        exons: List[Tuple[int, int]],
        cds_segs: Optional[List[Tuple[int, int]]] = None,
        extra_attrs: str = "",
    ) -> str:
        attrs = f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}"; {extra_attrs}'.strip()
        lines = [f"{chrom}\tGENCODE\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t+\t.\t{attrs}"]
        for s, e in exons:
            lines.append(f"{chrom}\tGENCODE\texon\t{s}\t{e}\t.\t+\t.\t{attrs}")
        if cds_segs:
            cum = 0
            for s, e in cds_segs:
                frame = (3 - (cum % 3)) % 3
                # GTF CDS excludes terminal stop codon in standard GENCODE, or includes coding region; keep clean CDS blocks
                lines.append(f"{chrom}\tGENCODE\tCDS\t{s}\t{e}\t.\t+\t{frame}\t{attrs}")
                cum += e - s + 1
        return "\n".join(lines) + "\n"

    bg_gtf_block = "".join(
        fmt_tx_gtf(gid, tid, exs, extra_attrs='gene_type "protein_coding"; transcript_type "protein_coding";')
        for gid, tid, exs in bg_genes
    )

    # 1. Comprehensive GTF for Route A:
    # - G_TARGET has TX_INC_OVEREXT (overextended 3' exon [3001, 4700]!), TX_SKIP ([1001,1300]-[3001,3600]),
    #   and dead TX_DEAD_SJ ([1001,1300]-[2551,2700]-[3001,3600], 0 reads on unique SJs!).
    # - G_SILENT has 2 unexpressed isoforms (TX_SIL_MANE + TX_SIL_ALT).
    comp_gtf = data_dir / "comprehensive.gtf"
    comp_gtf.write_text(
        fmt_tx_gtf(
            "G_TARGET",
            "TX_INC_OVEREXT",
            [(1001, 1300), (2001, 2240), (3001, 4700)],
            cds_segs=[(1101, 1300), (2001, 2240), (3001, 3196)],
            extra_attrs='tag "MANE_Select"; gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + fmt_tx_gtf(
            "G_TARGET",
            "TX_SKIP",
            [(1001, 1300), (3001, 3600)],
            cds_segs=[(1101, 1300), (3001, 3196)],
            extra_attrs='gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + fmt_tx_gtf(
            "G_TARGET",
            "TX_DEAD_SJ",
            [(1001, 1300), (2551, 2700), (3001, 3600)],
            extra_attrs='gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + fmt_tx_gtf(
            "G_SILENT",
            "TX_SIL_MANE",
            [(6001, 6300), (6801, 7200)],
            extra_attrs='tag "MANE_Select"; gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + fmt_tx_gtf(
            "G_SILENT",
            "TX_SIL_ALT",
            [(6001, 6200), (6801, 7200)],
            extra_attrs='gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + bg_gtf_block,
        encoding="utf-8",
    )

    # 2. Clean minimal guide GTF for Route B (missing the dominant 3-exon inclusion isoform ENST_CAT_INC!):
    clean_guide_gtf = data_dir / "clean_guide.gtf"
    clean_guide_gtf.write_text(
        fmt_tx_gtf(
            "G_TARGET",
            "TX_SKIP",
            [(1001, 1300), (3001, 3600)],
            cds_segs=[(1101, 1300), (3001, 3196)],
            extra_attrs='tag "MANE_Select"; gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + bg_gtf_block,
        encoding="utf-8",
    )

    # 3. Comprehensive catalog_gtf for Route B containing official ENST_CAT_INC + CDS!
    catalog_gtf = data_dir / "catalog.gtf"
    catalog_gtf.write_text(
        fmt_tx_gtf(
            "G_TARGET",
            "ENST_CAT_INC",
            [(1001, 1300), (2001, 2240), (3001, 3600)],
            cds_segs=[(1101, 1300), (2001, 2240), (3001, 3196)],
            extra_attrs='gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + fmt_tx_gtf(
            "G_TARGET",
            "TX_SKIP",
            [(1001, 1300), (3001, 3600)],
            cds_segs=[(1101, 1300), (3001, 3196)],
            extra_attrs='tag "MANE_Select"; gene_type "protein_coding"; transcript_type "protein_coding";',
        )
        + bg_gtf_block,
        encoding="utf-8",
    )

    # 4. Synthesize 4 short_rna BAMs across 2 conditions (condA_1, condA_2, condB_1, condB_2)
    # Both true isoforms end cleanly at 3600!
    true_inc_exons = [(1001, 1300), (2001, 2240), (3001, 3600)]
    true_skip_exons = [(1001, 1300), (3001, 3600)]

    sample_defs = [
        ("condA_1", "condA", 260, 110, 101),
        ("condA_2", "condA", 250, 115, 102),
        ("condB_1", "condB", 180, 180, 103),
        ("condB_2", "condB", 190, 175, 104),
    ]
    bams: Dict[str, Path] = {}
    for sid, _, n_inc, n_skip, rseed in sample_defs:
        bp = data_dir / f"{sid}.bam"
        specs = [
            (true_inc_exons, "+", n_inc),
            (true_skip_exons, "+", n_skip),
            *[(exs, "+", 220) for _, _, exs in bg_genes],
        ]
        _write_coordinate_sorted_pe_bam(bp, chrom, chrom_len, genome_seq, specs, seed=rseed)
        bams[sid] = bp

    # 5. Synthesize 2 dedicated 3'-end BAMs anchoring exact CPAS cleavage at 3600 (+ background genes)
    for sid in ("condA_3p", "condB_3p"):
        bp = data_dir / f"{sid}.bam"
        sites = [(3600, "+", 90), *[(exs[-1][1], "+", 60) for _, _, exs in bg_genes]]
        _write_3p_end_bam(bp, chrom, chrom_len, genome_seq, sites)
        bams[sid] = bp

    return {
        "fasta": fasta_p,
        "comprehensive_gtf": comp_gtf,
        "clean_guide_gtf": clean_guide_gtf,
        "catalog_gtf": catalog_gtf,
        **bams,
    }


def test_snakemake_dryrun_all_five_catalog_recipes(tmp_path: Path):
    env, bins = _build_tool_env()
    if not bins["snakemake"]:
        pytest.skip("snakemake binary not available in test environment")

    proj = _stage_temp_project(tmp_path)
    dummy_fa = proj / "dummy.fa"
    dummy_gtf = proj / "dummy.gtf"
    dummy_bam = proj / "dummy.bam"
    dummy_fq = proj / "dummy_R1.fastq.gz"
    for p in (dummy_fa, dummy_gtf, dummy_bam, dummy_fq):
        p.write_text("placeholder\n", encoding="utf-8")

    recipes = [
        ("prune_reference", "comprehensive_sr", "r_prune_sr"),
        ("prune_reference", "comprehensive_with_ends", "r_prune_ends"),
        ("augment_reference", "clean_sr", "r_aug_sr"),
        ("augment_reference", "clean_lr_or_mix", "r_aug_mix"),
        ("augment_reference", "clean_multimodal", "r_aug_mm"),
    ]

    for route, recipe, run_name in recipes:
        subprocess.run(
            [
                sys.executable,
                str(proj / "config/bin/cleanflow.py"),
                "init-run",
                "--route",
                route,
                "--recipe",
                recipe,
                "--genome",
                "hg38",
                "--run-name",
                run_name,
                "--overwrite",
            ],
            cwd=str(proj),
            env=env,
            check=True,
        )
        # Populate reference paths and sample rows
        ref_p = proj / "config/references/hg38.yaml"
        ref_cfg = yaml.safe_load(ref_p.read_text(encoding="utf-8"))
        ref_cfg["reference"]["fasta"] = str(dummy_fa)
        ref_cfg["reference"]["gtf"] = str(dummy_gtf)
        ref_cfg["reference"]["catalog_gtf"] = str(dummy_gtf)
        ref_p.write_text(yaml.safe_dump(ref_cfg, sort_keys=False), encoding="utf-8")

        samp_p = proj / f"config/samples/{run_name}.tsv"
        rows = [
            "sample_id\tcondition\tassay_role\tbam\tstrandedness\tpair_group\tfastq_1\tfastq_2\tsj_tab\tnotes",
            f"sr1\tWT\tshort_rna\t{dummy_bam}\treverse\tgrp1\t{dummy_fq}\t\t\t",
            f"sr2\tKO\tshort_rna\t{dummy_bam}\treverse\tgrp2\t{dummy_fq}\t\t\t",
        ]
        if recipe in ("comprehensive_with_ends", "clean_lr_or_mix", "clean_multimodal"):
            rows.append(f"lr1\tWT\tlong_rna\t{dummy_bam}\tforward\tgrp1\t\t\t\t")
            rows.append(f"e5\tWT\tend_5p\t{dummy_bam}\tforward\t\t\t\t\t")
            rows.append(f"e3\tWT\tend_3p\t{dummy_bam}\tforward\t\t\t\t\t")
        samp_p.write_text("\n".join(rows) + "\n", encoding="utf-8")

        res = subprocess.run(
            [bins["snakemake"], "--dry-run", "--cores", "2"],
            cwd=str(proj),
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        assert "compile_jcc_trajectory_report" in res.stdout
        assert "stage2_jcc_posthoc_surgery" in res.stdout

    # Also verify alternate DAG branches: two_stage_lr_then_sr + stringtie CLI merger + kallisto engine
    run_cfg_p = proj / "config/runs/r_aug_mm.yaml"
    rc = yaml.safe_load(run_cfg_p.read_text(encoding="utf-8"))
    rc["modules"]["assembly"]["mode"] = "two_stage_lr_then_sr"
    rc["modules"]["assembly"]["merger"]["engine"] = "stringtie"
    rc["modules"]["quantification"]["engine"] = "kallisto"
    run_cfg_p.write_text(yaml.safe_dump(rc, sort_keys=False), encoding="utf-8")

    res_alt = subprocess.run(
        [bins["snakemake"], "--dry-run", "--cores", "2"],
        cwd=str(proj),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "merge_longread_preguide" in res_alt.stdout
    assert "stringtie_cli_merge_raw" in res_alt.stdout
    assert "kallisto_fastq_quant" in res_alt.stdout


def test_live_snakemake_route_a_and_route_b_end_to_end(tmp_path: Path):
    env, bins = _build_tool_env()
    missing = [k for k in ("snakemake", "salmon", "stringtie", "samtools") if not bins[k]]
    if missing:
        pytest.skip(f"Missing live bioinformatics tools for E2E execution: {missing}")

    ds = _build_synthetic_cohort_dataset(tmp_path)
    proj = _stage_temp_project(tmp_path)

    # =========================================================================
    # 1. Live End-to-End Execution of Route A (`prune_reference`)
    # =========================================================================
    subprocess.run(
        [
            sys.executable,
            str(proj / "config/bin/cleanflow.py"),
            "init-run",
            "--route",
            "prune_reference",
            "--recipe",
            "comprehensive_sr",
            "--genome",
            "hg38",
            "--run-name",
            "live_route_a",
            "--overwrite",
        ],
        cwd=str(proj),
        env=env,
        check=True,
    )
    ref_p = proj / "config/references/hg38.yaml"
    ref_p.write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(ds["fasta"]),
                    "gtf": str(ds["comprehensive_gtf"]),
                    "catalog_gtf": "",
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    (proj / "config/samples/live_route_a.tsv").write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tbam\tstrandedness\tpair_group\tfastq_1\tfastq_2\tsj_tab\tnotes",
                f"condA_1\tcondA\tshort_rna\t{ds['condA_1']}\treverse\t\t\t\t\t",
                f"condA_2\tcondA\tshort_rna\t{ds['condA_2']}\treverse\t\t\t\t\t",
                f"condB_1\tcondB\tshort_rna\t{ds['condB_1']}\treverse\t\t\t\t\t",
                f"condB_2\tcondB\tshort_rna\t{ds['condB_2']}\treverse\t\t\t\t\t",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    # Lower trigger threshold slightly on tiny synthetic locus so PELT 3' UTR trim always fires
    ra_cfg_p = proj / "config/runs/live_route_a.yaml"
    ra_cfg = yaml.safe_load(ra_cfg_p.read_text(encoding="utf-8"))
    ra_cfg["modules"]["posthoc_surgery"]["jcc_trigger_threshold"] = 0.03
    ra_cfg_p.write_text(yaml.safe_dump(ra_cfg, sort_keys=False), encoding="utf-8")

    subprocess.run(
        [bins["snakemake"], "--cores", "2", "--show-failed-logs"],
        cwd=str(proj),
        env=env,
        check=True,
    )

    ra_res = proj / "results/live_route_a"
    ra_final = load_gtf(ra_res / "annotations/final_cleaned.gtf")
    assert "G_TARGET" in ra_final.genes
    target_tids = {t.transcript_id for t in ra_final.genes["G_TARGET"].transcripts}
    assert "TX_DEAD_SJ" not in target_tids
    assert {"TX_INC_OVEREXT", "TX_SKIP"}.issubset(target_tids)

    # Unexpressed G_SILENT must retain ONLY canonical MANE isoform under default keep_canonical!
    assert "G_SILENT" in ra_final.genes
    assert [t.transcript_id for t in ra_final.genes["G_SILENT"].transcripts] == ["TX_SIL_MANE"]

    # Overextended 3' exon [3001, 4700] on TX_INC_OVEREXT should be trimmed back near ~3600 and retain CDS!
    tx_inc_cleaned = next(t for t in ra_final.genes["G_TARGET"].transcripts if t.transcript_id == "TX_INC_OVEREXT")
    assert tx_inc_cleaned.end <= 3700
    assert len(tx_inc_cleaned.cds_blocks) == 3

    ra_summary = pd.read_csv(ra_res / "jcc/jcc_trajectory_summary.tsv", sep="\t")
    assert len(ra_summary) == 3
    assert (ra_res / "jcc/jcc_trajectory_overview.png").stat().st_size > 5000

    # =========================================================================
    # 2. Live End-to-End Execution of Route B (`augment_reference` + 3'-seq + catalog_gtf)
    # =========================================================================
    subprocess.run(
        [
            sys.executable,
            str(proj / "config/bin/cleanflow.py"),
            "init-run",
            "--route",
            "augment_reference",
            "--recipe",
            "clean_multimodal",
            "--genome",
            "hg38",
            "--run-name",
            "live_route_b",
            "--overwrite",
        ],
        cwd=str(proj),
        env=env,
        check=True,
    )
    ref_p.write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(ds["fasta"]),
                    "gtf": str(ds["clean_guide_gtf"]),
                    "catalog_gtf": str(ds["catalog_gtf"]),
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    (proj / "config/samples/live_route_b.tsv").write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tbam\tstrandedness\tpair_group\tfastq_1\tfastq_2\tsj_tab\tnotes",
                f"condA_1\tcondA\tshort_rna\t{ds['condA_1']}\treverse\t\t\t\t\t",
                f"condA_2\tcondA\tshort_rna\t{ds['condA_2']}\treverse\t\t\t\t\t",
                f"condB_1\tcondB\tshort_rna\t{ds['condB_1']}\treverse\t\t\t\t\t",
                f"condB_2\tcondB\tshort_rna\t{ds['condB_2']}\treverse\t\t\t\t\t",
                f"condA_3p\tcondA\tend_3p\t{ds['condA_3p']}\tforward\t\t\t\t\t",
                f"condB_3p\tcondB\tend_3p\t{ds['condB_3p']}\tforward\t\t\t\t\t",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    subprocess.run(
        [bins["snakemake"], "--cores", "2", "--show-failed-logs"],
        cwd=str(proj),
        env=env,
        check=True,
    )

    rb_res = proj / "results/live_route_b"
    rb_final = load_gtf(rb_res / "annotations/final_cleaned.gtf")
    rb_tids = {t.transcript_id for t in rb_final.genes["G_TARGET"].transcripts}
    # StringTie assembled the missing 3-exon isoform AND native merger promoted it to ENST_CAT_INC with CDS!
    assert "ENST_CAT_INC" in rb_tids
    assert "TX_SKIP" in rb_tids
    promoted_tx = next(t for t in rb_final.genes["G_TARGET"].transcripts if t.transcript_id == "ENST_CAT_INC")
    assert len(promoted_tx.cds_blocks) == 3

    # Verify 3'-end CPAS peak caller captured site ~3600
    peaks_df = pd.read_csv(rb_res / "audit/end_peaks_called.tsv", sep="\t")
    assert ((peaks_df["kind"] == "CPAS") & (peaks_df["anchor_pos"].between(3590, 3610))).any()

    # Verify G_TARGET novel splice-site leakage (>50% in minimal Stage-0 guide) is completely resolved (0.0)
    # and Stage-2 systematic JCC is clean (< 0.20) with PASS cohort status!
    traj_df = pd.read_csv(rb_res / "jcc/jcc_gene_trajectories.tsv", sep="\t")
    g_row = traj_df[traj_df["gene_id"] == "G_TARGET"].iloc[0]
    assert float(g_row["weighted_novel_sj_frac_stage0"]) > 0.50
    assert float(g_row["weighted_novel_sj_frac_stage2"]) == pytest.approx(0.0, abs=1e-4)
    assert float(g_row["systematic_jcc_stage2"]) < 0.20
    assert str(g_row["cohort_status_stage0"]) == "CONSTITUTIVE_FAIL"
    assert str(g_row["cohort_status_stage2"]) == "PASS"
