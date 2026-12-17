from __future__ import annotations

import gzip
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

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _build_tool_env() -> Tuple[Dict[str, str], Dict[str, Optional[str]]]:
    env = os.environ.copy()
    extra_bins = [
        str(Path(sys.executable).resolve().parent),
        "/home/isaac/.cache/annotcleaner_test_envs/minimap2/bin",
        "/home/isaac/.cache/annotcleaner_test_envs/stringtie/bin",
        "/home/isaac/miniforge3/envs/snakeverse-dev/bin",
    ]
    existing = [p for p in extra_bins if Path(p).is_dir()]
    env["PATH"] = ":".join(existing + [env.get("PATH", "")])
    env["FASTJCC_ROOT"] = str((REPO_ROOT.parent / "fastJCC").resolve())

    bins = {
        name: shutil.which(name, path=env["PATH"])
        for name in ("snakemake", "salmon", "stringtie", "samtools", "STAR", "minimap2", "fastp")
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
    cigar: List[Tuple[int, int]] = []
    run_start = int(positions_0b[0])
    prev = run_start
    for p in positions_0b[1:]:
        pi = int(p)
        if pi == prev + 1:
            prev = pi
        else:
            cigar.append((0, prev - run_start + 1))
            cigar.append((3, pi - prev - 1))
            run_start = pi
            prev = pi
    cigar.append((0, prev - run_start + 1))
    seq = "".join(genome_seq[int(p)] for p in positions_0b)
    return cigar, seq


def _write_pe_short_bam(
    bam_path: Path,
    chrom: str,
    chrom_len: int,
    genome_seq: str,
    tx_specs: Sequence[Tuple[List[Tuple[int, int]], int]],
    read_len: int = 75,
    frag_len: int = 175,
    seed: int = 11,
) -> None:
    """Write coordinate-sorted reverse-stranded (ISR) paired-end BAM for '+' transcripts."""
    rng = np.random.default_rng(seed)
    unsorted = bam_path.with_suffix(".unsorted.bam")
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": chrom, "LN": chrom_len}]}
    q_idx = 0
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out_bam:
        for exons_1b, n_pairs in tx_specs:
            tx_pos = np.concatenate([np.arange(s - 1, e, dtype=np.int32) for s, e in exons_1b])
            tx_len = len(tx_pos)
            for _ in range(n_pairs):
                q_idx += 1
                fl = max(read_len + 10, min(tx_len - 2, frag_len + int(rng.integers(-10, 11))))
                f_start = int(rng.integers(0, max(1, tx_len - fl + 1)))
                f_end = f_start + fl
                left_pos = tx_pos[f_start : f_start + read_len]
                right_pos = tx_pos[f_end - read_len : f_end]
                left_cigar, left_seq = _pos_list_to_cigar_and_seq(genome_seq, left_pos)
                right_cigar, right_seq = _pos_list_to_cigar_and_seq(genome_seq, right_pos)
                l_st, r_st = int(left_pos[0]), int(right_pos[0])
                tlen = int(right_pos[-1]) - l_st + 1

                a_l = pysam.AlignedSegment()
                a_l.query_name = f"bfrag_{q_idx}"
                a_l.reference_id = 0
                a_l.reference_start = l_st
                a_l.mapping_quality = 60
                a_l.cigar = left_cigar
                a_l.query_sequence = left_seq
                a_l.query_qualities = pysam.qualitystring_to_array("I" * len(left_seq))
                a_l.next_reference_id = 0
                a_l.next_reference_start = r_st
                a_l.template_length = tlen
                a_l.flag = 0x1 | 0x2 | 0x20 | 0x80

                a_r = pysam.AlignedSegment()
                a_r.query_name = f"bfrag_{q_idx}"
                a_r.reference_id = 0
                a_r.reference_start = r_st
                a_r.mapping_quality = 60
                a_r.cigar = right_cigar
                a_r.query_sequence = right_seq
                a_r.query_qualities = pysam.qualitystring_to_array("I" * len(right_seq))
                a_r.next_reference_id = 0
                a_r.next_reference_start = l_st
                a_r.template_length = -tlen
                a_r.flag = 0x1 | 0x2 | 0x10 | 0x40

                for seg, cig in ((a_l, left_cigar), (a_r, right_cigar)):
                    tags = [("NH", 1), ("HI", 1), ("NM", 0)]
                    if any(op == 3 for op, _ in cig):
                        tags.append(("XS", "+"))
                    seg.set_tags(tags)
                out_bam.write(a_l)
                out_bam.write(a_r)

    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink(missing_ok=True)


def _write_long_read_bam(
    bam_path: Path,
    chrom: str,
    chrom_len: int,
    genome_seq: str,
    tx_specs: Sequence[Tuple[List[Tuple[int, int]], int]],
) -> None:
    """Write coordinate-sorted full-length spliced long-read BAM for '+' transcripts."""
    unsorted = bam_path.with_suffix(".unsorted.bam")
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": chrom, "LN": chrom_len}]}
    idx = 0
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out_bam:
        for exons_1b, count in tx_specs:
            tx_pos = np.concatenate([np.arange(s - 1, e, dtype=np.int32) for s, e in exons_1b])
            cigar, seq = _pos_list_to_cigar_and_seq(genome_seq, tx_pos)
            for _ in range(count):
                idx += 1
                seg = pysam.AlignedSegment()
                seg.query_name = f"lrbam_{idx}"
                seg.reference_id = 0
                seg.reference_start = int(tx_pos[0])
                seg.mapping_quality = 60
                seg.cigar = cigar
                seg.query_sequence = seq
                seg.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
                seg.flag = 0
                seg.set_tags([("NH", 1), ("NM", 0), ("ts", "+"), ("XS", "+")])
                out_bam.write(seg)

    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))
    unsorted.unlink(missing_ok=True)


def _write_pe_short_fastqs_gz(
    r1_path: Path,
    r2_path: Path,
    genome_seq: str,
    tx_specs: Sequence[Tuple[List[Tuple[int, int]], int]],
    read_len: int = 75,
    frag_len: int = 175,
    seed: int = 22,
) -> None:
    """Write gzipped reverse-stranded (ISR) paired-end FASTQ files for '+' transcripts."""
    rng = np.random.default_rng(seed)
    q_str = "I" * read_len
    q_idx = 0
    with gzip.open(r1_path, "wt", encoding="ascii") as f1, gzip.open(
        r2_path, "wt", encoding="ascii"
    ) as f2:
        for exons_1b, n_pairs in tx_specs:
            tx_seq = "".join(genome_seq[s - 1 : e] for s, e in exons_1b)
            tx_len = len(tx_seq)
            for _ in range(n_pairs):
                q_idx += 1
                fl = max(read_len + 10, min(tx_len - 2, frag_len + int(rng.integers(-10, 11))))
                f_start = int(rng.integers(0, max(1, tx_len - fl + 1)))
                f_end = f_start + fl
                # ISR on '+' transcript: R1 = revcomp of 3' end, R2 = sense of 5' end
                r2_seq = tx_seq[f_start : f_start + read_len]
                r1_seq = _revcomp(tx_seq[f_end - read_len : f_end])
                f1.write(f"@sr_{q_idx}/1\n{r1_seq}\n+\n{q_str}\n")
                f2.write(f"@sr_{q_idx}/2\n{r2_seq}\n+\n{q_str}\n")


def _write_long_read_fastq_gz(
    fq_path: Path,
    genome_seq: str,
    tx_specs: Sequence[Tuple[List[Tuple[int, int]], int]],
) -> None:
    """Write gzipped forward-sense full-length cDNA/dRNA long-read FASTQ."""
    idx = 0
    with gzip.open(fq_path, "wt", encoding="ascii") as fh:
        for exons_1b, count in tx_specs:
            tx_seq = "".join(genome_seq[s - 1 : e] for s, e in exons_1b)
            qual = "I" * len(tx_seq)
            for _ in range(count):
                idx += 1
                fh.write(f"@lr_{idx}\n{tx_seq}\n+\n{qual}\n")


def _write_3p_se_fastq_gz(
    fq_path: Path,
    genome_seq: str,
    cleavage_sites_1b: Sequence[Tuple[int, int]],
    read_len: int = 60,
) -> None:
    """Write gzipped forward-stranded single-end 3'-seq FASTQ ending at exact '+' cleavage sites."""
    idx = 0
    qual = "I" * read_len
    with gzip.open(fq_path, "wt", encoding="ascii") as fh:
        for site_1b, count in cleavage_sites_1b:
            seq = genome_seq[site_1b - read_len : site_1b]
            for _ in range(count):
                idx += 1
                fh.write(f"@e3_{idx}\n{seq}\n+\n{qual}\n")


def test_validation_and_dryrun_for_mixed_fastq_and_bam_inputs(tmp_path: Path):
    env, bins = _build_tool_env()
    proj = _stage_temp_project(tmp_path)

    dummy_fa = proj / "dummy.fa"
    dummy_gtf = proj / "dummy.gtf"
    dummy_bam = proj / "dummy.bam"
    dummy_r1 = proj / "dummy_R1.fastq.gz"
    dummy_r2 = proj / "dummy_R2.fastq.gz"
    dummy_lr = proj / "dummy_lr.fastq.gz"
    for p in (dummy_fa, dummy_gtf, dummy_bam, dummy_r1, dummy_r2, dummy_lr):
        p.write_text("placeholder\n", encoding="utf-8")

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
            "mix_input_check",
            "--overwrite",
        ],
        cwd=str(proj),
        env=env,
        check=True,
    )

    ref_p = proj / "config/references/hg38.yaml"
    ref_cfg = yaml.safe_load(ref_p.read_text(encoding="utf-8"))
    ref_cfg["reference"]["fasta"] = str(dummy_fa)
    ref_cfg["reference"]["gtf"] = str(dummy_gtf)
    ref_cfg["reference"]["catalog_gtf"] = str(dummy_gtf)
    ref_p.write_text(yaml.safe_dump(ref_cfg, sort_keys=False), encoding="utf-8")

    # 1. Invalid sample row (neither bam nor fastq_1) & invalid paired-end long_rna must fail validation
    samp_p = proj / "config/samples/mix_input_check.tsv"
    samp_p.write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tbam\tstrandedness\tpair_group\tfastq_1\tfastq_2",
                "bad_empty\tWT\tshort_rna\t\treverse\t\t\t",
                f"bad_lr_pe\tWT\tlong_rna\t\tforward\t\t{dummy_lr}\t{dummy_r2}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    bad_val = subprocess.run(
        [sys.executable, str(proj / "config/bin/cleanflow.py"), "validate"],
        cwd=str(proj),
        env=env,
        capture_output=True,
        text=True,
    )
    assert bad_val.returncode != 0
    assert "must provide either a 'bam' path or a 'fastq_1' path" in bad_val.stderr
    assert "cannot specify paired-end fastq_2" in bad_val.stderr

    # 2. Valid mixed BAM + short-read FASTQ + long-read FASTQ + 3'-end SE FASTQ cohort
    samp_p.write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tbam\tstrandedness\tpair_group\tfastq_1\tfastq_2\tlong_read_preset",
                f"sr_bam\tWT\tshort_rna\t{dummy_bam}\treverse\tg1\t\t\t",
                f"sr_fq\tKO\tshort_rna\t\treverse\tg2\t{dummy_r1}\t{dummy_r2}\t",
                f"lr_bam\tWT\tlong_rna\t{dummy_bam}\tforward\tg1\t\t\t",
                f"lr_fq\tKO\tlong_rna\t\tforward\tg2\t{dummy_lr}\t\tsplice:hq",
                f"e3_fq\tWT\tend_3p\t\tforward\t\t{dummy_r1}\t\t",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    exp_res = subprocess.run(
        [sys.executable, str(proj / "config/bin/cleanflow.py"), "explain"],
        cwd=str(proj),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "2 BAM, 2 short-read FASTQ, 1 long-read FASTQ" in exp_res.stdout

    subprocess.run(
        [sys.executable, str(proj / "config/bin/cleanflow.py"), "validate"],
        cwd=str(proj),
        env=env,
        check=True,
    )

    if bins["snakemake"]:
        dry = subprocess.run(
            [bins["snakemake"], "--dry-run", "--cores", "2"],
            cwd=str(proj),
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        assert "trim_short_fastq_pe" in dry.stdout
        assert "trim_short_fastq_se" in dry.stdout
        assert "build_star_index" in dry.stdout
        assert "align_short_fastq_star" in dry.stdout
        assert "build_minimap2_junc_bed" in dry.stdout
        assert "build_minimap2_index" in dry.stdout
        assert "align_long_fastq_minimap2" in dry.stdout


def test_live_snakemake_mixed_short_long_fastq_and_bam_cohort(tmp_path: Path):
    """Run a single Snakemake pipeline combining pre-aligned BAMs, PE short-read FASTQs,
    SE 3'-end FASTQ, and long-read FASTQ (--mix assembly + catalog_gtf rescue + 3-stage fastJCC).
    """
    env, bins = _build_tool_env()
    req = ("snakemake", "salmon", "stringtie", "samtools", "STAR", "minimap2", "fastp")
    missing = [k for k in req if not bins[k]]
    if missing:
        pytest.skip(f"Missing bioinformatics binaries for live mixed FASTQ/BAM test: {missing}")

    data_dir = tmp_path / "mix_data"
    data_dir.mkdir(parents=True, exist_ok=True)
    chrom = "chrMix"
    chrom_len = 48000
    rng = np.random.default_rng(31415)
    seq_arr = np.array(list("ACGT"))[rng.integers(0, 4, size=chrom_len)]

    def stamp(pos_1b: int, motif: str) -> None:
        seq_arr[pos_1b - 1 : pos_1b - 1 + len(motif)] = list(motif)

    def make_canonical_intron(s_1b: int, e_1b: int) -> None:
        stamp(s_1b, "GT")
        stamp(e_1b - 1, "AG")

    make_canonical_intron(1301, 2000)
    make_canonical_intron(2241, 3000)
    make_canonical_intron(1301, 3000)
    stamp(3576, "AATAAA")
    stamp(3601, "CGTACGTACGTACGTACGTA")

    sense_codons = ["GCT", "GCC", "GCA", "CGT", "CGC", "AAC", "GAC", "TGC", "CAG", "GAA", "GGT", "CAT", "ATC", "CTG", "AAG", "TTC"]
    orf_full = "ATG" + "".join(sense_codons[i % len(sense_codons)] for i in range(211)) + "TAA"
    stamp(1101, orf_full[:200])
    stamp(2001, orf_full[200:440])
    stamp(3001, orf_full[440:639])

    bg_genes = []
    for idx in range(4):
        base = 10000 + idx * 7500
        e1 = (base + 1, base + 350)
        e2 = (base + 1201, base + 1550)
        e3 = (base + 2401, base + 3000)
        make_canonical_intron(e1[1] + 1, e2[0] - 1)
        make_canonical_intron(e2[1] + 1, e3[0] - 1)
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
    ) -> str:
        attrs = f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}"; gene_type "protein_coding"; transcript_type "protein_coding";'
        lines = [f"{chrom}\tGENCODE\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t+\t.\t{attrs}"]
        for s, e in exons:
            lines.append(f"{chrom}\tGENCODE\texon\t{s}\t{e}\t.\t+\t.\t{attrs}")
        if cds_segs:
            cum = 0
            for s, e in cds_segs:
                frame = (3 - (cum % 3)) % 3
                lines.append(f"{chrom}\tGENCODE\tCDS\t{s}\t{e}\t.\t+\t{frame}\t{attrs}")
                cum += e - s + 1
        return "\n".join(lines) + "\n"

    bg_block = "".join(fmt_tx_gtf(g, t, exs) for g, t, exs in bg_genes)
    clean_guide = data_dir / "clean_guide.gtf"
    clean_guide.write_text(
        fmt_tx_gtf("G_TARGET", "TX_SKIP", [(1001, 1300), (3001, 3600)], [(1101, 1300), (3001, 3196)]) + bg_block,
        encoding="utf-8",
    )
    catalog_gtf = data_dir / "catalog.gtf"
    catalog_gtf.write_text(
        fmt_tx_gtf("G_TARGET", "ENST_CAT_INC", [(1001, 1300), (2001, 2240), (3001, 3600)], [(1101, 1300), (2001, 2240), (3001, 3196)])
        + fmt_tx_gtf("G_TARGET", "TX_SKIP", [(1001, 1300), (3001, 3600)], [(1101, 1300), (3001, 3196)])
        + bg_block,
        encoding="utf-8",
    )

    inc_exons = [(1001, 1300), (2001, 2240), (3001, 3600)]
    skip_exons = [(1001, 1300), (3001, 3600)]

    # 1. Pre-aligned short_rna BAMs (one per condition — must be taken as-is!)
    sr_bam_a = data_dir / "condA_sr_pre.bam"
    sr_bam_b = data_dir / "condB_sr_pre.bam"
    _write_pe_short_bam(sr_bam_a, chrom, chrom_len, genome_seq, [(inc_exons, 240), (skip_exons, 110), *[(exs, 210) for _, _, exs in bg_genes]], seed=1)
    _write_pe_short_bam(sr_bam_b, chrom, chrom_len, genome_seq, [(inc_exons, 180), (skip_exons, 175), *[(exs, 210) for _, _, exs in bg_genes]], seed=2)

    # 2. Raw paired-end short_rna FASTQs (one per condition — must be trimmed by fastp + aligned by STAR!)
    sr_fq_a1, sr_fq_a2 = data_dir / "condA_sr_R1.fastq.gz", data_dir / "condA_sr_R2.fastq.gz"
    sr_fq_b1, sr_fq_b2 = data_dir / "condB_sr_R1.fastq.gz", data_dir / "condB_sr_R2.fastq.gz"
    _write_pe_short_fastqs_gz(sr_fq_a1, sr_fq_a2, genome_seq, [(inc_exons, 250), (skip_exons, 105), *[(exs, 210) for _, _, exs in bg_genes]], seed=3)
    _write_pe_short_fastqs_gz(sr_fq_b1, sr_fq_b2, genome_seq, [(inc_exons, 190), (skip_exons, 170), *[(exs, 210) for _, _, exs in bg_genes]], seed=4)

    # 3. Raw long_rna FASTQ (must be aligned by minimap2 --junc-bed and paired with condA_sr_fq via --mix!)
    lr_fq_a = data_dir / "condA_lr.fastq.gz"
    _write_long_read_fastq_gz(lr_fq_a, genome_seq, [(inc_exons, 35), (skip_exons, 15), *[(exs, 20) for _, _, exs in bg_genes]])

    # 4. Pre-aligned long_rna BAM (must be taken as-is!)
    lr_bam_b = data_dir / "condB_lr_pre.bam"
    _write_long_read_bam(lr_bam_b, chrom, chrom_len, genome_seq, [(inc_exons, 25), (skip_exons, 25), *[(exs, 20) for _, _, exs in bg_genes]])

    # 5. Raw single-end 3'-seq FASTQ (must be trimmed by fastp + aligned by STAR!)
    e3_fq_a = data_dir / "condA_3p.fastq.gz"
    _write_3p_se_fastq_gz(e3_fq_a, genome_seq, [(3600, 100), *[(exs[-1][1], 60) for _, _, exs in bg_genes]])

    proj = _stage_temp_project(tmp_path)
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
            "live_mixed_fq_bam",
            "--overwrite",
        ],
        cwd=str(proj),
        env=env,
        check=True,
    )

    (proj / "config/references/hg38.yaml").write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(fasta_p),
                    "gtf": str(clean_guide),
                    "catalog_gtf": str(catalog_gtf),
                    "star_index": "",
                    "minimap2_index": "",
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    (proj / "config/samples/live_mixed_fq_bam.tsv").write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tbam\tstrandedness\tpair_group\tfastq_1\tfastq_2\tsj_tab\tnotes",
                f"condA_sr_bam\tcondA\tshort_rna\t{sr_bam_a}\treverse\t\t\t\t\t",
                f"condA_sr_fq\tcondA\tshort_rna\t\treverse\tgrp_mix_A\t{sr_fq_a1}\t{sr_fq_a2}\t\t",
                f"condB_sr_bam\tcondB\tshort_rna\t{sr_bam_b}\treverse\t\t\t\t\t",
                f"condB_sr_fq\tcondB\tshort_rna\t\treverse\t\t{sr_fq_b1}\t{sr_fq_b2}\t\t",
                f"condA_lr_fq\tcondA\tlong_rna\t\tforward\tgrp_mix_A\t{lr_fq_a}\t\t\t",
                f"condB_lr_bam\tcondB\tlong_rna\t{lr_bam_b}\tforward\t\t\t\t\t",
                f"condA_3p_fq\tcondA\tend_3p\t\tforward\t\t{e3_fq_a}\t\t\t",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    subprocess.run(
        [sys.executable, str(proj / "config/bin/cleanflow.py"), "validate"],
        cwd=str(proj),
        env=env,
        check=True,
    )

    subprocess.run(
        [bins["snakemake"], "--cores", "2", "--show-failed-logs"],
        cwd=str(proj),
        env=env,
        check=True,
    )

    res_dir = proj / "results/live_mixed_fq_bam"

    # Verify ONLY FASTQ samples were aligned, while pre-aligned BAM samples were taken as-is!
    aligned_short = sorted(p.name for p in (res_dir / "aligned/short").glob("*.bam"))
    assert aligned_short == ["condA_3p_fq.bam", "condA_sr_fq.bam", "condB_sr_fq.bam"]
    aligned_long = sorted(p.name for p in (res_dir / "aligned/long").glob("*.bam"))
    assert aligned_long == ["condA_lr_fq.bam"]

    # Verify StringTie ran `--mix` on the STAR-aligned short-read + minimap2-aligned long-read pair!
    assert (res_dir / "assemblies/mix_condA_sr_fq__condA_lr_fq.gtf").exists()
    assert (res_dir / "assemblies/condB_lr_bam.gtf").exists()

    # Verify catalog_gtf rescue + CDS preservation + 3'-seq CPAS peak calling + JCC PASS
    final_gtf = load_gtf(res_dir / "annotations/final_cleaned.gtf")
    tids = {t.transcript_id for t in final_gtf.genes["G_TARGET"].transcripts}
    assert {"ENST_CAT_INC", "TX_SKIP"}.issubset(tids)
    inc_tx = next(t for t in final_gtf.genes["G_TARGET"].transcripts if t.transcript_id == "ENST_CAT_INC")
    assert len(inc_tx.cds_blocks) == 3

    peaks_df = pd.read_csv(res_dir / "audit/end_peaks_called.tsv", sep="\t")
    assert ((peaks_df["kind"] == "CPAS") & (peaks_df["anchor_pos"].between(3590, 3610))).any()

    traj_df = pd.read_csv(res_dir / "jcc/jcc_gene_trajectories.tsv", sep="\t")
    g_row = traj_df[traj_df["gene_id"] == "G_TARGET"].iloc[0]
    assert str(g_row["cohort_status_stage0"]) == "CONSTITUTIVE_FAIL"
    assert str(g_row["cohort_status_stage2"]) == "PASS"
