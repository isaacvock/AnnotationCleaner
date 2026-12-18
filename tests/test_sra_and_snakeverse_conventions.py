from __future__ import annotations

import importlib.util
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import pysam
import pytest
import yaml

from annotcleaner.gtf_graph import GeneLocus, TranscriptModel, TranscriptomeGTF, load_gtf
from config import resolve_config
from params import render_star_align_args
from refs import STAR_INDEX_FILES, aligner_index_inputs, aligner_index_prefix, configured_index_is_ready
from samples import load_samples
from validation import validate_resolved_config

REPO_ROOT = Path(__file__).resolve().parents[1]
CLEANFLOW_PATH = REPO_ROOT / "config" / "bin" / "cleanflow.py"

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _load_cleanflow():
    spec = importlib.util.spec_from_file_location("cleanflow", CLEANFLOW_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _build_tool_env(extra_prepend: Optional[Path] = None) -> Tuple[Dict[str, str], Dict[str, Optional[str]]]:
    env = os.environ.copy()
    extra_bins = [
        str(Path(sys.executable).resolve().parent),
        "/home/isaac/.cache/annotcleaner_test_envs/orfanage/bin",
        "/home/isaac/.cache/annotcleaner_test_envs/minimap2/bin",
        "/home/isaac/.cache/annotcleaner_test_envs/stringtie/bin",
        "/home/isaac/miniforge3/envs/snakeverse-dev/bin",
    ]
    if extra_prepend is not None:
        extra_bins.insert(0, str(extra_prepend.resolve()))
    existing = [p for p in extra_bins if Path(p).is_dir()]
    env["PATH"] = ":".join(existing + [env.get("PATH", "")])
    env["FASTJCC_ROOT"] = str((REPO_ROOT.parent / "fastJCC").resolve())

    bins = {
        name: shutil.which(name, path=env["PATH"])
        for name in (
            "snakemake",
            "salmon",
            "stringtie",
            "samtools",
            "STAR",
            "minimap2",
            "fastp",
            "cutadapt",
            "pigz",
        )
    }
    return env, bins


def _write_plain_pe_short_fastq(
    r1_path: Path,
    r2_path: Path,
    genome_seq: str,
    tx_specs: Sequence[Tuple[List[Tuple[int, int]], int]],
    prefix: str,
    read_len: int = 75,
    frag_len: int = 175,
    seed: int = 7,
) -> None:
    """Write uncompressed reverse-stranded (ISR) paired-end FASTQ mates for '+' transcripts."""
    rng = np.random.default_rng(seed)
    q_idx = 0
    with r1_path.open("w", encoding="utf-8") as f1, r2_path.open("w", encoding="utf-8") as f2:
        for exons_1b, n_pairs in tx_specs:
            tx_seq = "".join(genome_seq[s - 1 : e] for s, e in exons_1b)
            tx_len = len(tx_seq)
            for _ in range(n_pairs):
                q_idx += 1
                fl = max(read_len + 10, min(tx_len - 2, frag_len + int(rng.integers(-10, 11))))
                f_start = int(rng.integers(0, max(1, tx_len - fl + 1)))
                frag = tx_seq[f_start : f_start + fl]
                r2_seq = frag[:read_len]
                r1_seq = _revcomp(frag[-read_len:])
                qual = "I" * read_len
                f1.write(f"@{prefix}_{q_idx}/1\n{r1_seq}\n+\n{qual}\n")
                f2.write(f"@{prefix}_{q_idx}/2\n{r2_seq}\n+\n{qual}\n")


def _write_plain_long_fastq(
    fq_path: Path,
    genome_seq: str,
    tx_specs: Sequence[Tuple[List[Tuple[int, int]], int]],
    prefix: str,
) -> None:
    """Write uncompressed sense-strand full-length long reads with a short poly(A) tail."""
    q_idx = 0
    with fq_path.open("w", encoding="utf-8") as handle:
        for exons_1b, n_reads in tx_specs:
            tx_seq = "".join(genome_seq[s - 1 : e] for s, e in exons_1b) + ("A" * 20)
            qual = "I" * len(tx_seq)
            for _ in range(n_reads):
                q_idx += 1
                handle.write(f"@{prefix}_{q_idx}\n{tx_seq}\n+\n{qual}\n")


def test_cleanflow_add_tool_and_snakeverse_validation_conventions(tmp_path: Path, capsys):
    """Verify `add-tool`, SRA layout rules, `modules.trimming`, `ADAPTER_TOOL_KEYS`, `MULTI_STAGE_TOOL_SECTIONS`, and `reference.indexes`."""
    cf = _load_cleanflow()
    proj = tmp_path / "proj"
    cfg_dir = proj / "config"
    shutil.copytree(REPO_ROOT / "config" / "_catalog", cfg_dir / "_catalog")

    assert (
        cf.main(
            [
                "init-run",
                "--route",
                "prune_reference",
                "--recipe",
                "comprehensive_sr",
                "--genome",
                "hg38",
                "--run-name",
                "sra_conv",
                "--config-dir",
                str(cfg_dir),
            ]
        )
        == 0
    )
    init_out = capsys.readouterr().out
    assert "Edit these files in order:" in init_out

    fa = proj / "genome.fa"
    gtf = proj / "ref.gtf"
    fa.write_text(">chr1\nACGT\n", encoding="utf-8")
    gtf.write_text('chr1\tref\texon\t1\t4\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n', encoding="utf-8")

    # Configure reference with SnakeVerse-style nested `reference.indexes`
    idx_dir = proj / "custom_star_index"
    idx_dir.mkdir()
    (cfg_dir / "references" / "hg38.yaml").write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(fa),
                    "gtf": str(gtf),
                    "indexes": {"star": str(idx_dir), "minimap2": None},
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    # Multi-unit SRA sample sheet
    samp_tsv = cfg_dir / "samples" / "sra_conv.tsv"
    samp_tsv.write_text(
        "sample_id\tunit_id\tcondition\tassay_role\tbam\tfastq_1\tfastq_2\tsra_id\tsra_layout\tstrandedness\n"
        "WT_1\tL001\tWT\tshort_rna\t\t\t\tSRR111111\tpaired\treverse\n"
        "WT_1\tL002\tWT\tshort_rna\t\t\t\tSRR111112\tpaired\treverse\n"
        "KO_1\tL001\tKO\tshort_rna\t\t\t\tSRR222221\tsingle\treverse\n",
        encoding="utf-8",
    )

    # 1. Remove sra_tools.yaml -> validation must ask user to run `cleanflow.py add-tool`
    (cfg_dir / "tools" / "sra_tools.yaml").unlink()
    ptr = cfg_dir / "config.yaml"
    resolved = resolve_config(ptr)
    rows, fields = load_samples(resolved["samples"], proj)
    errs, _ = validate_resolved_config(resolved, rows, fields)
    assert any("sra_tools" in e and "add-tool" in e for e in errs)

    # Restore via `cleanflow.py add-tool sra_tools`
    assert cf.main(["add-tool", "sra_tools", "--config-dir", str(cfg_dir)]) == 0
    capsys.readouterr()
    assert (cfg_dir / "tools" / "sra_tools.yaml").exists()

    resolved = resolve_config(ptr)
    rows, fields = load_samples(resolved["samples"], proj)
    errs, warns = validate_resolved_config(resolved, rows, fields)
    assert errs == []
    assert warns == []

    # 2. Verify STAR_INDEX_FILES readiness detection on `reference.indexes.star`
    assert not configured_index_is_ready(resolved, "star")
    assert aligner_index_prefix(resolved, "results/sra_conv", "star") == idx_dir.as_posix()
    assert len(aligner_index_inputs(resolved, "results/sra_conv", "star")) == 1
    for fn in STAR_INDEX_FILES:
        (idx_dir / fn).write_text("idx\n", encoding="utf-8")
    assert configured_index_is_ready(resolved, "star")
    assert aligner_index_inputs(resolved, "results/sra_conv", "star") == []

    # 3. Invalid sra_layout on long_rna (`paired`) and invalid sra_layout token
    bad_rows = [
        *rows,
        {
            **rows[0],
            "sample_id": "LR_BAD",
            "unit_id": "L001",
            "assay_role": "long_rna",
            "sra_id": "SRR999999",
            "sra_layout": "paired",
            "raw_sra_layout": "paired",
        },
    ]
    errs_lr, _ = validate_resolved_config(resolved, bad_rows, fields)
    assert any("Long-read SRA sample" in e for e in errs_lr)

    # 4. Multi-unit layout mismatch within one sample_id
    mismatch_rows = [dict(rows[0]), {**dict(rows[1]), "sra_layout": "single"}]
    errs_mm, _ = validate_resolved_config(resolved, mismatch_rows, fields)
    assert any("mixes paired-end and single-end units" in e for e in errs_mm)

    # 5. Cutadapt + auto mode rejected; sequences without read1/read2 rejected; ADAPTER_TOOL_KEYS conflict rejected
    resolved_cut = resolve_config(ptr)
    resolved_cut["modules"]["trimming"]["tool"] = "cutadapt"
    resolved_cut["modules"]["trimming"]["adapters"]["mode"] = "auto"
    errs_ca, _ = validate_resolved_config(resolved_cut, rows, fields)
    assert any("Adapter auto-detection is supported only when modules.trimming.tool is fastp" in e for e in errs_ca)

    resolved_cut["modules"]["trimming"]["adapters"] = {"mode": "sequences", "read1": "AGATCG", "read2": ""}
    errs_seq, _ = validate_resolved_config(resolved_cut, rows, fields)
    assert any("modules.trimming.adapters.read2" in e for e in errs_seq)

    resolved_cut["modules"]["trimming"]["adapters"]["read2"] = "AGATCG"
    resolved_cut["tools"]["cutadapt"]["params"]["adapter_r1"] = "CONFLICT"
    errs_conf, _ = validate_resolved_config(resolved_cut, rows, fields)
    assert any("remove from tools/cutadapt.yaml: adapter_r1" in e for e in errs_conf)

    # 6. MULTI_STAGE_TOOL_SECTIONS scalar / unknown stage rejection
    resolved_extra = resolve_config(ptr)
    resolved_extra["tools"]["star"]["extra"] = "--bad-scalar"
    errs_ex1, _ = validate_resolved_config(resolved_extra, rows, fields)
    assert any("tools/star.yaml extra must be a stage mapping" in e for e in errs_ex1)

    resolved_extra2 = resolve_config(ptr)
    resolved_extra2["tools"]["sra_tools"]["extra"] = {"unknown_stage": "--foo"}
    errs_ex2, _ = validate_resolved_config(resolved_extra2, rows, fields)
    assert any("tools/sra_tools.yaml extra has unknown stage(s): unknown_stage" in e for e in errs_ex2)

    # 7. Default STAR twopassMode: Basic and alignment.splice_guide_source validation
    star_rendered = render_star_align_args(resolved, is_gzipped=True)
    assert "--twopassMode" in star_rendered and "Basic" in star_rendered

    resolved_bad_sg = resolve_config(ptr)
    resolved_bad_sg["modules"]["alignment"]["splice_guide_source"] = "invalid_source"
    errs_sg1, _ = validate_resolved_config(resolved_bad_sg, rows, fields)
    assert any("alignment.splice_guide_source" in e for e in errs_sg1)

    resolved_missing_cat = resolve_config(ptr)
    resolved_missing_cat["reference"]["catalog_gtf"] = ""
    resolved_missing_cat["modules"]["alignment"]["splice_guide_source"] = "catalog_gtf"
    errs_sg2, _ = validate_resolved_config(resolved_missing_cat, rows, fields)
    assert any("reference.catalog_gtf is not set" in e for e in errs_sg2)


def test_snakemake_dryrun_multiunit_sra_and_cutadapt_dag(tmp_path: Path):
    """Verify Snakemake dry-run DAG for mixed BAM + local FASTQ + multi-unit SRA + cutadapt + salmon_fastq."""
    env, bins = _build_tool_env()
    if bins["snakemake"] is None:
        pytest.skip("snakemake binary not available in test environment")

    proj = tmp_path / "dag_proj"
    shutil.copytree(REPO_ROOT / "config", proj / "config")
    shutil.copytree(REPO_ROOT / "workflow", proj / "workflow")

    for fn in ("genome.fa", "guide.gtf", "wt_prealigned.bam", "ko_R1.fastq.gz", "ko_R2.fastq.gz"):
        (proj / fn).write_text("placeholder\n", encoding="utf-8")

    subprocess.run(
        [
            sys.executable,
            str(proj / "config/bin/cleanflow.py"),
            "init-run",
            "--route",
            "augment_reference",
            "--recipe",
            "clean_lr_or_mix",
            "--genome",
            "hg38",
            "--run-name",
            "sra_dag",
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
                    "fasta": str(proj / "genome.fa"),
                    "gtf": str(proj / "guide.gtf"),
                    "catalog_gtf": "",
                    "indexes": {"star": None, "minimap2": None},
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    run_p = proj / "config/runs/sra_dag.yaml"
    rcfg = yaml.safe_load(run_p.read_text(encoding="utf-8"))
    rcfg["modules"]["trimming"] = {
        "enabled": True,
        "tool": "cutadapt",
        "adapters": {
            "mode": "sequences",
            "read1": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
            "read2": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
        },
    }
    run_p.write_text(yaml.safe_dump(rcfg, sort_keys=False), encoding="utf-8")

    (proj / "config/samples/sra_dag.tsv").write_text(
        "\n".join(
            [
                "sample_id\tunit_id\tcondition\tassay_role\tpair_group\tbam\tfastq_1\tfastq_2\tsra_id\tsra_layout\tstrandedness",
                f"WT_bam\tL001\tWT\tshort_rna\t\t{proj / 'wt_prealigned.bam'}\t\t\t\t\treverse",
                "WT_sra\trun1\tWT\tshort_rna\tPG1\t\t\t\tSRR100001\tpaired\treverse",
                "WT_sra\trun2\tWT\tshort_rna\tPG1\t\t\t\tSRR100002\tpaired\treverse",
                f"KO_fq\tL001\tKO\tshort_rna\t\t\t{proj / 'ko_R1.fastq.gz'}\t{proj / 'ko_R2.fastq.gz'}\t\t\treverse",
                "WT_lr_sra\trun1\tWT\tlong_rna\tPG1\t\t\t\tSRR200001\tsingle\tforward",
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

    dry = subprocess.run(
        [bins["snakemake"], "--dry-run", "--cores", "2"],
        cwd=str(proj),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    out = dry.stdout
    assert "sra_fastq" in out
    assert "cutadapt" in out
    assert "align_short_fastq_star" in out
    assert "align_long_fastq_minimap2" in out
    assert "mix_WT_sra__WT_lr_sra" in out

    # Switch to salmon_fastq on FASTQ+SRA-only short_rna samples and confirm dry-run succeeds
    (proj / "config/samples/sra_dag.tsv").write_text(
        "\n".join(
            [
                "sample_id\tunit_id\tcondition\tassay_role\tpair_group\tbam\tfastq_1\tfastq_2\tsra_id\tsra_layout\tstrandedness",
                "WT_sra\trun1\tWT\tshort_rna\tPG1\t\t\t\tSRR100001\tpaired\treverse",
                "WT_sra\trun2\tWT\tshort_rna\tPG1\t\t\t\tSRR100002\tpaired\treverse",
                f"KO_fq\tL001\tKO\tshort_rna\t\t\t{proj / 'ko_R1.fastq.gz'}\t{proj / 'ko_R2.fastq.gz'}\t\t\treverse",
                "WT_lr_sra\trun1\tWT\tlong_rna\tPG1\t\t\t\tSRR200001\tsingle\tforward",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    rcfg["modules"]["quantification"]["engine"] = "salmon_fastq"
    run_p.write_text(yaml.safe_dump(rcfg, sort_keys=False), encoding="utf-8")

    dry_sf = subprocess.run(
        [bins["snakemake"], "--dry-run", "--cores", "2"],
        cwd=str(proj),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "salmon_fastq_quant" in dry_sf.stdout

    # Verify splice_guide_source: auto routes catalog_gtf (when set) to build_star_index & build_minimap2_junc_bed
    cat_gtf_p = proj / "full_catalog.gtf"
    cat_gtf_p.write_text("placeholder\n", encoding="utf-8")
    (proj / "config/references/hg38.yaml").write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(proj / "genome.fa"),
                    "gtf": str(proj / "guide.gtf"),
                    "catalog_gtf": str(cat_gtf_p),
                    "indexes": {"star": None, "minimap2": None},
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    dry_cat = subprocess.run(
        [bins["snakemake"], "--dry-run", "-p", "--cores", "2"],
        cwd=str(proj),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "full_catalog.gtf" in dry_cat.stdout
    assert "--twopassMode" in dry_cat.stdout and "Basic" in dry_cat.stdout
    flat_cat = " ".join(dry_cat.stdout.split())
    assert "-K 1G" in flat_cat
    assert 'minimap2 -t "$map_t"' not in dry_cat.stdout
    assert "--sample-id WT_sra --strandedness reverse --no-ends" in flat_cat
    assert "--sample-id KO_fq --strandedness reverse --no-ends" in flat_cat
    assert "--sample-id WT_lr_sra --strandedness forward --out-npz" in flat_cat

    # Override splice_guide_source: reference_gtf -> uses stage0_reference.gtf instead of full_catalog.gtf for junc-bed
    rcfg["modules"]["alignment"]["splice_guide_source"] = "reference_gtf"
    run_p.write_text(yaml.safe_dump(rcfg, sort_keys=False), encoding="utf-8")
    dry_ref = subprocess.run(
        [bins["snakemake"], "--dry-run", "-p", "--cores", "2"],
        cwd=str(proj),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "gtf-to-junc-bed --gtf results/sra_dag/annotations/stage0_reference.gtf" in " ".join(dry_ref.stdout.split())


def test_live_snakemake_sra_download_cutadapt_multiunit_and_bam_mix(tmp_path: Path):
    """End-to-end live Snakemake run combining multi-unit SRA downloads, cutadapt, STAR, minimap2, and pre-aligned BAM."""
    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir(parents=True)
    env, bins = _build_tool_env(extra_prepend=mock_bin)
    missing = [k for k in ("snakemake", "salmon", "stringtie", "samtools", "STAR", "minimap2", "cutadapt") if bins[k] is None]
    if missing:
        pytest.skip(f"Required binaries missing for live SRA workflow test: {missing}")

    from test_mixed_fastq_bam_alignment import _write_pe_short_bam

    data_dir = tmp_path / "sra_fixture"
    sra_store = data_dir / "mock_sra_store"
    sra_store.mkdir(parents=True)

    rng = np.random.default_rng(202612)
    chrom = "chrSRA"
    chrom_len = 48000
    seq_arr = rng.choice(list("ACGT"), size=chrom_len)

    def stamp(pos_1b: int, motif: str) -> None:
        seq_arr[pos_1b - 1 : pos_1b - 1 + len(motif)] = list(motif)

    def make_canon(s1: int, e1: int) -> None:
        stamp(s1, "GT")
        stamp(e1 - 1, "AG")

    # Target gene G_SRA:
    # Guide only has exon-skipping TX_SKIP: [1001..1250], [3001..3500]
    # Catalog also has 3-exon ENST_SRA_INC: [1001..1250], [2001..2240], [3001..3500] with 3-block CDS!
    make_canon(1251, 3000)
    make_canon(1251, 2000)
    make_canon(2241, 3000)

    codons = ["GCT", "GCC", "GCA", "CGT", "CGC", "AAC", "GAC", "TGC", "CAG", "GAG", "GGC", "ATC", "CTG", "AAG", "TTC"]
    # Coding length: (1250 - 1101 + 1)=150 + 240 + (3150 - 3001 + 1)=150 = 540 nt + TAA at 3151..3153
    orf_seq = "ATG" + "".join(codons[i % len(codons)] for i in range(179)) + "TAA"
    stamp(1101, orf_seq[:150])
    stamp(2001, orf_seq[150:390])
    stamp(3001, orf_seq[390:543])

    bg_genes = []
    for idx in range(3):
        base = 8000 + idx * 9000
        e1, e2, e3 = (base + 1, base + 320), (base + 1101, base + 1420), (base + 2201, base + 2750)
        make_canon(e1[1] + 1, e2[0] - 1)
        make_canon(e2[1] + 1, e3[0] - 1)
        bg_genes.append((f"G_BG{idx + 1}", f"TX_BG{idx + 1}", [e1, e2, e3]))

    genome_seq = "".join(seq_arr)
    fasta_p = data_dir / "genome.fa"
    fasta_p.write_text(f">{chrom}\n{genome_seq}\n", encoding="utf-8")
    pysam.faidx(str(fasta_p))

    skip_ex = [(1001, 1250), (3001, 3500)]
    inc_ex = [(1001, 1250), (2001, 2240), (3001, 3500)]

    tx_skip = TranscriptModel("TX_SKIP", "G_SRA", chrom, "+", tuple(skip_ex), gene_name="SRAGENE")
    tx_inc = TranscriptModel(
        "ENST_SRA_INC",
        "G_SRA",
        chrom,
        "+",
        tuple(inc_ex),
        gene_name="SRAGENE",
        gene_biotype="protein_coding",
        transcript_biotype="protein_coding",
        cds_genomic_range=(1101, 3150),
        cds_initial_phase=0,
    )

    guide_genes = {"G_SRA": GeneLocus("G_SRA", chrom, "+", [tx_skip], "SRAGENE")}
    cat_genes = {"G_SRA": GeneLocus("G_SRA", chrom, "+", [tx_skip, tx_inc], "SRAGENE", "protein_coding")}
    for gid, tid, exs in bg_genes:
        t_bg = TranscriptModel(tid, gid, chrom, "+", tuple(exs))
        guide_genes[gid] = GeneLocus(gid, chrom, "+", [t_bg])
        cat_genes[gid] = GeneLocus(gid, chrom, "+", [t_bg])

    guide_gtf = data_dir / "clean_guide.gtf"
    catalog_gtf = data_dir / "catalog.gtf"
    TranscriptomeGTF(genes=guide_genes, chrom_order=[chrom]).write_gtf(guide_gtf, emit_utrs=False)
    TranscriptomeGTF(genes=cat_genes, chrom_order=[chrom]).write_gtf(catalog_gtf, emit_utrs=False)

    # Pre-aligned BAM sample + mock SRA accessions:
    # WT_sra spans TWO paired-end SRA accessions (SRR_WT_U1 + SRR_WT_U2)
    # KO_sra spans ONE paired-end SRA accession (SRR_KO_U1)
    # WT_lr_sra is ONE single-end long-read SRA accession (SRR_LR_WT)
    wt_bam = data_dir / "wt_prealigned.bam"
    _write_pe_short_bam(
        wt_bam,
        chrom,
        chrom_len,
        genome_seq,
        [(skip_ex, 80), (inc_ex, 220), *[(exs, 180) for _, _, exs in bg_genes]],
        seed=31,
    )

    _write_plain_pe_short_fastq(
        sra_store / "SRR_WT_U1_1.fastq",
        sra_store / "SRR_WT_U1_2.fastq",
        genome_seq,
        [(skip_ex, 45), (inc_ex, 115), *[(exs, 95) for _, _, exs in bg_genes]],
        prefix="srr_wt_u1",
        seed=41,
    )
    _write_plain_pe_short_fastq(
        sra_store / "SRR_WT_U2_1.fastq",
        sra_store / "SRR_WT_U2_2.fastq",
        genome_seq,
        [(skip_ex, 45), (inc_ex, 115), *[(exs, 95) for _, _, exs in bg_genes]],
        prefix="srr_wt_u2",
        seed=42,
    )
    _write_plain_pe_short_fastq(
        sra_store / "SRR_KO_U1_1.fastq",
        sra_store / "SRR_KO_U1_2.fastq",
        genome_seq,
        [(skip_ex, 90), (inc_ex, 210), *[(exs, 180) for _, _, exs in bg_genes]],
        prefix="srr_ko_u1",
        seed=43,
    )
    _write_plain_long_fastq(
        sra_store / "SRR_LR_WT.fastq",
        genome_seq,
        [(skip_ex, 12), (inc_ex, 30), *[(exs, 18) for _, _, exs in bg_genes]],
        prefix="srr_lr_wt",
    )

    # Create mock `fasterq-dump` executable serving `sra_store` offline
    fasterq_script = mock_bin / "fasterq-dump"
    fasterq_script.write_text(
        f"""#!{sys.executable}
import sys
import shutil
from pathlib import Path

store = Path({str(sra_store)!r})
args = sys.argv[1:]
acc = None
outdir = Path(".")
i = 0
while i < len(args):
    a = args[i]
    if a in ("--threads", "-e", "--mem", "-m", "--temp", "-t", "--outdir", "-O"):
        if a in ("--outdir", "-O"):
            outdir = Path(args[i + 1])
        i += 2
        continue
    if a.startswith("-"):
        i += 1
        continue
    acc = a
    i += 1

if not acc:
    sys.exit("No accession provided to mock fasterq-dump")
outdir.mkdir(parents=True, exist_ok=True)
matched = list(store.glob(f"{{acc}}*.fastq"))
if not matched:
    sys.exit(f"Unknown mock accession: {{acc}}")
for src in matched:
    shutil.copyfile(src, outdir / src.name)
""",
        encoding="utf-8",
    )
    fasterq_script.chmod(fasterq_script.stat().st_mode | stat.S_IEXEC)

    proj = tmp_path / "live_sra_proj"
    shutil.copytree(REPO_ROOT / "config", proj / "config")
    shutil.copytree(REPO_ROOT / "workflow", proj / "workflow")

    subprocess.run(
        [
            sys.executable,
            str(proj / "config/bin/cleanflow.py"),
            "init-run",
            "--route",
            "augment_reference",
            "--recipe",
            "clean_lr_or_mix",
            "--genome",
            "hg38",
            "--run-name",
            "live_sra_mix",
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
                    "gtf": str(guide_gtf),
                    "catalog_gtf": str(catalog_gtf),
                    "indexes": {"star": None, "minimap2": None},
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    # Use cutadapt with explicit adapter sequences and disable long-read 3' end calling to focus on SRA->cutadapt->STAR/minimap2
    run_p = proj / "config/runs/live_sra_mix.yaml"
    rcfg = yaml.safe_load(run_p.read_text(encoding="utf-8"))
    rcfg["modules"]["trimming"] = {
        "enabled": True,
        "tool": "cutadapt",
        "adapters": {
            "mode": "sequences",
            "read1": "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
            "read2": "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
        },
    }
    rcfg["modules"]["end_calling"]["enabled"] = False
    run_p.write_text(yaml.safe_dump(rcfg, sort_keys=False), encoding="utf-8")

    (proj / "config/samples/live_sra_mix.tsv").write_text(
        "\n".join(
            [
                "sample_id\tunit_id\tcondition\tassay_role\tpair_group\tbam\tfastq_1\tfastq_2\tsra_id\tsra_layout\tstrandedness",
                f"WT_bam\tU1\tWT\tshort_rna\t\t{wt_bam}\t\t\t\t\treverse",
                "WT_sra\tU1\tWT\tshort_rna\tPG_WT\t\t\t\tSRR_WT_U1\tpaired\treverse",
                "WT_sra\tU2\tWT\tshort_rna\tPG_WT\t\t\t\tSRR_WT_U2\tpaired\treverse",
                "KO_sra\tU1\tKO\tshort_rna\t\t\t\t\tSRR_KO_U1\tpaired\treverse",
                "WT_lr_sra\tU1\tWT\tlong_rna\tPG_WT\t\t\t\tSRR_LR_WT\tsingle\tforward",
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

    res_dir = proj / "results/live_sra_mix"

    # 1. Verify SRA downloads for all 4 SRA units (2 paired units for WT_sra, 1 paired for KO_sra, 1 single for WT_lr_sra)
    for unit_name in ("WT_sra__U1", "WT_sra__U2", "KO_sra__U1", "WT_lr_sra__U1"):
        assert (res_dir / f"fastq/sra/{unit_name}_R1.fastq.gz").stat().st_size > 50
        assert (res_dir / f"fastq/sra/{unit_name}_R2.fastq.gz").exists()

    # 2. Verify Cutadapt trimmed ONLY the 3 short-read SRA units (and NOT long-read or BAM)
    trimmed_r1s = sorted(p.name for p in (res_dir / "fastq/trimmed").glob("*_R1.fastq.gz"))
    assert trimmed_r1s == ["KO_sra__U1_R1.fastq.gz", "WT_sra__U1_R1.fastq.gz", "WT_sra__U2_R1.fastq.gz"]

    # 3. Verify STAR index built under `reference/star/hg38` FROM `catalog_gtf` (including catalog-only introns 1251..2000 & 2241..3000!)
    #    and merged both WT_sra units into one BAM via two-pass STAR!
    assert all((res_dir / "reference/star/hg38" / fn).exists() for fn in STAR_INDEX_FILES)
    sjdb_txt = (res_dir / "reference/star/hg38/sjdbList.fromGTF.out.tab").read_text(encoding="utf-8")
    assert "1251\t2000" in sjdb_txt
    assert "2241\t3000" in sjdb_txt
    aligned_short = sorted(p.name for p in (res_dir / "aligned/short").glob("*.bam"))
    assert aligned_short == ["KO_sra.bam", "WT_sra.bam"]
    aligned_long = sorted(p.name for p in (res_dir / "aligned/long").glob("*.bam"))
    assert aligned_long == ["WT_lr_sra.bam"]

    with pysam.AlignmentFile(str(res_dir / "aligned/short/WT_sra.bam"), "rb") as bam_f:
        qnames = {aln.query_name for aln in bam_f.fetch(until_eof=True)}
    assert any(q.startswith("srr_wt_u1_") for q in qnames)
    assert any(q.startswith("srr_wt_u2_") for q in qnames)

    # 4. Verify StringTie `--mix` ran on `WT_sra` + `WT_lr_sra`, rescued `ENST_SRA_INC` with CDS, and Stage 2 JCC passed!
    assert (res_dir / "assemblies/mix_WT_sra__WT_lr_sra.gtf").exists()
    final_gtf = load_gtf(res_dir / "annotations/final_cleaned.gtf")
    tids = {t.transcript_id for t in final_gtf.genes["G_SRA"].transcripts}
    assert {"ENST_SRA_INC", "TX_SKIP"}.issubset(tids)
    inc_tx = next(t for t in final_gtf.genes["G_SRA"].transcripts if t.transcript_id == "ENST_SRA_INC")
    assert len(inc_tx.cds_blocks) == 3

    traj_df = pd.read_csv(res_dir / "jcc/jcc_gene_trajectories.tsv", sep="\t")
    g_row = traj_df[traj_df["gene_id"] == "G_SRA"].iloc[0]
    assert str(g_row["cohort_status_stage0"]) == "CONSTITUTIVE_FAIL"
    assert str(g_row["cohort_status_stage2"]) == "PASS"
