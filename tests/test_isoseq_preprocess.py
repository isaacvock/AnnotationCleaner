from __future__ import annotations

import gzip
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pysam
import pytest
import yaml

from annotcleaner.bam_digest import SampleBamDigest
from annotcleaner.gtf_graph import GeneLocus, TranscriptModel, TranscriptomeGTF, load_gtf
from annotcleaner.pacbio_prep import inspect_pacbio_ubam
from samples import effective_row_pacbio_stage, inspect_bam_file, load_samples
from validation import validate_resolved_config

REPO_ROOT = Path(__file__).resolve().parents[1]
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _build_tool_env(extra_prepend: Optional[Path] = None) -> Tuple[Dict[str, str], Dict[str, Optional[str]]]:
    env = os.environ.copy()
    extra_bins = []
    if extra_prepend is not None:
        extra_bins.append(str(extra_prepend.resolve()))
    extra_bins.extend(
        [
            str(Path(sys.executable).resolve().parent),
            "/home/isaac/.cache/annotcleaner_test_envs/isoseq/bin",
            "/home/isaac/.cache/annotcleaner_test_envs/minimap2/bin",
            "/home/isaac/.cache/annotcleaner_test_envs/stringtie/bin",
            "/home/isaac/.cache/annotcleaner_test_envs/orfanage/bin",
            "/home/isaac/miniforge3/envs/snakeverse-dev/bin",
        ]
    )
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
            "skera",
            "lima",
            "isoseq",
            "pbindex",
            "pbmerge",
        )
    }
    return env, bins


def _write_pacbio_ubam(
    bam_path: Path,
    sequences: Sequence[str],
    read_type: str = "CCS",
    pg_lines: Optional[List[Dict[str, str]]] = None,
    qname_template: str = "m84001_260101_000000/{idx}/ccs",
) -> None:
    hdr: Dict[str, object] = {
        "HD": {"VN": "1.5", "SO": "unknown", "pb": "3.0.7"},
        "RG": [
            {
                "ID": "deadbeef",
                "PL": "PACBIO",
                "DS": f"READTYPE={read_type};BINDINGKIT=101-894-200;SEQUENCINGKIT=101-826-100;BASECALLERVERSION=5.0.0",
                "PU": "m84001_260101_000000",
                "PM": "REVIO",
            }
        ],
    }
    if pg_lines:
        hdr["PG"] = pg_lines

    bam_path.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(str(bam_path), "wb", header=hdr) as out_bam:
        for idx, seq in enumerate(sequences, start=1):
            rec = pysam.AlignedSegment()
            rec.query_name = qname_template.format(idx=idx, length=len(seq))
            rec.query_sequence = seq
            rec.flag = 4
            rec.reference_id = -1
            rec.reference_start = -1
            rec.mapping_quality = 255
            rec.query_qualities = pysam.qualitystring_to_array("~" * len(seq))
            tags: List[Tuple[str, object]] = [("RG", "deadbeef"), ("zm", idx)]
            if read_type == "CCS":
                tags.extend([("np", 10), ("rq", 0.999)])
            rec.set_tags(tags)
            out_bam.write(rec)


def _write_aligned_genome_bam(bam_path: Path) -> None:
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=hdr) as out_bam:
        rec = pysam.AlignedSegment()
        rec.query_name = "aln_1"
        rec.reference_id = 0
        rec.reference_start = 100
        rec.cigartuples = [(0, 100)]
        rec.query_sequence = "A" * 100
        rec.flag = 0
        rec.mapping_quality = 60
        out_bam.write(rec)


def test_pacbio_ubam_autodetection_and_footgun_validation(tmp_path: Path):
    """Verify pure-stdlib BAM stage auto-detection and all validation guards (including Snakedeploy config-only mode)."""
    aligned_bam = tmp_path / "aligned.bam"
    subreads_bam = tmp_path / "raw.subreads.bam"
    hifi_bam = tmp_path / "std.hifi.bam"
    mas8_bam = tmp_path / "kinnex8.hifi.bam"
    mas16_bam = tmp_path / "kinnex16.hifi.bam"
    flnc_bam = tmp_path / "refined.flnc.bam"

    body = "ACGTACGTACGTGCATGCAT" * 10
    cdna = "GCAATGAAGTCGCAGGGTTGGG" + body + ("A" * 30) + "GTACTCTGCGTTGATACCACTGCTT"

    _write_aligned_genome_bam(aligned_bam)
    _write_pacbio_ubam(
        subreads_bam,
        [cdna, _revcomp(cdna)],
        read_type="SUBREAD",
        qname_template="m64011_260101_000000/{idx}/0_{length}",
    )
    _write_pacbio_ubam(hifi_bam, [cdna, _revcomp(cdna)], read_type="CCS")
    # Kinnex MAS8 (adapters A, B, C) vs MAS16 (adapters A, I, J)
    _write_pacbio_ubam(
        mas8_bam,
        ["AGCTTACTTGTGAAGAT" + cdna + "ACTTGTAAGCTGTCTAT" + cdna + "ACTCTGTCAGGTCCGAT"],
        read_type="CCS",
    )
    _write_pacbio_ubam(
        mas16_bam,
        ["AGCTTACTTGTGAAGAT" + cdna + "AGTGCGTTGCGAATTGT" + cdna + "AATTGCGTAGTTGGCCT"],
        read_type="CCS",
    )
    _write_pacbio_ubam(
        flnc_bam,
        [body],
        read_type="CCS",
        pg_lines=[{"ID": "refine", "VN": "26.2.0", "CL": "refine --require-polya fl.bam p.fa flnc.bam"}],
    )

    assert inspect_bam_file(aligned_bam)["n_ref"] == 1
    for path, expected in (
        (subreads_bam, "subreads"),
        (hifi_bam, "hifi"),
        (mas8_bam, "kinnex_mas8"),
        (mas16_bam, "kinnex_mas16"),
        (flnc_bam, "flnc"),
    ):
        assert inspect_bam_file(path)["pacbio_stage"] == expected
        assert inspect_pacbio_ubam(path)["stage"] == expected
        assert effective_row_pacbio_stage({"pacbio_stage": "auto", "resolved_pacbio_bam": str(path)}) == expected

    # Deploy a Snakedeploy-style workspace containing ONLY `config/` (no `workflow/`) to verify self-contained cleanflow.py
    sd_proj = tmp_path / "snakedeploy_ws"
    shutil.copytree(REPO_ROOT / "config", sd_proj / "config")
    fa_p = tmp_path / "ref.fa"
    gtf_p = tmp_path / "ref.gtf"
    fq_p = tmp_path / "reads.fastq.gz"
    for p in (fa_p, gtf_p, fq_p):
        p.write_text("placeholder\n", encoding="utf-8")

    subprocess.run(
        [
            sys.executable,
            str(sd_proj / "config/bin/cleanflow.py"),
            "init-run",
            "--route",
            "augment_reference",
            "--recipe",
            "clean_lr_or_mix",
            "--genome",
            "hg38",
            "--run-name",
            "pb_check",
            "--overwrite",
        ],
        cwd=str(sd_proj),
        check=True,
    )
    ref_p = sd_proj / "config/references/hg38.yaml"
    ref_p.write_text(
        yaml.safe_dump(
            {"reference": {"name": "hg38", "fasta": str(fa_p), "gtf": str(gtf_p), "catalog_gtf": None}},
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    # 1. Footgun checks:
    # - uBAM placed in `bam`
    # - aligned genome BAM placed in `pacbio_bam`
    # - `sra_id` + `pacbio_stage: auto`
    # - `fastq_1` + `pacbio_stage: subreads`
    # - `pacbio_bam` on `short_rna`
    samp_p = sd_proj / "config/samples/pb_check.tsv"
    samp_p.write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tbam\tpacbio_bam\tpacbio_stage\tfastq_1\tsra_id\tstrandedness",
                f"sr_ok\tWT\tshort_rna\t{aligned_bam}\t\t\t\t\treverse",
                f"ubam_in_bam\tWT\tlong_rna\t{hifi_bam}\t\t\t\t\tauto",
                f"alnbam_in_pb\tWT\tlong_rna\t\t{aligned_bam}\tauto\t\t\tauto",
                "sra_auto\tWT\tlong_rna\t\t\tauto\t\tSRR32329125\tauto",
                f"fq_with_stage\tWT\tlong_rna\t\t\tsubreads\t{fq_p}\t\tauto",
                f"sr_with_pb\tWT\tshort_rna\t\t{hifi_bam}\tauto\t\t\treverse",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    bad = subprocess.run(
        [sys.executable, str(sd_proj / "config/bin/cleanflow.py"), "validate"],
        cwd=str(sd_proj),
        capture_output=True,
        text=True,
    )
    assert bad.returncode != 0
    assert "unaligned BAM (0 @SQ reference contigs) in column 'bam'" in bad.stderr
    assert "aligned genome BAM (1 @SQ reference contigs) in column 'pacbio_bam'" in bad.stderr
    assert "specify an explicit pacbio_stage" in bad.stderr
    assert "cannot combine 'pacbio_stage' with 'fastq_1'" in bad.stderr
    assert "valid only for assay_role='long_rna'" in bad.stderr

    # 2. Valid configuration passes both Snakedeploy `cleanflow.py validate` & `workflow/lib/validation.py`
    samp_p.write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tpair_group\tbam\tpacbio_bam\tpacbio_stage\tsra_id\tstrandedness",
                f"WT_sr\tWT\tshort_rna\tG1\t{aligned_bam}\t\t\t\treverse",
                f"WT_kinnex\tWT\tlong_rna\tG1\t\t{mas8_bam}\tauto\t\tauto",
                "KO_sra_pb\tKO\tlong_rna\t\t\t\tsubreads\tSRR32329124\tauto",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    ok = subprocess.run(
        [sys.executable, str(sd_proj / "config/bin/cleanflow.py"), "validate"],
        cwd=str(sd_proj),
        capture_output=True,
        text=True,
    )
    assert ok.returncode == 0, ok.stderr

    exp = subprocess.run(
        [sys.executable, str(sd_proj / "config/bin/cleanflow.py"), "explain"],
        cwd=str(sd_proj),
        capture_output=True,
        text=True,
        check=True,
    )
    assert "2 PacBio preprocess unit(s)" in exp.stdout
    assert "isoseq" in exp.stdout

    # Also verify `load_samples` automatically promotes `strandedness: auto` -> `forward` on PacBio preprocess rows
    loaded_rows, loaded_fields = load_samples(samp_p, sd_proj)
    by_id = {r["sample_id"]: r for r in loaded_rows}
    assert by_id["WT_kinnex"]["strandedness"] == "forward"
    assert by_id["KO_sra_pb"]["strandedness"] == "forward"
    errs, _ = validate_resolved_config(
        yaml.safe_load((sd_proj / "config/runs/pb_check.yaml").read_text(encoding="utf-8"))
        | {
            "reference": {"name": "hg38", "fasta": str(fa_p), "gtf": str(gtf_p)},
            "tools": {
                p.stem: yaml.safe_load(p.read_text(encoding="utf-8"))
                for p in (sd_proj / "config/tools").glob("*.yaml")
            },
        },
        loaded_rows,
        sample_fields=loaded_fields,
    )
    assert errs == []


def test_fetch_sra_bam_ena_mock_and_requester_pays_guard(tmp_path: Path):
    """Test `pacbio_prep.py fetch-sra-bam` against offline ENA filereport fixtures (file:// and s3:// guard)."""
    prep_py = REPO_ROOT / "workflow/annotcleaner/pacbio_prep.py"
    src_sub = tmp_path / "origin.subreads.bam"
    _write_pacbio_ubam(
        src_sub,
        ["ACGT" * 40],
        read_type="SUBREAD",
        qname_template="m64/1/0_{length}",
    )

    ena_ok = tmp_path / "ena_ok.tsv"
    ena_ok.write_text(
        f"run_accession\tsubmitted_ftp\tsubmitted_bytes\nSRR111111\t{src_sub.resolve().as_uri()}\t1024\n",
        encoding="utf-8",
    )
    out_bam = tmp_path / "dl" / "SRR111111.raw.bam"
    env_ok = os.environ.copy()
    env_ok["ANNOTCLEANER_ENA_FILEREPORT_URL"] = ena_ok.resolve().as_uri()
    r_ok = subprocess.run(
        [sys.executable, str(prep_py), "fetch-sra-bam", "--accession", "SRR111111", "--output", str(out_bam)],
        env=env_ok,
        capture_output=True,
        text=True,
    )
    assert r_ok.returncode == 0, r_ok.stderr
    assert inspect_pacbio_ubam(out_bam)["stage"] == "subreads"

    # Requester-pays S3 bucket URL must fail fast with actionable aws s3 cp --request-payer message
    ena_s3 = tmp_path / "ena_s3.tsv"
    ena_s3.write_text(
        "run_accession\tsubmitted_ftp\tsubmitted_bytes\n"
        "SRR32329124\ts3://sra-pub-src-1/SRR32329124/SMG1i.subreads.bam\t34000000000\n",
        encoding="utf-8",
    )
    env_s3 = os.environ.copy()
    env_s3["ANNOTCLEANER_ENA_FILEREPORT_URL"] = ena_s3.resolve().as_uri()
    r_s3 = subprocess.run(
        [
            sys.executable,
            str(prep_py),
            "fetch-sra-bam",
            "--accession",
            "SRR32329124",
            "--output",
            str(tmp_path / "s3_fail.bam"),
        ],
        env=env_s3,
        capture_output=True,
        text=True,
    )
    assert r_s3.returncode != 0
    assert "--request-payer requester" in r_s3.stderr
    assert "pacbio_bam" in r_s3.stderr


def test_snakemake_isoseq_preprocess_dag_dryruns(tmp_path: Path):
    """Verify static Snakemake DAG plans `ccs --chunk` scatter jobs for subreads, skips `ccs` for HiFi, and passes `-ax splice:hq -uf -y`."""
    env, bins = _build_tool_env()
    if bins["snakemake"] is None:
        pytest.skip("snakemake binary not available")

    proj = tmp_path / "dag_proj"
    shutil.copytree(REPO_ROOT / "config", proj / "config")
    shutil.copytree(REPO_ROOT / "workflow", proj / "workflow")

    fa_p = proj / "genome.fa"
    gtf_p = proj / "guide.gtf"
    fa_p.write_text(">chr1\n" + ("ACGT" * 250) + "\n", encoding="utf-8")
    gtf_p.write_text(
        'chr1\tG\texon\t1\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n'
        'chr1\tG\texon\t401\t600\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n',
        encoding="utf-8",
    )

    sr_bam = proj / "sr.bam"
    sub_bam = proj / "local.subreads.bam"
    hifi_bam = proj / "local.hifi.bam"
    _write_aligned_genome_bam(sr_bam)
    cdna = "GCAATGAAGTCGCAGGGTTGGG" + ("ACGT" * 80) + ("A" * 28) + "GTACTCTGCGTTGATACCACTGCTT"
    _write_pacbio_ubam(sub_bam, [cdna], read_type="SUBREAD", qname_template="m64/{idx}/0_{length}")
    _write_pacbio_ubam(hifi_bam, [cdna], read_type="CCS")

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
            "pb_dag",
            "--overwrite",
        ],
        cwd=str(proj),
        env=env,
        check=True,
    )
    (proj / "config/references/hg38.yaml").write_text(
        yaml.safe_dump(
            {"reference": {"name": "hg38", "fasta": str(fa_p), "gtf": str(gtf_p), "catalog_gtf": None}},
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    run_p = proj / "config/runs/pb_dag.yaml"
    rcfg = yaml.safe_load(run_p.read_text(encoding="utf-8"))
    rcfg["modules"]["isoseq_preprocess"]["ccs_chunks"] = 3
    run_p.write_text(yaml.safe_dump(rcfg, sort_keys=False), encoding="utf-8")

    (proj / "config/samples/pb_dag.tsv").write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tpair_group\tbam\tpacbio_bam\tpacbio_stage\tsra_id\tstrandedness",
                f"WT_sr\tWT\tshort_rna\tW1\t{sr_bam}\t\t\t\treverse",
                f"WT_hifi\tWT\tlong_rna\tW1\t\t{hifi_bam}\tauto\t\tauto",
                f"KO_sub\tKO\tlong_rna\t\t\t{sub_bam}\tauto\t\tauto",
                "KO_sra_sub\tKO\tlong_rna\t\t\t\tsubreads\tSRR32329124\tauto",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    dry = subprocess.run(
        [bins["snakemake"], "--dry-run", "-p", "--cores", "4"],
        cwd=str(proj),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    out = dry.stdout
    flat = " ".join(out.split())
    # SRA original BAM rule runs for KO_sra_sub (NOT sra_fastq fasterq-dump!)
    assert "download_pacbio_sra_bam" in out
    assert "sra_fastq" not in out
    # 3 ccs chunks planned for KO_sub and KO_sra_sub, but NOT for WT_hifi!
    assert '--chunk "1/3"' in flat and '--chunk "2/3"' in flat and '--chunk "3/3"' in flat
    assert "KO_sub__unit1.chunk_1_of_3.ccs.bam" in out
    assert "KO_sra_sub__unit1.chunk_3_of_3.ccs.bam" in out
    assert "WT_hifi__unit1.chunk_" not in out
    assert "merge_pacbio_ccs_chunks" in out
    assert "preprocess_pacbio_isoseq_unit" in out
    # minimap2 automatically receives -ax splice:hq -uf --MD -y!
    assert "-ax splice:hq -uf --MD -y" in flat


def test_live_snakemake_kinnex_and_sra_subreads_isoseq_end_to_end(tmp_path: Path):
    """Execute a live Snakemake run with real skera/lima/isoseq/pbmerge/pbindex + STAR/minimap2/StringTie/Salmon/fastJCC."""
    mock_bin = tmp_path / "mock_bin"
    mock_bin.mkdir(parents=True)

    # Provide a deterministic `ccs` chunking wrapper so synthetic multi-pass subreads (without proprietary
    # SMRT Link pulse-frame model tables) collapse per ZMW chunk and feed real pbmerge -> lima -> isoseq refine!
    mock_ccs = mock_bin / "ccs"
    mock_ccs.write_text(
        f"#!{sys.executable}\n"
        "import sys, pysam\n"
        "args = sys.argv[1:]\n"
        "chunk_str = '1/1'\n"
        "pos = []\n"
        "i = 0\n"
        "while i < len(args):\n"
        "    if args[i] == '--chunk':\n"
        "        chunk_str = args[i + 1]; i += 2\n"
        "    elif args[i] in ('-j', '--num-threads', '--min-rq', '--min-passes', '--log-level', '--log-file'):\n"
        "        i += 2\n"
        "    elif args[i].startswith('-'):\n"
        "        i += 1\n"
        "    else:\n"
        "        pos.append(args[i]); i += 1\n"
        "in_bam, out_bam = pos[0], pos[1]\n"
        "c_idx, c_tot = [int(x) for x in chunk_str.split('/')]\n"
        "hdr = {'HD': {'VN': '1.5', 'SO': 'unknown', 'pb': '3.0.7'},\n"
        "       'RG': [{'ID': 'deadbeef', 'PL': 'PACBIO', 'DS': 'READTYPE=CCS', 'PU': 'm64011_260101_000000', 'PM': 'SEQUELII'}]}\n"
        "seen_zm = set()\n"
        "records = []\n"
        "with pysam.AlignmentFile(in_bam, 'rb', check_sq=False) as sf:\n"
        "    for r in sf:\n"
        "        zm = int(r.get_tag('zm')) if r.has_tag('zm') else 1\n"
        "        if zm in seen_zm:\n"
        "            continue\n"
        "        seen_zm.add(zm)\n"
        "        if ((zm - 1) % c_tot) + 1 == c_idx:\n"
        "            records.append((zm, r.query_sequence))\n"
        "with pysam.AlignmentFile(out_bam, 'wb', header=hdr) as out:\n"
        "    for zm, seq in records:\n"
        "        a = pysam.AlignedSegment()\n"
        "        a.query_name = f'm64011_260101_000000/{zm}/ccs'\n"
        "        a.query_sequence = seq\n"
        "        a.flag = 4\n"
        "        a.mapping_quality = 255\n"
        "        a.query_qualities = pysam.qualitystring_to_array('~' * len(seq))\n"
        "        a.set_tags([('RG', 'deadbeef'), ('zm', zm), ('np', 8), ('rq', 0.999)])\n"
        "        out.write(a)\n",
        encoding="utf-8",
    )
    mock_ccs.chmod(mock_ccs.stat().st_mode | stat.S_IEXEC)

    env, bins = _build_tool_env(extra_prepend=mock_bin)
    req = ("snakemake", "salmon", "stringtie", "samtools", "STAR", "minimap2", "skera", "lima", "isoseq", "pbindex", "pbmerge")
    missing = [k for k in req if bins[k] is None]
    if missing:
        pytest.skip(f"Missing bioinformatics binaries for live PacBio Iso-Seq integration test: {missing}")

    # Build 40 kb synthetic genome with canonical GT..AG introns, AATAAA PAS motifs, and novel 3-exon isoform TX_NOVEL
    chrom = "chrPb"
    chrom_len = 40000
    rng = np.random.default_rng(31415)
    seq_arr = np.array(list("ACGT"))[rng.integers(0, 4, size=chrom_len)]

    def stamp(pos_1b: int, motif: str) -> None:
        seq_arr[pos_1b - 1 : pos_1b - 1 + len(motif)] = list(motif)

    def make_canon_intron(s1: int, e1: int) -> None:
        stamp(s1, "GT")
        stamp(e1 - 1, "AG")

    # Target gene G_TARGET:
    #   MANE guide TX_MANE: [1001..1300] -> [3501..3950] (PAS at 3928)
    #   Novel Iso-Seq + SMG1i isoform TX_NOVEL: [1001..1300] -> [2201..2450] -> [3501..3950]
    tx_mane_ex = [(1001, 1300), (3501, 3950)]
    tx_novel_ex = [(1001, 1300), (2201, 2450), (3501, 3950)]
    make_canon_intron(1301, 3500)
    make_canon_intron(1301, 2200)
    make_canon_intron(2451, 3500)
    stamp(3928, "AATAAA")
    # Ensure no accidental downstream polyA internal priming tract at 3951..3965
    stamp(3951, "CGTACGTACGTACGT")

    bg_genes = []
    for idx in range(3):
        base = 9000 + idx * 9000
        e1, e2, e3 = (base + 1, base + 320), (base + 1201, base + 1520), (base + 2501, base + 3000)
        make_canon_intron(e1[1] + 1, e2[0] - 1)
        make_canon_intron(e2[1] + 1, e3[0] - 1)
        stamp(e3[1] - 22, "AATAAA")
        bg_genes.append((f"G_BG{idx + 1}", f"TX_BG{idx + 1}", [e1, e2, e3]))

    genome_seq = "".join(seq_arr)
    data_dir = tmp_path / "data"
    data_dir.mkdir(parents=True)
    fa_p = data_dir / "genome.fa"
    fa_p.write_text(f">{chrom}\n{genome_seq}\n", encoding="utf-8")
    pysam.faidx(str(fa_p))

    genes_dict = {
        "G_TARGET": GeneLocus(
            "G_TARGET",
            chrom,
            "+",
            [TranscriptModel("TX_MANE", "G_TARGET", chrom, "+", tuple(tx_mane_ex))],
        )
    }
    for gid, tid, exs in bg_genes:
        genes_dict[gid] = GeneLocus(gid, chrom, "+", [TranscriptModel(tid, gid, chrom, "+", tuple(exs))])
    guide_p = data_dir / "mane.gtf"
    TranscriptomeGTF(genes=genes_dict, chrom_order=[chrom]).write_gtf(guide_p, emit_utrs=False)

    def _tx_cdna(exons: Sequence[Tuple[int, int]]) -> str:
        return "".join(genome_seq[s - 1 : e] for s, e in exons)

    # Write short-read PE FASTQs for DMSO (TX_MANE) and SMG1i (TX_MANE + TX_NOVEL)
    from test_mixed_fastq_bam_alignment import _write_pe_short_fastqs_gz

    dmso_r1, dmso_r2 = data_dir / "dmso_R1.fastq.gz", data_dir / "dmso_R2.fastq.gz"
    smg_r1, smg_r2 = data_dir / "smg_R1.fastq.gz", data_dir / "smg_R2.fastq.gz"
    bg_specs = [(exs, 120) for _, _, exs in bg_genes]
    _write_pe_short_fastqs_gz(dmso_r1, dmso_r2, genome_seq, [(tx_mane_ex, 220)] + bg_specs, seed=101)
    _write_pe_short_fastqs_gz(smg_r1, smg_r2, genome_seq, [(tx_mane_ex, 160), (tx_novel_ex, 200)] + bg_specs, seed=202)

    # 1. DMSO long-read input: local Kinnex MAS8 concatenated HiFi BAM (`pacbio_stage: auto` -> auto-detected `kinnex_mas8`!)
    #    Mix forward and reverse-complement cDNA inserts + NEB_5p and Clontech_5p primers!
    mane_mol_neb = "GCAATGAAGTCGCAGGGTTGGG" + _tx_cdna(tx_mane_ex) + ("A" * 32) + "GTACTCTGCGTTGATACCACTGCTT"
    bg1_mol_clon = "AAGCAGTGGTATCAACGCAGAGTACATGGGG" + _tx_cdna(bg_genes[0][2]) + ("A" * 28) + "GTACTCTGCGTTGATACCACTGCTT"
    kinnex_concat = (
        "AGCTTACTTGTGAAGAT"
        + mane_mol_neb
        + "ACTTGTAAGCTGTCTAT"
        + _revcomp(mane_mol_neb)
        + "ACTCTGTCAGGTCCGAT"
        + bg1_mol_clon
        + "ACCTCCTCCTCCAGAAT"
    )
    dmso_kinnex_bam = data_dir / "dmso_kinnex.hifi_reads.bam"
    _write_pacbio_ubam(dmso_kinnex_bam, [kinnex_concat] * 12, read_type="CCS")

    # 2. SMG1i long-read input: multi-pass `subreads.bam` fetched via `sra_id: SRR32329124` + `pacbio_stage: subreads`!
    novel_mol = "GCAATGAAGTCGCAGGGTTGGG" + _tx_cdna(tx_novel_ex) + ("A" * 35) + "GTACTCTGCGTTGATACCACTGCTT"
    smg_subreads_origin = data_dir / "SMG1i.subreads.bam"
    hdr_sub = {
        "HD": {"VN": "1.5", "SO": "unknown", "pb": "3.0.7"},
        "RG": [{"ID": "deadbeef", "PL": "PACBIO", "DS": "READTYPE=SUBREAD", "PU": "m64011_260101_000000", "PM": "SEQUELII"}],
    }
    with pysam.AlignmentFile(str(smg_subreads_origin), "wb", header=hdr_sub) as out_sub:
        for zm in range(1, 31):
            mol = novel_mol if zm <= 20 else mane_mol_neb
            for pass_i in range(3):
                sq = mol if (pass_i % 2 == 0) else _revcomp(mol)
                rec = pysam.AlignedSegment()
                rec.query_name = f"m64011_260101_000000/{zm}/{pass_i * 900}_{pass_i * 900 + len(sq)}"
                rec.query_sequence = sq
                rec.flag = 4
                rec.mapping_quality = 255
                rec.query_qualities = pysam.qualitystring_to_array("8" * len(sq))
                rec.set_tag("RG", "deadbeef", "Z")
                rec.set_tag("zm", zm, "i")
                out_sub.write(rec)

    ena_fixture = data_dir / "ena_srr32329124.tsv"
    ena_fixture.write_text(
        f"run_accession\tsubmitted_ftp\tsubmitted_bytes\nSRR32329124\t{smg_subreads_origin.resolve().as_uri()}\t99999\n",
        encoding="utf-8",
    )
    env["ANNOTCLEANER_ENA_FILEREPORT_URL"] = ena_fixture.resolve().as_uri()

    # Stage full workflow project and run Snakemake end-to-end
    proj = tmp_path / "live_pb_proj"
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
            "pb_live",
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
                    "fasta": str(fa_p),
                    "gtf": str(guide_p),
                    "catalog_gtf": None,
                    "indexes": {"star": None, "minimap2": None},
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    # Small genome SA index adjustment for STAR
    star_p = proj / "config/tools/star.yaml"
    star_cfg = yaml.safe_load(star_p.read_text(encoding="utf-8"))
    star_cfg["params"]["index"]["genomeSAindexNbases"] = 6
    star_p.write_text(yaml.safe_dump(star_cfg, sort_keys=False), encoding="utf-8")

    run_p = proj / "config/runs/pb_live.yaml"
    rcfg = yaml.safe_load(run_p.read_text(encoding="utf-8"))
    rcfg["modules"]["trimming"]["enabled"] = False
    rcfg["modules"]["isoseq_preprocess"]["ccs_chunks"] = 2
    for rk in rcfg.get("resources", {}):
        rcfg["resources"][rk]["threads"] = 2
    run_p.write_text(yaml.safe_dump(rcfg, sort_keys=False), encoding="utf-8")

    (proj / "config/samples/pb_live.tsv").write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tpair_group\tpacbio_bam\tpacbio_stage\tfastq_1\tfastq_2\tsra_id\tstrandedness",
                f"DMSO_sr\tDMSO\tshort_rna\tG_DMSO\t\t\t{dmso_r1}\t{dmso_r2}\t\treverse",
                f"SMG1i_sr\tSMG1i\tshort_rna\tG_SMG1i\t\t\t{smg_r1}\t{smg_r2}\t\treverse",
                f"DMSO_lr\tDMSO\tlong_rna\tG_DMSO\t{dmso_kinnex_bam}\tauto\t\t\t\tauto",
                "SMG1i_lr\tSMG1i\tlong_rna\tG_SMG1i\t\tsubreads\t\t\tSRR32329124\tauto",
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
        [bins["snakemake"], "--cores", "4", "--rerun-triggers", "mtime"],
        cwd=str(proj),
        env=env,
        check=True,
    )

    res_dir = proj / "results/pb_live"

    # 1. Verify Kinnex MAS8 auto-detection & real skera -> lima -> isoseq refine summary
    kinnex_sum = json.loads((res_dir / "audit/isoseq/DMSO_lr__unit1.preprocess_summary.json").read_text(encoding="utf-8"))
    assert kinnex_sum["resolved_stage"] == "kinnex_mas8"
    assert kinnex_sum["n_flnc_reads"] == 36  # 12 concatenated reads * 3 segments each!
    assert kinnex_sum["n_tagged_polya"] == 36
    assert kinnex_sum["median_polya_len"] >= 28.0

    # 2. Verify SRA original subreads download -> 2-chunk ccs -> pbmerge -> lima -> isoseq refine summary
    sub_sum = json.loads((res_dir / "audit/isoseq/SMG1i_lr__unit1.preprocess_summary.json").read_text(encoding="utf-8"))
    assert sub_sum["resolved_stage"] == "hifi"
    assert sub_sum["n_flnc_reads"] == 30
    assert sub_sum["n_tagged_polya"] == 30

    # 3. Verify `pt:i:` poly(A) tail tags survived `minimap2 -y` into the aligned genome BAM AND `bam_digest`!
    with pysam.AlignmentFile(str(res_dir / "aligned/long/SMG1i_lr.bam"), "rb") as aln_sf:
        pt_vals = [int(r.get_tag("pt")) for r in aln_sf if not r.is_unmapped and r.has_tag("pt")]
    assert len(pt_vals) == 30 and min(pt_vals) >= 32

    dig_smg_lr = SampleBamDigest.load_npz(res_dir / "cache/bam_digest/SMG1i_lr.digest.npz")
    p3, c3, t3 = dig_smg_lr.end3_by_cs[(chrom, "+")]
    idx_3950 = int(np.searchsorted(p3, 3950))
    assert int(p3[idx_3950]) == 3950
    assert int(c3[idx_3950]) == 30 and int(t3[idx_3950]) == 30  # 100% poly(A)-tag authenticated!

    # 4. Verify novel 3-exon SMG1i isoform TX_NOVEL ([1001..1300] -> [2201..2450] -> [3501..3950]) was assembled into final_cleaned.gtf!
    final_gtf = load_gtf(res_dir / "annotations/final_cleaned.gtf")
    novel_introns = ((1301, 2200), (2451, 3500))
    assert any(tx.introns == novel_introns for tx in final_gtf.genes["G_TARGET"].transcripts)
