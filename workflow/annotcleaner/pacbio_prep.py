#!/usr/bin/env python3
"""Zero-dependency CLI helper for PacBio Iso-Seq & Kinnex preprocessing.

Runs inside the isolated `envs/isoseq.yaml` environment (pure Python stdlib +
`pbindex`, `pbmerge`, `skera`, `lima`, `isoseq`, `samtools`, `curl`, `pigz`).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import statistics
import struct
import subprocess
import sys
import tempfile
from typing import Any
import urllib.request

_BAM_SEQ_NT16 = "=ACMGRSVTWYHKDBN"
_COMP_TABLE = str.maketrans("ACGTacgt", "TGCAtgca")
_SUBREAD_QNAME_RE = re.compile(r"/\d+_\d+$")

_MAS8_ADAPTERS = (
    "AGCTTACTTGTGAAGAT",
    "ACTTGTAAGCTGTCTAT",
    "ACTCTGTCAGGTCCGAT",
    "ACCTCCTCCTCCAGAAT",
    "AACCGGACACACTTAGT",
    "AGAGTCCAATTCGCAGT",
    "AATCAAGGCTTAACGGT",
    "ATGTTGAATCCTAGCGT",
)
_MAS16_EXTRA_ADAPTERS = (
    "AGTGCGTTGCGAATTGT",
    "AATTGCGTAGTTGGCCT",
    "ACACTTGGTCGCAATCT",
    "AGTAAGCCTTCGTGTCT",
    "ACCTAGATCAGAGCCTT",
    "AGGTATGCCGGTTAAGT",
    "AAGTCACCGGCACCTTT",
    "ATGAAGTGGCTCGAGAT",
)


def _revcomp_dna(seq: str) -> str:
    return seq.translate(_COMP_TABLE)[::-1]


_MAS8_MOTIFS = tuple((s, _revcomp_dna(s)) for s in _MAS8_ADAPTERS)
_MAS16_EXTRA_MOTIFS = tuple((s, _revcomp_dna(s)) for s in _MAS16_EXTRA_ADAPTERS)


def inspect_pacbio_ubam(bam_path: str | Path, max_reads: int = 200) -> dict[str, Any]:
    """Inspect BAM magic/header and sample first `max_reads` records to detect PacBio stage."""
    p = Path(bam_path)
    if not p.is_file():
        raise FileNotFoundError(f"BAM file does not exist: {p}")

    with p.open("rb") as raw_fh:
        if raw_fh.read(2) != b"\x1f\x8b":
            raise ValueError(f"File is not a valid BGZF-compressed BAM archive: {p}")

    with gzip.open(p, "rb") as fh:
        if fh.read(4) != b"BAM\x01":
            raise ValueError(f"File does not have BAM\\x01 magic bytes: {p}")
        l_text = struct.unpack("<I", fh.read(4))[0]
        header_text = fh.read(l_text).decode("utf-8", errors="replace")
        n_ref = struct.unpack("<I", fh.read(4))[0]
        if n_ref > 0:
            return {"n_ref": int(n_ref), "stage": "aligned_genome_bam"}

        upper_hdr = header_text.upper()
        if "READTYPE=SUBREAD" in upper_hdr:
            return {"n_ref": 0, "stage": "subreads"}
        for line in header_text.splitlines():
            if line.startswith("@PG"):
                low_pg = line.lower()
                if (
                    "\tid:refine" in low_pg
                    or "isoseq refine" in low_pg
                    or "isoseq3 refine" in low_pg
                    or "cl:refine " in low_pg
                ):
                    return {"n_ref": 0, "stage": "flnc"}

        n_seen = 0
        n_subread_names = 0
        n_mas_concat = 0
        n_mas16_extra = 0
        has_ccs_hdr = "READTYPE=CCS" in upper_hdr

        while n_seen < max_reads:
            bs_b = fh.read(4)
            if len(bs_b) < 4:
                break
            block_size = struct.unpack("<i", bs_b)[0]
            if block_size <= 32:
                break
            blk = fh.read(block_size)
            if len(blk) < block_size:
                break
            l_read_name = blk[8]
            n_cigar_op = struct.unpack_from("<H", blk, 12)[0]
            l_seq = struct.unpack_from("<i", blk, 16)[0]
            qname = blk[32 : 32 + max(0, l_read_name - 1)].decode("ascii", errors="ignore")
            n_seen += 1
            if not has_ccs_hdr and "/ccs" not in qname.lower() and _SUBREAD_QNAME_RE.search(qname):
                n_subread_names += 1

            if l_seq > 0:
                seq_off = 32 + l_read_name + 4 * n_cigar_op
                seq_bytes = blk[seq_off : seq_off + ((l_seq + 1) // 2)]
                chars = []
                for b_val in seq_bytes:
                    chars.append(_BAM_SEQ_NT16[(b_val >> 4) & 0xF])
                    chars.append(_BAM_SEQ_NT16[b_val & 0xF])
                seq = "".join(chars)[:l_seq]
                hits_8 = sum(1 for fwd, rev in _MAS8_MOTIFS if (fwd in seq or rev in seq))
                hits_16 = sum(1 for fwd, rev in _MAS16_EXTRA_MOTIFS if (fwd in seq or rev in seq))
                if (hits_8 + hits_16) >= 2:
                    n_mas_concat += 1
                if hits_16 >= 1:
                    n_mas16_extra += 1

        if n_seen > 0 and not has_ccs_hdr and n_subread_names > 0.5 * n_seen:
            return {"n_ref": 0, "stage": "subreads"}
        if n_seen > 0 and n_mas_concat >= max(1, int(0.10 * n_seen)):
            if n_mas16_extra >= max(1, int(0.05 * n_seen)):
                return {"n_ref": 0, "stage": "kinnex_mas16"}
            return {"n_ref": 0, "stage": "kinnex_mas8"}
        return {"n_ref": 0, "stage": "hifi"}


def _link_or_copy(src: Path, dst: Path) -> None:
    """Prefer zero-copy hardlink (survives Snakemake `temp()` cleanup of upstream cache files), then symlink, then copy."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    resolved = src.resolve()
    try:
        os.link(str(resolved), str(dst))
        return
    except OSError:
        pass
    try:
        os.symlink(str(resolved), str(dst))
    except OSError:
        shutil.copy2(resolved, dst)


def _ensure_pbi(bam_path: Path) -> Path:
    pbi = Path(f"{bam_path}.pbi")
    if not pbi.exists():
        subprocess.run(["pbindex", str(bam_path)], check=True)
    return pbi


def _count_bam_records(bam_path: Path, threads: int = 2) -> int:
    res = subprocess.run(
        ["samtools", "view", "-@", str(max(1, threads)), "-c", str(bam_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    return int(res.stdout.strip() or "0")


def _select_submitted_bam_url(raw_urls: list[str]) -> str:
    bam_urls = [
        u.strip()
        for u in raw_urls
        if u.strip().lower().endswith(".bam")
        and not u.strip().lower().endswith(".pbi")
        and not u.strip().lower().endswith(".bai")
    ]
    if not bam_urls:
        return ""
    for pref in (".subreads.bam", ".hifi_reads.bam", ".ccs.bam", ".flnc.bam"):
        for u in bam_urls:
            if u.lower().endswith(pref):
                return u
    return bam_urls[0]


def _normalize_download_url(raw_url: str) -> str:
    u = raw_url.strip()
    if u.startswith(("http://", "https://", "file://", "s3://", "gs://", "ftp://")):
        return u
    if u.startswith("ftp.sra.ebi.ac.uk/"):
        return "https://" + u
    return "https://" + u


def cmd_fetch_sra_bam(args: argparse.Namespace) -> int:
    acc = args.accession.strip()
    out_p = Path(args.output)
    out_p.parent.mkdir(parents=True, exist_ok=True)

    ena_template = os.environ.get(
        "ANNOTCLEANER_ENA_FILEREPORT_URL",
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={accession}&result=read_run&fields=run_accession,submitted_ftp,submitted_bytes&format=tsv",
    )
    ena_url = ena_template.format(accession=acc)
    chosen_url = ""

    try:
        with urllib.request.urlopen(ena_url, timeout=30) as resp:
            text = resp.read().decode("utf-8", errors="replace").strip()
        if text:
            reader = csv.DictReader(text.splitlines(), delimiter="\t")
            for row in reader:
                sub_ftp = (row.get("submitted_ftp") or "").strip()
                if sub_ftp:
                    cand = _select_submitted_bam_url(sub_ftp.split(";"))
                    if cand:
                        chosen_url = _normalize_download_url(cand)
                        break
    except Exception as exc:
        print(f"[fetch-sra-bam] ENA filereport lookup notice for {acc}: {exc}", file=sys.stderr)

    if not chosen_url and shutil.which("srapath"):
        sr = subprocess.run(
            ["srapath", "--orig", acc], capture_output=True, text=True
        )
        if sr.returncode == 0 and sr.stdout.strip():
            lines = [ln.strip() for ln in sr.stdout.splitlines() if ln.strip()]
            cand = _select_submitted_bam_url(lines) or (lines[0] if lines else "")
            if cand:
                chosen_url = cand

    if not chosen_url:
        raise RuntimeError(
            f"Could not locate a public original submitted PacBio BAM (.bam) for accession '{acc}' on EBI ENA "
            "or NCBI srapath. If NCBI restricts this accession's original BAM to AWS/GCP Requester-Pays storage, "
            "download it locally first (e.g. `aws s3 cp --request-payer requester ...`) and pass its path in "
            "column `pacbio_bam` of samples.tsv."
        )

    if chosen_url.startswith(("s3://", "gs://")) or ".s3.amazonaws.com" in chosen_url:
        raise RuntimeError(
            f"Original PacBio BAM for '{acc}' resides in cloud object storage ({chosen_url}), which typically "
            "requires AWS/GCP Requester-Pays credentials. Stage it locally first "
            f"(e.g. `aws s3 cp --request-payer requester {chosen_url} {acc}.bam`) and point column `pacbio_bam` "
            "in samples.tsv to that local file."
        )

    tmp_out = out_p.with_suffix(".bam.part")
    print(f"[fetch-sra-bam] Downloading {chosen_url} -> {out_p}", file=sys.stderr)
    if chosen_url.startswith("file://"):
        src_local = Path(urllib.request.url2pathname(chosen_url[7:]))
        shutil.copy2(src_local, tmp_out)
    elif shutil.which("curl"):
        subprocess.run(
            ["curl", "-fL", "--retry", "3", "--retry-delay", "5", "-o", str(tmp_out), chosen_url],
            check=True,
        )
    else:
        with urllib.request.urlopen(chosen_url, timeout=120) as resp, tmp_out.open("wb") as dst:
            shutil.copyfileobj(resp, dst)

    info = inspect_pacbio_ubam(tmp_out, max_reads=20)
    if info["n_ref"] > 0:
        tmp_out.unlink(missing_ok=True)
        raise RuntimeError(
            f"Downloaded BAM for '{acc}' from {chosen_url} is an aligned genome BAM ({info['n_ref']} @SQ contigs) "
            "rather than an unaligned PacBio subreads/HiFi BAM."
        )
    tmp_out.replace(out_p)
    return 0


def cmd_stage_pbindex(args: argparse.Namespace) -> int:
    src = Path(args.input_bam)
    dst = Path(args.output_bam)
    info = inspect_pacbio_ubam(src, max_reads=10)
    if info["n_ref"] > 0:
        raise RuntimeError(
            f"Input '{src}' is an aligned genome BAM ({info['n_ref']} @SQ contigs); "
            "move pre-aligned genome BAMs to column 'bam' in samples.tsv."
        )
    _link_or_copy(src, dst)
    src_pbi = Path(f"{src}.pbi")
    dst_pbi = Path(f"{dst}.pbi")
    if src_pbi.is_file():
        _link_or_copy(src_pbi, dst_pbi)
    else:
        _ensure_pbi(dst)
    return 0


def _load_flnc_polya_map(report_csv: Path) -> tuple[dict[str, int], list[int]]:
    polya_by_id: dict[str, int] = {}
    lengths: list[int] = []
    if not report_csv.is_file():
        return polya_by_id, lengths
    with report_csv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            rid = (row.get("id") or "").strip()
            raw_len = (row.get("polyAlen") or "").strip()
            if not rid or not raw_len:
                continue
            try:
                plen = int(round(float(raw_len)))
            except ValueError:
                continue
            if plen >= 0:
                polya_by_id[rid] = plen
                lengths.append(plen)
    return polya_by_id, lengths


def _export_ubam_to_tagged_fastq_gz(
    ubam_path: Path,
    out_fastq_gz: Path,
    polya_by_id: dict[str, int],
    threads: int,
) -> int:
    out_fastq_gz.parent.mkdir(parents=True, exist_ok=True)
    tmp_fq = out_fastq_gz.with_suffix(".fastq.gz.part")

    sam_proc = subprocess.Popen(
        ["samtools", "fastq", "-@", str(max(1, min(4, threads))), "-n", str(ubam_path)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
    )
    assert sam_proc.stdout is not None

    use_pigz = shutil.which("pigz") is not None
    n_records = 0

    if use_pigz:
        with tmp_fq.open("wb") as raw_out:
            pigz_proc = subprocess.Popen(
                ["pigz", "-p", str(max(1, threads)), "-c"],
                stdin=subprocess.PIPE,
                stdout=raw_out,
                text=True,
                encoding="utf-8",
            )
            assert pigz_proc.stdin is not None
            for line_idx, line in enumerate(sam_proc.stdout):
                if line_idx % 4 == 0:
                    n_records += 1
                    qname = line[1:].strip().split()[0] if line.startswith("@") else line.strip()
                    plen = polya_by_id.get(qname)
                    if plen is not None and plen > 0:
                        pigz_proc.stdin.write(f"@{qname}\tpt:i:{plen}\n")
                    else:
                        pigz_proc.stdin.write(f"@{qname}\n")
                else:
                    pigz_proc.stdin.write(line)
            pigz_proc.stdin.close()
            pigz_rc = pigz_proc.wait()
            if pigz_rc != 0:
                raise RuntimeError(f"pigz failed with exit code {pigz_rc}")
    else:
        with gzip.open(tmp_fq, "wt", encoding="utf-8") as gz_out:
            for line_idx, line in enumerate(sam_proc.stdout):
                if line_idx % 4 == 0:
                    n_records += 1
                    qname = line[1:].strip().split()[0] if line.startswith("@") else line.strip()
                    plen = polya_by_id.get(qname)
                    if plen is not None and plen > 0:
                        gz_out.write(f"@{qname}\tpt:i:{plen}\n")
                    else:
                        gz_out.write(f"@{qname}\n")
                else:
                    gz_out.write(line)

    sam_stderr = sam_proc.stderr.read() if sam_proc.stderr is not None else ""
    sam_rc = sam_proc.wait()
    if sam_rc != 0:
        tmp_fq.unlink(missing_ok=True)
        raise RuntimeError(f"samtools fastq failed (exit {sam_rc}): {sam_stderr}")

    tmp_fq.replace(out_fastq_gz)
    return n_records


def cmd_run_refine(args: argparse.Namespace) -> int:
    in_bam = Path(args.input_bam)
    out_fq = Path(args.out_fastq_gz)
    out_summary = Path(args.out_summary_json)
    threads = max(1, int(args.threads))

    inspected = inspect_pacbio_ubam(in_bam, max_reads=200)
    if inspected["n_ref"] > 0:
        raise RuntimeError(
            f"Input '{in_bam}' is an aligned genome BAM ({inspected['n_ref']} @SQ contigs); "
            "move pre-aligned genome BAMs to column 'bam' in samples.tsv."
        )

    req_stage = args.stage.strip().lower()
    stage = inspected["stage"] if req_stage in {"", "auto"} else req_stage
    if stage == "subreads":
        raise RuntimeError(
            f"Input '{in_bam}' was detected as raw uncollapsed subreads, which must run through `ccs` first. "
            "Set `pacbio_stage: subreads` (or leave `pacbio_stage: auto` on an existing local subreads.bam)."
        )

    if stage == "flnc":
        # Already refined FLNC BAM -> check for adjacent .report.csv if present and export directly
        side_rep = in_bam.with_suffix(".report.csv")
        polya_map, plen_list = _load_flnc_polya_map(side_rep)
        n_flnc = _export_ubam_to_tagged_fastq_gz(in_bam, out_fq, polya_map, threads)
        if n_flnc == 0:
            raise RuntimeError(f"Input FLNC BAM '{in_bam}' contained 0 reads.")
        out_summary.parent.mkdir(parents=True, exist_ok=True)
        out_summary.write_text(
            json.dumps(
                {
                    "resolved_stage": "flnc",
                    "n_fl_reads": n_flnc,
                    "n_flnc_reads": n_flnc,
                    "retention_fraction": 1.0,
                    "n_tagged_polya": len(polya_map),
                    "median_polya_len": float(statistics.median(plen_list)) if plen_list else None,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        return 0

    primers_fa = Path(args.primers_fasta)
    if not primers_fa.is_file():
        raise FileNotFoundError(f"Iso-Seq primers FASTA not found: {primers_fa}")

    skera_extra = shlex.split(args.skera_args or "")
    lima_extra = shlex.split(args.lima_args or "")
    refine_extra = shlex.split(args.refine_args or "")

    with tempfile.TemporaryDirectory(prefix="annotcleaner_isoseq_") as td:
        tmp = Path(td)
        staged_in = tmp / "input.bam"
        _link_or_copy(in_bam, staged_in)
        in_pbi = Path(f"{in_bam}.pbi")
        if in_pbi.is_file():
            _link_or_copy(in_pbi, Path(f"{staged_in}.pbi"))
        else:
            _ensure_pbi(staged_in)

        work_bam = staged_in
        kinnex_adapter_used = None

        if stage in {"kinnex_mas8", "kinnex_mas16"}:
            if args.custom_kinnex_fasta:
                mas_fa = Path(args.custom_kinnex_fasta)
            elif stage == "kinnex_mas16":
                mas_fa = Path(args.mas16_fasta)
            else:
                mas_fa = Path(args.mas8_fasta)
            if not mas_fa.is_file():
                raise FileNotFoundError(f"Kinnex MAS adapters FASTA not found: {mas_fa}")
            kinnex_adapter_used = str(mas_fa)
            seg_bam = tmp / "segmented.bam"
            cmd_skera = [
                "skera",
                "split",
                "-j",
                str(threads),
                *skera_extra,
                str(work_bam),
                str(mas_fa),
                str(seg_bam),
            ]
            print(f"[isoseq-preprocess] Running: {' '.join(cmd_skera)}", file=sys.stderr)
            subprocess.run(cmd_skera, check=True)
            _ensure_pbi(seg_bam)
            work_bam = seg_bam

        fl_target = tmp / "fl.bam"
        cmd_lima = [
            "lima",
            "-j",
            str(threads),
            *lima_extra,
            str(work_bam),
            str(primers_fa),
            str(fl_target),
        ]
        print(f"[isoseq-preprocess] Running: {' '.join(cmd_lima)}", file=sys.stderr)
        subprocess.run(cmd_lima, check=True)

        fl_bams = sorted(
            p
            for p in tmp.glob("fl.*.bam")
            if not p.name.endswith(".pbi")
            and not p.name.endswith(".unbarcoded.bam")
            and not p.name.endswith(".removed.bam")
        )
        if not fl_bams and fl_target.is_file():
            fl_bams = [fl_target]

        lima_summary_p = tmp / "fl.lima.summary"
        lima_summary_txt = (
            lima_summary_p.read_text(encoding="utf-8", errors="replace")
            if lima_summary_p.is_file()
            else ""
        )

        n_fl = sum(_count_bam_records(b, threads=threads) for b in fl_bams)
        if not fl_bams or n_fl == 0:
            raise RuntimeError(
                f"`lima` detected 0 full-length primer-flanked reads in '{in_bam}' using primers '{primers_fa}'.\n"
                "Check `modules.isoseq_preprocess.primers_fasta` (or verify whether the input is already primer-trimmed FLNC, "
                f"in which case set `pacbio_stage: flnc`).\nlima summary:\n{lima_summary_txt}"
            )

        if len(fl_bams) == 1:
            merged_fl = fl_bams[0]
            _ensure_pbi(merged_fl)
        else:
            merged_fl = tmp / "merged_fl.bam"
            subprocess.run(
                ["pbmerge", "-o", str(merged_fl), *(str(b) for b in fl_bams)],
                check=True,
            )
            _ensure_pbi(merged_fl)

        flnc_bam = tmp / "flnc.bam"
        cmd_refine = [
            "isoseq",
            "refine",
            "-j",
            str(threads),
            *refine_extra,
            str(merged_fl),
            str(primers_fa),
            str(flnc_bam),
        ]
        print(f"[isoseq-preprocess] Running: {' '.join(cmd_refine)}", file=sys.stderr)
        subprocess.run(cmd_refine, check=True)

        report_csv = tmp / "flnc.report.csv"
        polya_map, plen_list = _load_flnc_polya_map(report_csv)
        n_flnc = _export_ubam_to_tagged_fastq_gz(flnc_bam, out_fq, polya_map, threads)

        retention = float(n_flnc) / float(max(1, n_fl))
        if n_flnc == 0:
            raise RuntimeError(
                f"`isoseq refine` retained 0 of {n_fl} full-length `lima` reads for '{in_bam}'. "
                "If this library is non-polyadenylated, set `modules.isoseq_preprocess.require_polya: false`; "
                "if using a custom `primers_fasta`, verify `_5p` and `_3p` primer orientation."
            )
        if n_fl >= 20 and retention < 0.05:
            print(
                f"WARNING: Low FLNC retention ({n_flnc}/{n_fl} = {retention:.1%}) in `isoseq refine` for '{in_bam}'. "
                "Verify poly(A) capture and primer `_5p`/`_3p` orientation.",
                file=sys.stderr,
            )

        out_summary.parent.mkdir(parents=True, exist_ok=True)
        out_summary.write_text(
            json.dumps(
                {
                    "resolved_stage": stage,
                    "primers_fasta": str(primers_fa),
                    "kinnex_adapters_fasta": kinnex_adapter_used,
                    "lima_output_bams": [b.name for b in fl_bams],
                    "n_fl_reads": n_fl,
                    "n_flnc_reads": n_flnc,
                    "retention_fraction": round(retention, 6),
                    "n_tagged_polya": len(polya_map),
                    "median_polya_len": float(statistics.median(plen_list)) if plen_list else None,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="pacbio_prep.py")
    sub = p.add_subparsers(dest="subcommand", required=True)

    p_f = sub.add_parser("fetch-sra-bam")
    p_f.add_argument("--accession", required=True)
    p_f.add_argument("--output", required=True)

    p_s = sub.add_parser("stage-pbindex")
    p_s.add_argument("--input-bam", required=True)
    p_s.add_argument("--output-bam", required=True)

    p_r = sub.add_parser("run-refine")
    p_r.add_argument("--input-bam", required=True)
    p_r.add_argument("--stage", default="auto")
    p_r.add_argument("--primers-fasta", required=True)
    p_r.add_argument("--mas8-fasta", required=True)
    p_r.add_argument("--mas16-fasta", required=True)
    p_r.add_argument("--custom-kinnex-fasta", default="")
    p_r.add_argument("--skera-args", default="")
    p_r.add_argument("--lima-args", default="--isoseq --peek-guess")
    p_r.add_argument("--refine-args", default="--require-polya --min-polya-length 20")
    p_r.add_argument("--out-fastq-gz", required=True)
    p_r.add_argument("--out-summary-json", required=True)
    p_r.add_argument("-t", "--threads", type=int, default=8)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    dispatch = {
        "fetch-sra-bam": cmd_fetch_sra_bam,
        "stage-pbindex": cmd_stage_pbindex,
        "run-refine": cmd_run_refine,
    }
    return dispatch[args.subcommand](args)


if __name__ == "__main__":
    raise SystemExit(main())
