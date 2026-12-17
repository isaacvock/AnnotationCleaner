from __future__ import annotations

import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import pysam
import pytest
import yaml

from annotcleaner.bam_digest import SampleBamDigest
from annotcleaner.cds_restore import call_transcriptome_cds
from annotcleaner.gtf_graph import GeneLocus, TranscriptModel, TranscriptomeGTF, load_gtf
from annotcleaner.merge_engine import merge_sample_assemblies
from annotcleaner.structural_qc import classify_transcriptome_structure, is_novel_rts_intron
import pyfaidx

REPO_ROOT = Path(__file__).resolve().parents[1]
_TESTS_DIR = Path(__file__).resolve().parent
if str(_TESTS_DIR) not in sys.path:
    sys.path.insert(0, str(_TESTS_DIR))

_CODONS = [
    "GCT",
    "GCC",
    "CGT",
    "AAC",
    "GAC",
    "TGC",
    "CAG",
    "GAA",
    "GGT",
    "CAT",
    "ATC",
    "CTG",
    "AAG",
    "TTC",
]


def _build_tool_env(extra_bin_dirs: Sequence[Path] = ()) -> Tuple[Dict[str, str], Dict[str, Optional[str]]]:
    from typing import Sequence  # local typing guard

    env = os.environ.copy()
    extra_bins = [
        *[str(p) for p in extra_bin_dirs],
        str(Path(sys.executable).resolve().parent),
        "/home/isaac/.cache/annotcleaner_test_envs/orfanage/bin",
        "/home/isaac/.cache/annotcleaner_test_envs/minimap2/bin",
        "/home/isaac/.cache/annotcleaner_test_envs/stringtie/bin",
        "/home/isaac/miniforge3/envs/snakeverse-dev/bin",
    ]
    existing = [p for p in extra_bins if Path(p).is_dir()]
    env["PATH"] = ":".join(existing + [env.get("PATH", "")])
    env["FASTJCC_ROOT"] = str((REPO_ROOT.parent / "fastJCC").resolve())

    bins = {
        name: shutil.which(name, path=env["PATH"])
        for name in ("snakemake", "salmon", "stringtie", "samtools", "orfanage")
    }
    return env, bins


def test_native_4tier_cds_caller_and_live_orfanage_and_td2_engines(tmp_path: Path):
    """Verify Tiers 1-4 of native CDS caller plus live ORFanage binary and TD2 integration."""
    rng = np.random.default_rng(77)
    # Build random non-coding background sequence devoid of long structured ORFs
    seq = list(np.array(list("ACGT"))[rng.integers(0, 4, size=12000)])

    def put(pos_1b: int, s: str) -> None:
        seq[pos_1b - 1 : pos_1b - 1 + len(s)] = list(s)

    # 1. Coding reference gene G_CODE:
    #    Exon 1 [201..320] (ATG at 221 -> 221..320 = 100 nt, rem = 1 -> Exon 2 starts at codon_off = 1),
    #    Exon 2 [701..880] (180 nt),
    #    Exon 3 [1201..1450] (119 nt coding 1201..1319 + TAA at 1320..1322; total CDS = 399 nt).
    orf_ref = "ATG" + "".join(_CODONS[i % len(_CODONS)] for i in range(132)) + "TAA"
    put(221, orf_ref[:100])
    put(701, orf_ref[100:280])
    put(1201, orf_ref[280:402])

    # Alternative 5' first exon [451..570] (skips canonical Exon 1 ATG!):
    # Place Kozak + ATG at 471 -> 471..570 = 100 nt (100 % 3 == 1 -> locks directly into Exon 2's reading frame!).
    put(465, "GCCACC" + "ATG" + "".join(_CODONS[(i + 5) % len(_CODONS)] for i in range(32)) + "G")

    # NMD poison-exon variant: canonical Exon 1 [201..320] -> Poison Exon [591..650] with in-frame TGA at 605 -> Exon 2 -> Exon 3
    # 100 nt in Exon 1 (rem=1 -> 2 bases needed to finish codon at 591..592, next codon at 593 + 4*3 = 605)
    put(591, "GC" + "".join(_CODONS[:15]))
    put(629, "TGA")  # Premature stop >50 nt upstream of EJC between Exon 2 and Exon 3 -> NMD!

    # 2. Novel coding locus MSTRG.10 [3001..4100] with 220-codon (660 nt) structured coding ORF
    nov_orf = "GCCACC" + "ATG" + "".join(_CODONS[(i * 3) % len(_CODONS)] for i in range(219)) + "TAG"
    put(3080, nov_orf)

    # 3. Non-coding negative control MSTRG.11 [5001..5800]: stamp stops every 30 nt across all 3 frames
    for p in range(5010, 5780, 30):
        put(p, "TAATAGTGA")

    # 4. Known reference lncRNA G_LNCRNA [7001..8000] (even with an embedded ORF, reference non-coding status MUST be respected!)
    put(7100, nov_orf)

    fa_p = tmp_path / "genome.fa"
    fa_p.write_text(">chr1\n" + "".join(seq) + "\n", encoding="utf-8")

    ref_coding = TranscriptModel(
        transcript_id="ENST_REF",
        gene_id="G_CODE",
        chrom="chr1",
        strand="+",
        exons=((201, 320), (701, 880), (1201, 1450)),
        gene_name="COD1",
        gene_biotype="protein_coding",
        transcript_biotype="protein_coding",
        cds_genomic_range=(221, 1319),
        cds_initial_phase=0,
    )
    ref_lnc = TranscriptModel(
        transcript_id="ENST_LNC",
        gene_id="G_LNCRNA",
        chrom="chr1",
        strand="+",
        exons=((7001, 8000),),
        gene_name="MALAT_LIKE",
        gene_biotype="lncRNA",
        transcript_biotype="lncRNA",
        cds_genomic_range=None,
    )
    guide = TranscriptomeGTF(
        genes={
            "G_CODE": GeneLocus("G_CODE", "chr1", "+", [ref_coding], "COD1", "protein_coding"),
            "G_LNCRNA": GeneLocus("G_LNCRNA", "chr1", "+", [ref_lnc], "MALAT_LIKE", "lncRNA"),
        },
        chrom_order=["chr1"],
    )

    def _make_query() -> TranscriptomeGTF:
        t1_exact = TranscriptModel(
            "G_CODE.exact_utr",
            "G_CODE",
            "chr1",
            "+",
            ((180, 320), (701, 880), (1201, 1550)),
            extra_attrs={"cleaner_origin": "stringtie_novel"},
        )
        t2_nmd = TranscriptModel(
            "G_CODE.poison_nmd",
            "G_CODE",
            "chr1",
            "+",
            ((201, 320), (591, 650), (701, 880), (1201, 1450)),
            extra_attrs={"cleaner_origin": "stringtie_novel"},
        )
        t3_alt5 = TranscriptModel(
            "G_CODE.alt_promoter",
            "G_CODE",
            "chr1",
            "+",
            ((451, 570), (701, 880), (1201, 1450)),
            extra_attrs={"cleaner_origin": "stringtie_novel"},
        )
        t4_novel_cod = TranscriptModel(
            "MSTRG.10.1",
            "MSTRG.10",
            "chr1",
            "+",
            ((3001, 4100),),
            extra_attrs={"cleaner_origin": "stringtie_novel_set"},
        )
        t4_novel_nc = TranscriptModel(
            "MSTRG.11.1",
            "MSTRG.11",
            "chr1",
            "+",
            ((5001, 5800),),
            extra_attrs={"cleaner_origin": "stringtie_novel_set"},
        )
        t_lnc_guide = TranscriptModel(
            "ENST_LNC",
            "G_LNCRNA",
            "chr1",
            "+",
            ((7001, 8000),),
            gene_biotype="lncRNA",
            transcript_biotype="lncRNA",
            extra_attrs={"cleaner_origin": "guide"},
        )
        return TranscriptomeGTF(
            genes={
                "G_CODE": GeneLocus("G_CODE", "chr1", "+", [t1_exact, t2_nmd, t3_alt5]),
                "MSTRG.10": GeneLocus("MSTRG.10", "chr1", "+", [t4_novel_cod]),
                "MSTRG.11": GeneLocus("MSTRG.11", "chr1", "+", [t4_novel_nc]),
                "G_LNCRNA": GeneLocus("G_LNCRNA", "chr1", "+", [t_lnc_guide], "MALAT_LIKE", "lncRNA"),
            },
            chrom_order=["chr1"],
        )

    # --- A. Native 4-Tier Engine ---
    nat_gtf, nat_df = call_transcriptome_cds(_make_query(), guide_gtf=guide, fasta_path=fa_p, engine="native")
    nat_map = nat_gtf.transcript_map()

    # Tier 1: Exact intron-chain match
    assert nat_map["G_CODE.exact_utr"].cds_genomic_range == (221, 1319)
    assert nat_map["G_CODE.exact_utr"].extra_attrs["cds_origin"].startswith("exact_chain:ENST_REF")

    # Tier 2: Canonical ATG projection + 50-nt EJC NMD classification
    assert nat_map["G_CODE.poison_nmd"].cds_genomic_range == (221, 628)
    assert nat_map["G_CODE.poison_nmd"].transcript_biotype == "nonsense_mediated_decay"
    assert nat_map["G_CODE.poison_nmd"].extra_attrs["cds_origin"].startswith("projected_atg:ENST_REF")

    # Tier 3: Shared-exon reading-frame projection across skipped canonical ATG!
    assert nat_map["G_CODE.alt_promoter"].cds_genomic_range == (471, 1319)
    assert nat_map["G_CODE.alt_promoter"].cds_length == 399
    assert nat_map["G_CODE.alt_promoter"].extra_attrs["cds_origin"].startswith("frame_projected:ENST_REF")

    # Tier 4: Ab initio coding ORF discovery on novel MSTRG.10 vs rejection on MSTRG.11 & protection of G_LNCRNA
    assert nat_map["MSTRG.10.1"].cds_genomic_range == (3086, 3745)
    assert nat_map["MSTRG.10.1"].cds_length == 660
    assert nat_map["MSTRG.10.1"].extra_attrs["cds_origin"].startswith("ab_initio_native:")
    assert nat_map["MSTRG.11.1"].cds_genomic_range is None
    assert nat_map["ENST_LNC"].cds_genomic_range is None

    # --- B. Optional External `orfanage` and `orfanage_then_td2` Engines ---
    # Create lightweight deterministic mock TD2 binaries verifying TD2's exact CWD `.TD2.pep` contract
    mock_bin = tmp_path / "mock_td2_bin"
    mock_bin.mkdir(parents=True, exist_ok=True)
    lo_script = mock_bin / "TD2.LongOrfs"
    lo_script.write_text(
        "#!/usr/bin/env python3\n"
        "import argparse, os\n"
        "from pathlib import Path\n"
        "p = argparse.ArgumentParser()\n"
        "p.add_argument('-t'); p.add_argument('-O'); p.add_argument('-S', action='store_true')\n"
        "p.add_argument('-m', type=int, default=90); p.add_argument('-M', type=int, default=50); p.add_argument('-@', type=int, default=1)\n"
        "a = p.parse_args()\n"
        "od = Path(a.O); od.mkdir(parents=True, exist_ok=True)\n"
        "seqs = {}\n"
        "cur = None\n"
        "for line in Path(a.t).read_text().splitlines():\n"
        "    if line.startswith('>'): cur = line[1:].split()[0]; seqs[cur] = ''\n"
        "    elif cur: seqs[cur] += line.strip()\n"
        "out = []\n"
        "for tid, s in seqs.items():\n"
        "    idx = s.find('ATG')\n"
        "    while idx >= 0:\n"
        "        for j in range(idx + 3, len(s) - 2, 3):\n"
        "            if s[j:j+3] in ('TAA','TAG','TGA'):\n"
        "                if (j + 3 - idx) // 3 >= a.m:\n"
        "                    out.append(f'>{tid}.p1 type:complete len:{(j+3-idx)//3} {tid}:{idx+1}-{j+3}(+)\\n' + 'M'*((j-idx)//3) + '*\\n')\n"
        "                break\n"
        "        idx = s.find('ATG', idx + 1)\n"
        "(od / 'longest_orfs.pep').write_text(''.join(out))\n",
        encoding="utf-8",
    )
    pr_script = mock_bin / "TD2.Predict"
    pr_script.write_text(
        "#!/usr/bin/env python3\n"
        "import argparse\n"
        "from pathlib import Path\n"
        "p = argparse.ArgumentParser()\n"
        "p.add_argument('-t'); p.add_argument('-O'); p.add_argument('-P', type=float, default=0.5)\n"
        "p.add_argument('--complete-orfs-only', action='store_true')\n"
        "a = p.parse_args()\n"
        "src = Path(a.O) / 'longest_orfs.pep'\n"
        "lines = []\n"
        "for ln in src.read_text().splitlines(True):\n"
        "    if ln.startswith('>'):\n"
        "        toks = ln.strip().split(' ')\n"
        "        ln = f'{toks[0]} ORF {toks[1]} (+),psauron_score=0.942 {toks[2]} {toks[3]}\\n'\n"
        "    lines.append(ln)\n"
        "# Mimic TD2.Predict writing to CWD (NOT -O)!\n"
        "(Path.cwd() / (Path(a.t).name + '.TD2.pep')).write_text(''.join(lines))\n",
        encoding="utf-8",
    )
    for sc in (lo_script, pr_script):
        sc.chmod(sc.stat().st_mode | stat.S_IEXEC)

    _, bins = _build_tool_env([mock_bin])
    if bins["orfanage"]:
        comb_gtf, _ = call_transcriptome_cds(
            _make_query(),
            guide_gtf=guide,
            fasta_path=fa_p,
            engine="orfanage_then_td2",
            run_external_subprocesses=True,
            orfanage_opts={"binary": bins["orfanage"]},
            td2_opts={
                "longorfs_binary": str(lo_script),
                "predict_binary": str(pr_script),
                "min_aa_len": 150,
            },
        )
        cmap = comb_gtf.transcript_map()
        # ORFanage finds identical 399-nt shared-frame CDS on G_CODE.alt_promoter, and TD2 finds 660-nt CDS on MSTRG.10.1!
        assert cmap["G_CODE.alt_promoter"].cds_genomic_range == (471, 1319)
        assert cmap["G_CODE.alt_promoter"].extra_attrs["cds_origin"] == "orfanage"
        assert cmap["MSTRG.10.1"].cds_genomic_range == (3086, 3745)
        assert cmap["MSTRG.10.1"].extra_attrs["cds_origin"].startswith("td2:complete:psauron=")
        assert cmap["MSTRG.11.1"].cds_genomic_range is None
        assert cmap["ENST_LNC"].cds_genomic_range is None


def test_sqanti3_all_9_categories_strand_scope_and_splice_artifact_rescue(tmp_path: Path):
    """Verify all 9 SQANTI3 structural categories, strand-scoped splice matching, bug-fixed RTS/bite/micro-intron filters, and catalog rescue."""
    rng = np.random.default_rng(101)
    seq = list(np.array(list("ACGT"))[rng.integers(0, 4, size=30000)])

    def put(pos_1b: int, s: str) -> None:
        seq[pos_1b - 1 : pos_1b - 1 + len(s)] = list(s)

    def canon_intron(js1: int, je1: int, strand: str = "+") -> None:
        if strand == "+":
            put(js1, "GT")
            put(je1 - 1, "AG")
        else:
            put(js1, "CT")
            put(je1 - 1, "AC")

    # Reference Gene 1 (+): 4 exons [1001..1200], [2001..2200], [3001..3200], [4001..4400]
    # and alt isoform skipping exon 2: [1001..1200], [3001..3200], [4001..4400]
    # Plus Deliberately stamp a 10-bp direct repeat acrossKNOWN reference intron 1201..2000 to verify NO false RTS on known introns!
    canon_intron(1201, 2000, "+")
    put(1203, "ACGTGCAT")
    put(2001, "ACGTGCAT")
    canon_intron(2201, 3000, "+")
    canon_intron(3201, 4000, "+")
    canon_intron(1201, 3000, "+")
    canon_intron(2201, 4000, "+")
    put(4376, "AATAAA")

    # Reference Gene 2 (+): [6001..6200], [7001..7300] (separate gene downstream of Gene 1)
    canon_intron(6201, 7000, "+")

    # Opposite-strand Reference Gene 3 (-): [10001..10200], [11001..11200]
    canon_intron(10201, 11000, "-")

    # Novel intergenic & genic_intron & antisense introns
    canon_intron(1501, 1700, "+")  # inside Gene 1's intron 1201..2000 -> genic_intron!
    canon_intron(2501, 3000, "+")  # novel donor 2501 -> NNC!
    canon_intron(10201, 11000, "+")  # '+' transcript reusing '-' coordinates -> must be antisense (NOT NIC!)
    canon_intron(15201, 16000, "+")  # intergenic

    # Catalog-only Gene 4 (+, absent from minimal guide): [20001..2200], [21001..21200], [22001..22400]
    canon_intron(20201, 21000, "+")
    canon_intron(21201, 22000, "+")
    orf_cat = "ATG" + "".join(_CODONS[i % len(_CODONS)] for i in range(110)) + "TAA"
    put(20051, orf_cat[:150])
    put(21001, orf_cat[150:336])

    # Novel RT-switching artifact intron inside Gene 1: [1151..4050] with exact 9-bp direct repeat at boundary!
    put(1151, "GTAC")  # even if GT..AG or non-canonical, boundary repeat triggers RTS!
    put(1151, "CGATAGCTA")
    put(4051, "CGATAGCTA")

    fa_p = tmp_path / "genome.fa"
    fa_p.write_text(">chr1\n" + "".join(seq) + "\n", encoding="utf-8")

    ref_g1_t1 = TranscriptModel("REF1_A", "G1", "chr1", "+", ((1001, 1200), (2001, 2200), (3001, 3200), (4001, 4400)))
    ref_g1_t2 = TranscriptModel("REF1_B", "G1", "chr1", "+", ((1001, 1200), (3001, 3200), (4001, 4400)))
    ref_g2_t1 = TranscriptModel("REF2_A", "G2", "chr1", "+", ((6001, 6200), (7001, 7300)))
    ref_g3_neg = TranscriptModel("REF3_NEG", "G3", "chr1", "-", ((10001, 10200), (11001, 11200)))

    guide = TranscriptomeGTF(
        genes={
            "G1": GeneLocus("G1", "chr1", "+", [ref_g1_t1, ref_g1_t2]),
            "G2": GeneLocus("G2", "chr1", "+", [ref_g2_t1]),
            "G3": GeneLocus("G3", "chr1", "-", [ref_g3_neg]),
        },
        chrom_order=["chr1"],
    )

    # 1. Verify known reference intron with direct repeat is NEVER flagged as RTS!
    with pyfaidx.Fasta(str(fa_p), as_raw=True, sequence_always_upper=True) as fa_obj:
        assert not is_novel_rts_intron(fa_obj, "chr1", "+", 1201, 2000, is_known_intron=True)
        assert is_novel_rts_intron(fa_obj, "chr1", "+", 1151, 4050, is_known_intron=False)

    # 2. Construct query transcriptome spanning all 9 SQANTI3 categories
    queries = [
        TranscriptModel("Q_FSM", "QG1", "chr1", "+", ((1001, 1200), (2001, 2200), (3001, 3200), (4001, 4420))),
        TranscriptModel("Q_ISM", "QG1", "chr1", "+", ((2010, 2200), (3001, 3200), (4001, 4400))),
        TranscriptModel("Q_NIC", "QG1", "chr1", "+", ((1001, 1200), (2001, 2200), (4001, 4400))),
        TranscriptModel("Q_NNC", "QG1", "chr1", "+", ((1001, 1200), (2001, 2500), (3001, 3200), (4001, 4400))),
        TranscriptModel("Q_GENIC", "QG1", "chr1", "+", ((1050, 1350),)),
        TranscriptModel("Q_FUSION", "QGF", "chr1", "+", ((1001, 1200), (4001, 4400), (7001, 7300))),
        TranscriptModel("Q_GENIC_INTRON", "QGI", "chr1", "+", ((1401, 1500), (1701, 1850))),
        TranscriptModel("Q_ANTISENSE", "QAS", "chr1", "+", ((10001, 10200), (11001, 11200))),
        TranscriptModel("Q_INTERGENIC", "QIG", "chr1", "+", ((15001, 15200), (16001, 16300))),
    ]
    q_gtf = TranscriptomeGTF(
        genes={t.transcript_id: GeneLocus(t.transcript_id, t.chrom, t.strand, [t]) for t in queries},
        chrom_order=["chr1"],
    )
    sq_df = classify_transcriptome_structure(q_gtf, guide_gtf=guide, fasta_path=fa_p)
    cat_by_id = dict(zip(sq_df["isoform"], sq_df["structural_category"]))
    sub_by_id = dict(zip(sq_df["isoform"], sq_df["subcategory"]))

    assert cat_by_id["Q_FSM"] == "full-splice_match"
    assert sub_by_id["Q_FSM"] == "reference_match"
    assert dict(zip(sq_df["isoform"], sq_df["rts_novel_junction"]))["Q_FSM"] is False
    assert cat_by_id["Q_ISM"] == "incomplete-splice_match"
    assert sub_by_id["Q_ISM"] == "3prime_fragment"
    assert cat_by_id["Q_NIC"] == "novel_in_catalog"
    assert sub_by_id["Q_NIC"] == "combination_of_known_splicesites"
    assert cat_by_id["Q_NNC"] == "novel_not_in_catalog"
    assert sub_by_id["Q_NNC"] == "at_least_one_novel_splicesite"
    assert cat_by_id["Q_GENIC"] == "genic"
    assert cat_by_id["Q_FUSION"] == "fusion"
    assert cat_by_id["Q_GENIC_INTRON"] == "genic_intron"
    assert cat_by_id["Q_ANTISENSE"] == "antisense"
    assert cat_by_id["Q_INTERGENIC"] == "intergenic"

    # 3. Test splice-artifact rejection (RTS, bite, micro-intron) + short-read SJ rescue + partial-artifact catalog rescue!
    cat_g4_tx = TranscriptModel(
        "ENST_CAT_G4",
        "G4_CAT",
        "chr1",
        "+",
        ((20001, 20200), (21001, 21200), (22001, 22400)),
        gene_name="CATG4",
        gene_biotype="protein_coding",
        transcript_biotype="protein_coding",
        cds_genomic_range=(20051, 21183),
        cds_initial_phase=0,
    )
    cat_unexp_tx = TranscriptModel(
        "ENST_CAT_UNEXP",
        "G5_UNEXP",
        "chr1",
        "+",
        ((25001, 25200), (26001, 26300)),
        gene_name="UNEXP5",
    )
    catalog = TranscriptomeGTF(
        genes={
            "G4_CAT": GeneLocus("G4_CAT", "chr1", "+", [cat_g4_tx], "CATG4", "protein_coding"),
            "G5_UNEXP": GeneLocus("G5_UNEXP", "chr1", "+", [cat_unexp_tx], "UNEXP5", "protein_coding"),
        },
        chrom_order=["chr1"],
    )

    # Sample assembly contains:
    #  - RTS artifact in G1 ([1001..1150] -> [4051..4400]) -> rejected (`novel_rts_junction`)
    #  - Exonic bite inside G1 Exon 4 ([4001..4120] -> [4160..4400], 39-bp non-canonical bite inside [4001..4400]) -> rejected (`novel_bite_intron`)
    #  - Nanopore 12-bp deletion micro-intron corrupting G4_CAT ([20001..20200] -> [21001..21080] -> [21093..21200] -> [22001..22400])
    #    -> rejected (`novel_micro_intron`), leaving 0 assembled transcripts at G4_CAT -> triggers `catalog_locus_rescue`!
    sample_gtf_p = tmp_path / "sample_artifacts.gtf"
    TranscriptomeGTF(
        genes={
            "S1": GeneLocus(
                "S1",
                "chr1",
                "+",
                [
                    TranscriptModel("T_RTS", "S1", "chr1", "+", ((1001, 1150), (4051, 4400))),
                    TranscriptModel("T_BITE", "S1", "chr1", "+", ((1001, 1200), (2001, 2200), (3001, 3200), (4001, 4120), (4160, 4400))),
                    TranscriptModel("T_G4_CORRUPT", "S2", "chr1", "+", ((20001, 20200), (21001, 21080), (21093, 21200), (22001, 22400))),
                ],
            )
        },
        chrom_order=["chr1"],
    ).write_gtf(sample_gtf_p)

    # Short-read digest confirms G4_CAT's two true introns (25 unique reads each) and has 0 support for G5_UNEXP
    dig_sr = SampleBamDigest(
        sample_id="SR1",
        strandedness="reverse",
        is_paired=True,
        mean_read_length=100.0,
        n_primary_reads=200,
        rle_by_cs={},
        sj_table={
            ("chr1", 20201, 21000, "+"): (25.0, 0.0),
            ("chr1", 21201, 22000, "+"): (28.0, 0.0),
        },
        end5_by_cs={},
        end3_by_cs={},
    )

    merged, rep_df = merge_sample_assemblies(
        [("U1", sample_gtf_p)],
        guide_gtf=guide,
        catalog_gtf=catalog,
        fasta_path=fa_p,
        short_digests=[dig_sr],
        min_support=1,
    )

    reasons = set(rep_df["reason"])
    assert "novel_rts_junction" in reasons
    assert "novel_bite_intron" in reasons
    assert "novel_micro_intron" in reasons
    assert "catalog_locus_rescue" in reasons

    # Verify G4_CAT was rescued intact with its full CDS, while unexpressed G5_UNEXP was NOT rescued!
    assert "G4_CAT" in merged.genes
    assert "G5_UNEXP" not in merged.genes
    rescued_g4 = merged.genes["G4_CAT"].transcripts[0]
    assert rescued_g4.transcript_id == "ENST_CAT_G4"
    assert rescued_g4.cds_genomic_range == (20051, 21183)
    assert rescued_g4.extra_attrs["cleaner_origin"] == "catalog_rescued"


def test_snakemake_dryrun_and_validation_for_orfanage_and_td2_engines(tmp_path: Path):
    """Verify cleanflow.py validate and Snakemake DAG compilation for native, orfanage, td2, and orfanage_then_td2."""
    env, bins = _build_tool_env()
    proj = tmp_path / "proj"
    shutil.copytree(REPO_ROOT / "config", proj / "config")
    shutil.copytree(REPO_ROOT / "workflow", proj / "workflow")

    for fn in ("g.fa", "g.gtf", "s.bam"):
        (proj / fn).write_text("x\n", encoding="utf-8")

    subprocess.run(
        [
            sys.executable,
            str(proj / "config/bin/cleanflow.py"),
            "init-run",
            "--route",
            "augment_reference",
            "--recipe",
            "clean_sr",
            "--genome",
            "hg38",
            "--run-name",
            "cds_dag_check",
            "--overwrite",
        ],
        cwd=str(proj),
        env=env,
        check=True,
    )
    assert (proj / "config/tools/orfanage.yaml").exists()
    assert (proj / "config/tools/td2.yaml").exists()

    (proj / "config/references/hg38.yaml").write_text(
        yaml.safe_dump(
            {"reference": {"name": "hg38", "fasta": str(proj / "g.fa"), "gtf": str(proj / "g.gtf"), "catalog_gtf": ""}},
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    (proj / "config/samples/cds_dag_check.tsv").write_text(
        f"sample_id\tcondition\tassay_role\tbam\tstrandedness\nS1\tWT\tshort_rna\t{proj / 's.bam'}\treverse\n",
        encoding="utf-8",
    )

    run_p = proj / "config/runs/cds_dag_check.yaml"
    for engine_name, expected_rules in (
        ("native", ["stage2_jcc_posthoc_surgery"]),
        ("orfanage", ["stage2_cds_orfanage", "stage2_finalize_external_cds_and_qc"]),
        ("td2", ["stage2_cds_td2", "stage2_finalize_external_cds_and_qc"]),
        (
            "orfanage_then_td2",
            ["stage2_cds_orfanage", "stage2_prepare_td2_after_orfanage", "stage2_cds_td2", "stage2_finalize_external_cds_and_qc"],
        ),
    ):
        rcfg = yaml.safe_load(run_p.read_text(encoding="utf-8"))
        rcfg["modules"]["cds_calling"]["engine"] = engine_name
        run_p.write_text(yaml.safe_dump(rcfg, sort_keys=False), encoding="utf-8")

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
            for rname in expected_rules:
                assert rname in dry.stdout
            assert "structural_classification.tsv" in dry.stdout
            assert "cds_calling_audit.tsv" in dry.stdout

    # Also verify `use_long_read_ends: false` disables end-calling rule even when `end_calling.enabled: true` and `long_rna` is present
    if bins["snakemake"]:
        (proj / "config/samples/cds_dag_check.tsv").write_text(
            f"sample_id\tcondition\tassay_role\tbam\tstrandedness\n"
            f"S1\tWT\tshort_rna\t{proj / 's.bam'}\treverse\n"
            f"LR1\tWT\tlong_rna\t{proj / 's.bam'}\tforward\n",
            encoding="utf-8",
        )
        rcfg = yaml.safe_load(run_p.read_text(encoding="utf-8"))
        rcfg["modules"]["cds_calling"]["engine"] = "native"
        rcfg["modules"]["end_calling"]["enabled"] = True
        rcfg["modules"]["end_calling"]["use_long_read_ends"] = False
        run_p.write_text(yaml.safe_dump(rcfg, sort_keys=False), encoding="utf-8")

        dry_no_lr_ends = subprocess.run(
            [bins["snakemake"], "--dry-run", "--cores", "2"],
            cwd=str(proj),
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        assert "call_five_and_three_prime_ends" not in dry_no_lr_ends.stdout
        assert "end_peaks_called.tsv" not in dry_no_lr_ends.stdout


def test_live_snakemake_with_orfanage_engine_and_disabled_longread_ends(tmp_path: Path):
    """Execute a live Snakemake Route B run with `cds_calling.engine: orfanage` and `use_long_read_ends: false`."""
    env, bins = _build_tool_env()
    req = ("snakemake", "salmon", "stringtie", "samtools", "orfanage")
    missing = [k for k in req if not bins[k]]
    if missing:
        pytest.skip(f"Missing bioinformatics binaries for live ORFanage Snakemake test: {missing}")

    data_dir = tmp_path / "live_orf_data"
    data_dir.mkdir(parents=True, exist_ok=True)
    chrom = "chrOrf"
    chrom_len = 36000
    rng = np.random.default_rng(2026)
    seq_arr = np.array(list("ACGT"))[rng.integers(0, 4, size=chrom_len)]

    def stamp(pos_1b: int, motif: str) -> None:
        seq_arr[pos_1b - 1 : pos_1b - 1 + len(motif)] = list(motif)

    def make_canon(s1: int, e1: int) -> None:
        stamp(s1, "GT")
        stamp(e1 - 1, "AG")

    # Target gene with alternative 5' promoter isoform assembled from reads:
    # Guide has canonical Exon 1 [1001..1200] (ATG at 1051, 150 nt coding -> phase 0!) -> Exon 2 [2001..2240] (240 nt) -> Exon 3 [3001..3500] (120 nt coding + TAA at 3121..3123; total 510 nt)
    make_canon(1201, 2000)
    make_canon(2241, 3000)
    make_canon(1521, 2000)  # Novel alt 5' first exon [1351..1520] -> Exon 2 [2001..2240] -> Exon 3 [3001..3500]!
    orf_main = "ATG" + "".join(_CODONS[i % len(_CODONS)] for i in range(169)) + "TAA"
    stamp(1051, orf_main[:150])
    stamp(2001, orf_main[150:390])
    stamp(3001, orf_main[390:513])
    # Stamp in-frame ATG in novel alt first exon [1351..1520] at 1401 (1401..1520 = 120 nt, divisible by 3 -> enters Exon 2 at phase 0!)
    stamp(1395, "GCCACC" + "ATG" + "".join(_CODONS[(i + 2) % len(_CODONS)] for i in range(39)))

    bg_genes = []
    for idx in range(3):
        base = 8000 + idx * 8000
        e1, e2, e3 = (base + 1, base + 320), (base + 1101, base + 1420), (base + 2201, base + 2750)
        make_canon(e1[1] + 1, e2[0] - 1)
        make_canon(e2[1] + 1, e3[0] - 1)
        bg_genes.append((f"G_BG{idx + 1}", f"TX_BG{idx + 1}", [e1, e2, e3]))

    genome_seq = "".join(seq_arr)
    fa_p = data_dir / "genome.fa"
    fa_p.write_text(f">{chrom}\n{genome_seq}\n", encoding="utf-8")
    pysam.faidx(str(fa_p))

    guide_tx = TranscriptModel(
        "TX_CANON",
        "G_ALT5",
        chrom,
        "+",
        ((1001, 1200), (2001, 2240), (3001, 3500)),
        gene_name="ALT5GENE",
        gene_biotype="protein_coding",
        transcript_biotype="protein_coding",
        cds_genomic_range=(1051, 3120),
        cds_initial_phase=0,
    )
    genes_dict = {"G_ALT5": GeneLocus("G_ALT5", chrom, "+", [guide_tx], "ALT5GENE", "protein_coding")}
    for gid, tid, exs in bg_genes:
        genes_dict[gid] = GeneLocus(gid, chrom, "+", [TranscriptModel(tid, gid, chrom, "+", tuple(exs))])
    guide_p = data_dir / "guide.gtf"
    TranscriptomeGTF(genes=genes_dict, chrom_order=[chrom]).write_gtf(guide_p, emit_utrs=False)

    # Write 2 short-read PE BAMs + 1 long-read BAM expressing BOTH canonical and novel alt-5'-promoter isoform!
    from test_mixed_fastq_bam_alignment import _write_long_read_bam, _write_pe_short_bam

    canon_ex = [(1001, 1200), (2001, 2240), (3001, 3500)]
    alt5_ex = [(1351, 1520), (2001, 2240), (3001, 3500)]
    sr1 = data_dir / "sr1.bam"
    sr2 = data_dir / "sr2.bam"
    lr1 = data_dir / "lr1.bam"
    _write_pe_short_bam(sr1, chrom, chrom_len, genome_seq, [(canon_ex, 160), (alt5_ex, 180), *[(exs, 180) for _, _, exs in bg_genes]], seed=11)
    _write_pe_short_bam(sr2, chrom, chrom_len, genome_seq, [(canon_ex, 150), (alt5_ex, 190), *[(exs, 180) for _, _, exs in bg_genes]], seed=12)
    _write_long_read_bam(lr1, chrom, chrom_len, genome_seq, [(canon_ex, 20), (alt5_ex, 25), *[(exs, 20) for _, _, exs in bg_genes]])

    proj = tmp_path / "live_proj"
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
            "live_orfanage_run",
            "--overwrite",
        ],
        cwd=str(proj),
        env=env,
        check=True,
    )

    (proj / "config/references/hg38.yaml").write_text(
        yaml.safe_dump(
            {"reference": {"name": "hg38", "fasta": str(fa_p), "gtf": str(guide_p), "catalog_gtf": ""}},
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    run_p = proj / "config/runs/live_orfanage_run.yaml"
    rcfg = yaml.safe_load(run_p.read_text(encoding="utf-8"))
    rcfg["modules"]["cds_calling"]["engine"] = "orfanage"
    rcfg["modules"]["end_calling"]["enabled"] = True
    rcfg["modules"]["end_calling"]["use_long_read_ends"] = False
    run_p.write_text(yaml.safe_dump(rcfg, sort_keys=False), encoding="utf-8")

    (proj / "config/samples/live_orfanage_run.tsv").write_text(
        "\n".join(
            [
                "sample_id\tcondition\tassay_role\tbam\tstrandedness\tpair_group",
                f"SR1\tWT\tshort_rna\t{sr1}\treverse\tg1",
                f"SR2\tWT\tshort_rna\t{sr2}\treverse\t",
                f"LR1\tWT\tlong_rna\t{lr1}\tforward\tg1",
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

    res_dir = proj / "results/live_orfanage_run"
    # 1. `use_long_read_ends: false` ensured long_rna was NOT treated as a 3'-end assay!
    assert not (res_dir / "audit/end_peaks_called.tsv").exists()

    # 2. Real ORFanage v1.2.0 called the shared-frame CDS (1401..3120, 480 nt) on the novel alt-5'-promoter isoform!
    final_gtf = load_gtf(res_dir / "annotations/final_cleaned.gtf")
    alt_txs = [
        t
        for t in final_gtf.genes["G_ALT5"].transcripts
        if t.transcript_id != "TX_CANON" and t.introns == ((1521, 2000), (2241, 3000))
    ]
    assert len(alt_txs) == 1
    assert alt_txs[0].cds_genomic_range == (1401, 3120)
    assert alt_txs[0].extra_attrs.get("cds_origin") == "orfanage"
    assert alt_txs[0].extra_attrs.get("structural_category") == "novel_not_in_catalog"

    # 3. Both new audit tables exist and match final_cleaned.gtf
    sq_df = pd.read_csv(res_dir / "audit/structural_classification.tsv", sep="\t")
    cds_df = pd.read_csv(res_dir / "audit/cds_calling_audit.tsv", sep="\t")
    assert len(sq_df) == final_gtf.n_transcripts
    assert len(cds_df) == final_gtf.n_transcripts
    alt_row = sq_df[sq_df["isoform"] == alt_txs[0].transcript_id].iloc[0]
    assert alt_row["structural_category"] == "novel_not_in_catalog"
    assert int(alt_row["CDS_length"]) == 480
