#!/usr/bin/env python3
"""Command-line entry points for AnnotationCleaner v2 workflow stages."""

from __future__ import annotations

import argparse
import importlib.util
import os
from pathlib import Path
import sys
from typing import Dict, List, Optional

import pandas as pd
import pyfaidx

# Ensure sibling `workflow/` and `workflow/lib/` directories are importable when invoked via `python path/to/cli.py`
_THIS_DIR = Path(__file__).resolve().parent
_WORKFLOW_DIR = _THIS_DIR.parent
_LIB_DIR = _WORKFLOW_DIR / "lib"
for _p in (_WORKFLOW_DIR, _LIB_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

# Allow pure-conda environments to locate a local/sibling fastJCC checkout when not pip-installed
if importlib.util.find_spec("fastjcc") is None:
    _env_fjcc = os.environ.get("FASTJCC_ROOT", "").strip()
    _cand_fjcc = Path(_env_fjcc) if _env_fjcc else (_WORKFLOW_DIR.parent.parent / "fastJCC")
    if (_cand_fjcc / "fastjcc" / "__init__.py").exists():
        sys.path.insert(0, str(_cand_fjcc.resolve()))

from fastjcc.bias import FragmentBiasModel
from fastjcc.cli import main as fastjcc_cli_main

from annotcleaner.bam_digest import (
    DigestInput,
    LazyBamDigest,
    SampleBamDigest,
    build_sample_bam_digest,
)
from annotcleaner.cds_restore import (
    apply_orfanage_cds_gtf,
    call_transcriptome_cds,
    export_cdsless_transcripts_fasta,
    write_coding_template_gtf,
)
from annotcleaner.end_attribution import attribute_ends_to_transcriptome
from annotcleaner.end_caller import EndPeakCatalog, call_tss_and_cpas_peaks
from annotcleaner.gtf_graph import TranscriptomeGTF, load_gtf
from annotcleaner.jcc_surgery import run_jcc_guided_posthoc_surgery
from annotcleaner.merge_engine import merge_sample_assemblies
from annotcleaner.prune_engine import prune_transcriptome_against_evidence
from annotcleaner.reporting import summarize_jcc_trajectory
from annotcleaner.structural_qc import (
    ReferenceSpliceIndex,
    classify_transcriptome_structure,
)
from annotcleaner.trim_engine import trim_reference_transcriptome
from params import effective_minimap2_preset
from refs import catalog_gtf_path, fasta_path

_cfg_spec = importlib.util.spec_from_file_location("annotcleaner_config", _LIB_DIR / "config.py")
assert _cfg_spec is not None and _cfg_spec.loader is not None
_cfg_mod = importlib.util.module_from_spec(_cfg_spec)
_cfg_spec.loader.exec_module(_cfg_mod)
module_config = _cfg_mod.module_config
module_enabled = _cfg_mod.module_enabled
resolve_config = _cfg_mod.resolve_config
from samples import (
    end_3p_samples,
    end_5p_samples,
    load_samples,
    long_rna_samples,
    short_rna_samples,
)


def _load_resolved_and_samples(configfile: str):
    cfg = resolve_config(configfile)
    proj_root = Path(cfg["_cleanflow"]["project_root"])
    rows, _ = load_samples(cfg["samples"], proj_root)
    conds = {r["sample_id"]: r["condition"] for r in rows}
    return cfg, rows, conds


def _load_digests(digest_dir: Path, sample_rows: List[Dict[str, str]]) -> List[SampleBamDigest]:
    out = []
    for r in sample_rows:
        p = digest_dir / f"{r['sample_id']}.digest.npz"
        if p.exists():
            out.append(SampleBamDigest.load_npz(p))
    return out


def _lazy_digests(digest_dir: Path, sample_rows: List[Dict[str, str]]) -> List[LazyBamDigest]:
    out: List[LazyBamDigest] = []
    for r in sample_rows:
        p = digest_dir / f"{r['sample_id']}.digest.npz"
        if p.exists():
            out.append(LazyBamDigest(path=p, sample_id=r["sample_id"]))
    return out


def cmd_normalize_reference(args: argparse.Namespace) -> int:
    tg = load_gtf(args.gtf, drop_unstranded=True, min_spliced_length=1)
    tg.write_gtf(args.output, emit_utrs=True)
    return 0


def cmd_gtf_to_junc_bed(args: argparse.Namespace) -> int:
    """Export deduplicated splice junctions as minimal 2-block BED12 records for `minimap2 --junc-bed`."""
    tg = load_gtf(args.gtf, drop_unstranded=True, min_spliced_length=1)
    out_p = Path(args.output)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    seen_introns: set[tuple[str, int, int, str]] = set()
    for tx in tg.iter_transcripts():
        exons = tx.exons
        if len(exons) < 2:
            continue
        chrom = tx.chrom
        strand = tx.strand
        for idx in range(len(exons) - 1):
            intron_s0 = int(exons[idx][1])
            intron_e0 = int(exons[idx + 1][0]) - 1
            if intron_s0 < 1 or intron_e0 <= intron_s0:
                continue
            seen_introns.add((chrom, intron_s0, intron_e0, strand))

    ordered = sorted(seen_introns)
    with out_p.open("w", encoding="utf-8", newline="\n") as fh:
        for idx, (chrom, intron_s0, intron_e0, strand) in enumerate(ordered, start=1):
            c_start = intron_s0 - 1
            c_end = intron_e0 + 1
            b2_rel = intron_e0 - c_start
            fh.write(
                f"{chrom}\t{c_start}\t{c_end}\tjunc_{idx}\t0\t{strand}\t"
                f"{c_start}\t{c_end}\t0\t2\t1,1\t0,{b2_rel}\n"
            )
    return 0


def cmd_bam_digest(args: argparse.Namespace) -> int:
    dig = build_sample_bam_digest(
        bam_path=args.bam,
        sample_id=args.sample_id,
        strandedness=args.strandedness,
        collect_ends=not args.no_ends,
        threads=args.threads,
    )
    dig.save_npz(args.out_npz)
    if args.out_sj:
        dig.write_sj_tsv(args.out_sj)
    return 0


def cmd_call_ends(args: argparse.Namespace) -> int:
    cfg, rows, conds = _load_resolved_and_samples(args.configfile)
    end_cfg = module_config(cfg, "end_calling")
    dig_dir = Path(args.digest_dir)

    d5 = _load_digests(dig_dir, end_5p_samples(rows))
    d3 = _load_digests(dig_dir, end_3p_samples(rows))
    use_lr = bool(end_cfg.get("use_long_read_ends", True))
    use_lr_5p = bool(end_cfg.get("use_long_read_5p_ends", False))
    lr_chem = str(end_cfg.get("long_read_chemistry", "auto") or "auto")
    lr_rows = long_rna_samples(rows)
    dlr = _load_digests(dig_dir, lr_rows) if use_lr else []
    lr_presets = {r["sample_id"]: effective_minimap2_preset(cfg, r) for r in lr_rows}

    coord_dir = Path(args.coord_bam_dir) if args.coord_bam_dir else None
    link_bams = []
    for r in end_5p_samples(rows) + end_3p_samples(rows) + (lr_rows if use_lr else []):
        cand_bam = (
            str(coord_dir / f"{r['sample_id']}.bam")
            if (coord_dir is not None and (coord_dir / f"{r['sample_id']}.bam").exists())
            else r.get("resolved_bam", "")
        )
        if cand_bam and Path(cand_bam).exists():
            link_bams.append((cand_bam, r["assay_role"], r["strandedness"], r["sample_id"]))

    tg = load_gtf(args.gtf)
    cat = call_tss_and_cpas_peaks(
        gtf=tg,
        fasta_path=fasta_path(cfg),
        sample_conditions=conds,
        end_5p_digests=d5,
        end_3p_digests=d3,
        long_rna_digests=dlr,
        use_long_read_ends=use_lr,
        use_long_read_5p_ends=use_lr_5p,
        long_read_chemistry=lr_chem,
        sample_long_read_presets=lr_presets,
        five_prime_cfg=end_cfg.get("five_prime") or {},
        three_prime_cfg=end_cfg.get("three_prime") or {},
        direct_link_bams=link_bams,
    )
    cat.save_json(args.out_catalog_json)
    Path(args.out_peaks_tsv).parent.mkdir(parents=True, exist_ok=True)
    cat.all_peaks_df.to_csv(args.out_peaks_tsv, sep="\t", index=False)
    cat.write_stringtie_ptf(args.out_ptf)
    cat.write_end_features_gtf(args.out_features_gtf)
    return 0


def cmd_prune_stage1(args: argparse.Namespace) -> int:
    cfg, rows, conds = _load_resolved_and_samples(args.configfile)
    p_cfg = module_config(cfg, "pruning")
    sr_digests = _lazy_digests(Path(args.digest_dir), short_rna_samples(rows))
    lr_digests = _lazy_digests(Path(args.digest_dir), long_rna_samples(rows))
    active_gene_ids: set[str] = set()

    tg = load_gtf(args.gtf)
    pruned, audit_df, _ = prune_transcriptome_against_evidence(
        gtf=tg,
        digests=sr_digests,
        sample_conditions=conds,
        protect_guides=args.protect_guides,
        exon_bin_size_bp=int(p_cfg.get("exon_bin_size_bp", 100)),
        intron_bin_size_bp=int(p_cfg.get("intron_bin_size_bp", 300)),
        fdr=float(p_cfg.get("fdr", 0.05)),
        coverage_floor=float(p_cfg.get("coverage_floor", 2.0)),
        intronic_mad_factor=float(p_cfg.get("intronic_mad_factor", 1.5)),
        prior_var=float(p_cfg.get("prior_var", 2.0)),
        disp_slope=float(p_cfg.get("disp_slope", 5.0)),
        disp_intercept=float(p_cfg.get("disp_intercept", 0.01)),
        min_condition_replicate_frac=float(p_cfg.get("min_condition_replicate_frac", 0.50)),
        min_unique_sj_reads=int(p_cfg.get("min_unique_sj_reads", 2)),
        min_gene_sj_for_unique_prune=int(p_cfg.get("min_gene_sj_for_unique_prune", 15)),
        collapse_contained_subchains=bool(p_cfg.get("collapse_contained_subchains", True)),
        unexpressed_genes=str(p_cfg.get("unexpressed_genes", "keep_canonical")),
        long_digests=lr_digests,
        out_active_gene_ids=active_gene_ids,
        build_bins_df=False,
        stream_bins_tsv=args.out_bins,
    )
    del tg

    if args.peaks_json and Path(args.peaks_json).exists():
        cat = EndPeakCatalog.load_json(args.peaks_json)
        att_cfg = module_config(cfg, "end_calling").get("attribution") or {}
        sr_rle = [d.load(load_rle=True, load_sjs=False, load_ends=False) for d in sr_digests]
        pruned = attribute_ends_to_transcriptome(
            pruned,
            cat,
            short_digests=sr_rle,
            min_covariation_r2=float(att_cfg.get("min_covariation_r2", 0.60)),
            min_secondary_tandem_usage=float(att_cfg.get("min_secondary_tandem_usage", 0.10)),
            max_tandem_isoforms_per_end=int(att_cfg.get("max_tandem_isoforms_per_end", 2)),
            short_read_utr_guard=bool(att_cfg.get("short_read_utr_guard", True)),
            short_read_utr_guard_ratio=float(att_cfg.get("short_read_utr_guard_ratio", 0.35)),
        )
        del sr_rle

    pruned.write_gtf(args.out_gtf)
    if args.out_active_gtf:
        active_genes = {
            gid: gloc for gid, gloc in pruned.genes.items() if gid in active_gene_ids
        }
        if not active_genes:
            active_genes = dict(pruned.genes)
        TranscriptomeGTF(genes=active_genes, chrom_order=pruned.chrom_order).write_gtf(
            args.out_active_gtf
        )
    Path(args.out_audit).parent.mkdir(parents=True, exist_ok=True)
    audit_df.to_csv(args.out_audit, sep="\t", index=False)
    return 0


def cmd_merge_assemblies(args: argparse.Namespace) -> int:
    cfg, rows, conds = _load_resolved_and_samples(args.configfile)
    asm_cfg = module_config(cfg, "assembly")
    m_cfg = asm_cfg.get("merger") if isinstance(asm_cfg.get("merger"), dict) else {}

    unit_pairs = []
    for item in args.unit_gtfs:
        if "=" in item:
            uid, upath = item.split("=", 1)
        else:
            upath = item
            uid = Path(item).stem
        unit_pairs.append((uid, upath))

    guide = load_gtf(args.guide_gtf) if (args.guide_gtf and Path(args.guide_gtf).exists()) else None
    cat_p = catalog_gtf_path(cfg)
    catalog = (
        load_gtf(cat_p)
        if (bool(asm_cfg.get("promote_from_catalog", True)) and cat_p and Path(cat_p).exists())
        else None
    )

    sr_digests = (
        _lazy_digests(Path(args.digest_dir), short_rna_samples(rows))
        if (args.digest_dir and not args.preguide_only)
        else []
    )
    lr_digests = (
        _lazy_digests(Path(args.digest_dir), long_rna_samples(rows))
        if (args.digest_dir and not args.preguide_only)
        else []
    )

    merged, rep_df = merge_sample_assemblies(
        sample_gtfs=unit_pairs,
        guide_gtf=guide,
        catalog_gtf=catalog,
        fasta_path=fasta_path(cfg),
        short_digests=sr_digests,
        all_digests=sr_digests + lr_digests,
        min_support=m_cfg.get("min_support", "auto"),
        path_mode=str(m_cfg.get("path_mode", "shared")),
        min_piece_support=int(m_cfg.get("min_piece_support", 2)),
        min_support_5p=int(m_cfg.get("min_support_5p", 2)),
        min_support_3p=int(m_cfg.get("min_support_3p", 2)),
        slop_bp_5p=int(m_cfg.get("slop_bp_5p", 100)),
        slop_bp_3p=int(m_cfg.get("slop_bp_3p", 250)),
        set_overlap=float(m_cfg.get("set_overlap", 0.80)),
        guide_policy=str(m_cfg.get("guide_policy", "both")),
        allow_fusions=bool(m_cfg.get("allow_fusions", False)),
        allow_cds_bridges=bool(m_cfg.get("allow_cds_bridges", False)),
        promote_from_catalog=bool(asm_cfg.get("promote_from_catalog", True)),
        filter_splice_artifacts=bool(m_cfg.get("filter_splice_artifacts", True)),
        min_novel_intron_bp=int(m_cfg.get("min_novel_intron_bp", 25)),
        min_short_read_sj_rescue=int(m_cfg.get("min_short_read_sj_rescue", 3)),
        rescue_catalog_loci=bool(
            m_cfg.get(
                "rescue_catalog_loci",
                str(cfg.get("route") or "").strip() != "prune_then_augment",
            )
        ),
    )

    Path(args.out_merge_report).parent.mkdir(parents=True, exist_ok=True)
    rep_df.to_csv(args.out_merge_report, sep="\t", index=False)

    audit_df = pd.DataFrame()
    if not args.preguide_only and module_enabled(cfg, "pruning") and (sr_digests or lr_digests):
        p_cfg = module_config(cfg, "pruning")
        do_filter_art = bool(m_cfg.get("filter_splice_artifacts", True))
        ref_idx = (
            ReferenceSpliceIndex.build(guide, catalog)
            if (do_filter_art and (guide is not None or catalog is not None))
            else None
        )
        del guide, catalog
        merged, audit_df, _ = prune_transcriptome_against_evidence(
            gtf=merged,
            digests=sr_digests,
            sample_conditions=conds,
            protect_guides=True,
            exon_bin_size_bp=int(p_cfg.get("exon_bin_size_bp", 100)),
            intron_bin_size_bp=int(p_cfg.get("intron_bin_size_bp", 300)),
            fdr=float(p_cfg.get("fdr", 0.05)),
            coverage_floor=float(p_cfg.get("coverage_floor", 2.0)),
            intronic_mad_factor=float(p_cfg.get("intronic_mad_factor", 1.5)),
            prior_var=float(p_cfg.get("prior_var", 2.0)),
            disp_slope=float(p_cfg.get("disp_slope", 5.0)),
            disp_intercept=float(p_cfg.get("disp_intercept", 0.01)),
            min_condition_replicate_frac=float(p_cfg.get("min_condition_replicate_frac", 0.50)),
            min_unique_sj_reads=int(p_cfg.get("min_unique_sj_reads", 2)),
            min_gene_sj_for_unique_prune=int(p_cfg.get("min_gene_sj_for_unique_prune", 15)),
            collapse_contained_subchains=bool(p_cfg.get("collapse_contained_subchains", True)),
            unexpressed_genes="keep_all",
            fasta_path=fasta_path(cfg),
            filter_novel_splice_artifacts=do_filter_art,
            min_novel_intron_bp=int(m_cfg.get("min_novel_intron_bp", 25)),
            min_short_read_sj_rescue=int(m_cfg.get("min_short_read_sj_rescue", 3)),
            long_digests=lr_digests,
            build_bins_df=False,
            ref_splice_index=ref_idx,
        )
        del ref_idx
    else:
        del guide, catalog

    if not args.preguide_only and args.peaks_json and Path(args.peaks_json).exists():
        cat = EndPeakCatalog.load_json(args.peaks_json)
        att_cfg = module_config(cfg, "end_calling").get("attribution") or {}
        sr_rle = [d.load(load_rle=True, load_sjs=False, load_ends=False) for d in sr_digests]
        merged = attribute_ends_to_transcriptome(
            merged,
            cat,
            short_digests=sr_rle,
            min_covariation_r2=float(att_cfg.get("min_covariation_r2", 0.60)),
            min_secondary_tandem_usage=float(att_cfg.get("min_secondary_tandem_usage", 0.10)),
            max_tandem_isoforms_per_end=int(att_cfg.get("max_tandem_isoforms_per_end", 2)),
            short_read_utr_guard=bool(att_cfg.get("short_read_utr_guard", True)),
            short_read_utr_guard_ratio=float(att_cfg.get("short_read_utr_guard_ratio", 0.35)),
        )
        del sr_rle

    merged.write_gtf(args.out_gtf)
    if args.out_audit:
        Path(args.out_audit).parent.mkdir(parents=True, exist_ok=True)
        audit_df.to_csv(args.out_audit, sep="\t", index=False)
    return 0


def _load_bias_model_compat(path: Path) -> FragmentBiasModel:
    if hasattr(FragmentBiasModel, "load_npz"):
        return FragmentBiasModel.load_npz(path)
    import json
    import numpy as np

    with np.load(path, allow_pickle=False) as archive:
        meta = json.loads(str(archive["meta"][0]))
        return FragmentBiasModel(
            library_type=str(meta["library_type"]),
            is_paired=bool(meta["is_paired"]),
            strand_specific=bool(meta["strand_specific"]),
            min_frag_len=int(meta["min_frag_len"]),
            max_frag_len=int(meta["max_frag_len"]),
            mean_frag_len=float(meta["mean_frag_len"]),
            log_fraglen_prob=np.array(archive["log_fraglen_prob"], dtype=np.float64),
            read1_survival=np.array(archive["read1_survival"], dtype=np.float64),
            read2_survival=np.array(archive["read2_survival"], dtype=np.float64),
            vlmm_fivep_logratio=np.array(archive["vlmm_fivep_logratio"], dtype=np.float64),
            vlmm_threep_logratio=np.array(archive["vlmm_threep_logratio"], dtype=np.float64),
            gc_spline_grid=np.array(archive["gc_spline_grid"], dtype=np.float64),
            relpos_spline_grid=np.array(archive["relpos_spline_grid"], dtype=np.float64),
            spline_coefs=np.array(archive["spline_coefs"], dtype=np.float64),
            train_tx_indices=np.array(archive["train_tx_indices"], dtype=np.int32),
            n_train_fragments=int(meta["n_train_fragments"]),
        )


def cmd_jcc_eval(args: argparse.Namespace) -> int:
    import inspect
    from fastjcc.pipeline import analyze_cohort

    cfg, _, _ = _load_resolved_and_samples(args.configfile)
    j_cfg = module_config(cfg, "jcc_evaluation")
    supports_cached_bias = "save_bias_dir" in inspect.signature(analyze_cohort).parameters

    manifest_path = Path(args.manifest)
    if not supports_cached_bias:
        mdf = pd.read_csv(manifest_path, sep="\t")
        if "bam" not in mdf.columns and args.coord_bam_dir:
            cb_dir = Path(args.coord_bam_dir)
            mdf["bam"] = [str(cb_dir / f"{sid}.bam") for sid in mdf["sample"]]
            mdf.to_csv(manifest_path, sep="\t", index=False)

    cli_args = [
        "cohort",
        "--gtf",
        str(args.gtf),
        "--fasta",
        fasta_path(cfg),
        "--manifest",
        str(manifest_path),
        "-o",
        str(args.outdir),
        "--write-per-sample",
        "--mm-frac-threshold",
        str(j_cfg.get("mm_frac_threshold", 0.25)),
        "--effect-gamma",
        str(j_cfg.get("effect_gamma", 0.20)),
        "--hard-effect-gamma",
        str(j_cfg.get("hard_effect_gamma", 0.40)),
        "--min-overhang",
        str(j_cfg.get("min_overhang", 3)),
        "--block-size",
        str(j_cfg.get("block_size", 4)),
        "--max-train-genes",
        str(j_cfg.get("max_train_genes", 200)),
        "--seed",
        str(cfg.get("seed", 42)),
        "-t",
        str(args.threads),
    ]
    if bool(j_cfg.get("plot", True)):
        cli_args.append("--plot")
    if args.save_bias_dir and supports_cached_bias:
        cli_args.extend(["--save-bias-dir", str(args.save_bias_dir)])

    rc = fastjcc_cli_main(cli_args)

    if rc == 0 and args.save_bias_dir and not supports_cached_bias:
        from fastjcc.annotation import load_annotation
        from fastjcc.pipeline import analyze_sample

        save_dir = Path(args.save_bias_dir)
        save_dir.mkdir(parents=True, exist_ok=True)
        ann = load_annotation(args.gtf)
        ann.load_sequences(fasta_path(cfg))
        mdf = pd.read_csv(manifest_path, sep="\t")
        for idx, row in enumerate(mdf.itertuples(index=False)):
            _, b_mod = analyze_sample(
                gtf=ann,
                fasta=fasta_path(cfg),
                bam=row.bam,
                quant=row.quant,
                sj=getattr(row, "sj", None),
                sample_name=str(row.sample),
                max_train_genes=int(j_cfg.get("max_train_genes", 200)),
                threads=int(args.threads),
                seed=int(cfg.get("seed", 42)) + idx,
                verbose=False,
            )
            b_mod.save_npz(save_dir / f"{row.sample}.bias_model.npz")
    return rc


def _run_cds_and_structural_qc(
    cfg: dict,
    target_gtf,
    guide,
    catalog,
    sr_digests: List[DigestInput],
    peak_cat: Optional[EndPeakCatalog],
    orfanage_gtf: Optional[str] = None,
    td2_pep: Optional[str] = None,
    prepare_external_only: bool = False,
):
    cds_cfg = (cfg.get("modules") or {}).get("cds_calling") or {}
    cds_enabled = bool(cds_cfg.get("enabled", True))
    eng = str(cds_cfg.get("engine", "native") or "native").strip().lower() if cds_enabled else "native"

    target_gtf, cds_df = call_transcriptome_cds(
        target_gtf=target_gtf,
        guide_gtf=guide,
        catalog_gtf=catalog,
        fasta_path=fasta_path(cfg) if (cds_enabled and not prepare_external_only or eng == "td2") else None,
        engine=eng,
        min_orf_nt=int(cds_cfg.get("min_orf_nt", 90)),
        min_ilpi=float(cds_cfg.get("min_ilpi", 0.20)),
        ab_initio_novel=bool(cds_cfg.get("ab_initio_novel", True)) and cds_enabled and not prepare_external_only,
        min_ab_initio_orf_nt=int(cds_cfg.get("min_ab_initio_orf_nt", 150)),
        min_coding_prob=float(cds_cfg.get("min_coding_prob", 0.70)),
        allow_non_aug=bool(cds_cfg.get("allow_non_aug", False)),
        allow_partial_orfs=bool(cds_cfg.get("allow_partial_orfs", False)),
        td2_override_reference=bool(cds_cfg.get("td2_override_reference", False)),
        orfanage_gtf_path=orfanage_gtf,
        td2_pep_path=td2_pep,
        run_external_subprocesses=False,
    )

    if prepare_external_only:
        return target_gtf, cds_df, pd.DataFrame()

    struct_df = classify_transcriptome_structure(
        target_gtf=target_gtf,
        guide_gtf=guide,
        catalog_gtf=catalog,
        fasta_path=fasta_path(cfg),
        short_digests=sr_digests,
        peak_catalog=peak_cat,
        annotate_gtf_attrs=True,
    )
    return target_gtf, cds_df, struct_df


def cmd_jcc_surgery(args: argparse.Namespace) -> int:
    cfg, rows, conds = _load_resolved_and_samples(args.configfile)
    s_cfg = module_config(cfg, "posthoc_surgery")
    sr_rows = short_rna_samples(rows)
    sr_digests = _lazy_digests(Path(args.digest_dir), sr_rows)

    bias_dir = Path(args.bias_dir)
    bias_models: Dict[str, FragmentBiasModel] = {}
    for r in sr_rows:
        sid = r["sample_id"]
        bp = bias_dir / f"{sid}.bias_model.npz"
        if bp.exists():
            bias_models[sid] = _load_bias_model_compat(bp)

    jcc_dir = Path(args.stage1_jcc_dir)
    coh_df = pd.read_csv(jcc_dir / "cohort.gene_jcc.tsv", sep="\t")
    sample_junc_dfs: Dict[str, pd.DataFrame] = {}
    for r in sr_rows:
        sid = r["sample_id"]
        jp = jcc_dir / "samples" / f"{sid}.junction_jcc.tsv"
        if jp.exists():
            sample_junc_dfs[sid] = pd.read_csv(jp, sep="\t")

    peak_cat = (
        EndPeakCatalog.load_json(args.peaks_json)
        if (args.peaks_json and Path(args.peaks_json).exists())
        else None
    )
    cat_p = catalog_gtf_path(cfg)
    catalog = load_gtf(cat_p) if (cat_p and Path(cat_p).exists()) else None
    guide = (
        load_gtf(args.guide_gtf)
        if (args.guide_gtf and Path(args.guide_gtf).exists())
        else None
    )

    tg = load_gtf(args.gtf)
    if module_enabled(cfg, "posthoc_surgery"):
        refined, audit_df = run_jcc_guided_posthoc_surgery(
            gtf=tg,
            fasta_path=fasta_path(cfg),
            digests=sr_digests,
            bias_models=bias_models,
            stage1_cohort_gene_df=coh_df,
            stage1_sample_junc_dfs=sample_junc_dfs,
            sample_conditions=conds,
            peak_catalog=peak_cat,
            catalog_gtf=catalog,
            jcc_trigger_threshold=float(s_cfg.get("jcc_trigger_threshold", 0.20)),
            quant_gap_threshold=float(s_cfg.get("quant_gap_threshold", 0.12)),
            pelt_penalty=float(s_cfg.get("pelt_penalty", 12.0)),
            min_step_drop_ratio=float(s_cfg.get("min_step_drop_ratio", 4.0)),
            min_tail_trim_bp=int(s_cfg.get("min_tail_trim_bp", 75)),
            ghost_junc_z_cutoff=float(s_cfg.get("ghost_junc_z_cutoff", -3.0)),
            starved_junc_z_cutoff=float(s_cfg.get("starved_junc_z_cutoff", 3.0)),
            defuse_readthrough=bool(s_cfg.get("defuse_readthrough", True)),
            rescue_missing_catalog_sjs=bool(s_cfg.get("rescue_missing_catalog_sjs", True)),
            novel_sj_rescue_frac=float(s_cfg.get("novel_sj_rescue_frac", 0.15)),
            require_monotonic_jcc=bool(s_cfg.get("require_monotonic_jcc", True)),
        )
    else:
        refined, audit_df = tg, pd.DataFrame()

    refined, cds_df, struct_df = _run_cds_and_structural_qc(
        cfg=cfg,
        target_gtf=refined,
        guide=guide,
        catalog=catalog,
        sr_digests=sr_digests,
        peak_cat=peak_cat,
        prepare_external_only=args.prepare_external_cds,
    )

    refined.write_gtf(args.out_gtf, emit_utrs=not args.prepare_external_cds)
    Path(args.out_audit).parent.mkdir(parents=True, exist_ok=True)
    audit_df.to_csv(args.out_audit, sep="\t", index=False)

    if args.out_orfanage_templates:
        write_coding_template_gtf(args.out_orfanage_templates, guide, catalog)
    if args.out_td2_fasta:
        cds_cfg = (cfg.get("modules") or {}).get("cds_calling") or {}
        export_cdsless_transcripts_fasta(
            refined,
            fasta_path=fasta_path(cfg),
            output_fasta=args.out_td2_fasta,
            guide_gtf=guide,
            catalog_gtf=catalog,
            override_reference=bool(cds_cfg.get("td2_override_reference", False)),
        )
    if args.out_cds_audit:
        Path(args.out_cds_audit).parent.mkdir(parents=True, exist_ok=True)
        cds_df.to_csv(args.out_cds_audit, sep="\t", index=False)
    if args.out_structural_qc:
        Path(args.out_structural_qc).parent.mkdir(parents=True, exist_ok=True)
        struct_df.to_csv(args.out_structural_qc, sep="\t", index=False)
    return 0


def cmd_prepare_td2_fasta(args: argparse.Namespace) -> int:
    """Import `ORFanage` CDSs onto query GTF and export remaining eligible CDS-less transcripts to FASTA for `TD2`."""
    cfg, _, _ = _load_resolved_and_samples(args.configfile)
    cat_p = catalog_gtf_path(cfg)
    catalog = load_gtf(cat_p) if (cat_p and Path(cat_p).exists()) else None
    guide = (
        load_gtf(args.guide_gtf)
        if (args.guide_gtf and Path(args.guide_gtf).exists())
        else None
    )
    tg = load_gtf(args.gtf)
    fa_p = fasta_path(cfg)
    if args.orfanage_gtf and Path(args.orfanage_gtf).exists():
        fa = pyfaidx.Fasta(str(fa_p), as_raw=True, sequence_always_upper=True)
        try:
            apply_orfanage_cds_gtf(tg, args.orfanage_gtf, fasta=fa)
        finally:
            fa.close()

    cds_cfg = (cfg.get("modules") or {}).get("cds_calling") or {}
    export_cdsless_transcripts_fasta(
        tg,
        fasta_path=fa_p,
        output_fasta=args.out_td2_fasta,
        guide_gtf=guide,
        catalog_gtf=catalog,
        override_reference=bool(cds_cfg.get("td2_override_reference", False)),
    )
    return 0


def cmd_finalize_stage2(args: argparse.Namespace) -> int:
    """Merge external `ORFanage` / `TD2` CDS calls and emit final SQANTI3 structural classification & final GTF."""
    cfg, rows, _ = _load_resolved_and_samples(args.configfile)
    sr_digests = _lazy_digests(Path(args.digest_dir), short_rna_samples(rows))
    peak_cat = (
        EndPeakCatalog.load_json(args.peaks_json)
        if (args.peaks_json and Path(args.peaks_json).exists())
        else None
    )
    cat_p = catalog_gtf_path(cfg)
    catalog = load_gtf(cat_p) if (cat_p and Path(cat_p).exists()) else None
    guide = (
        load_gtf(args.guide_gtf)
        if (args.guide_gtf and Path(args.guide_gtf).exists())
        else None
    )
    tg = load_gtf(args.gtf)
    final_gtf, cds_df, struct_df = _run_cds_and_structural_qc(
        cfg=cfg,
        target_gtf=tg,
        guide=guide,
        catalog=catalog,
        sr_digests=sr_digests,
        peak_cat=peak_cat,
        orfanage_gtf=args.orfanage_gtf,
        td2_pep=args.td2_pep,
        prepare_external_only=False,
    )
    final_gtf.write_gtf(args.out_gtf, emit_utrs=True)
    Path(args.out_cds_audit).parent.mkdir(parents=True, exist_ok=True)
    cds_df.to_csv(args.out_cds_audit, sep="\t", index=False)
    Path(args.out_structural_qc).parent.mkdir(parents=True, exist_ok=True)
    struct_df.to_csv(args.out_structural_qc, sep="\t", index=False)
    return 0


def cmd_trim_reference(args: argparse.Namespace) -> int:
    """Execute strict 1-to-1 multi-modal power-gated terminal trimming (`route: trim_reference`)."""
    cfg, rows, conds = _load_resolved_and_samples(args.configfile)
    t_cfg = module_config(cfg, "terminal_trimming")
    p_cfg = module_config(cfg, "pruning")

    sr_rows = short_rna_samples(rows)
    lr_rows = long_rna_samples(rows)
    e5_rows = end_5p_samples(rows)
    e3_rows = end_3p_samples(rows)

    digest_dir = Path(args.digest_dir)
    sr_digests = _lazy_digests(digest_dir, sr_rows)
    lr_digests = _lazy_digests(digest_dir, lr_rows)
    peak_cat = (
        EndPeakCatalog.load_json(args.peaks_json)
        if (args.peaks_json and Path(args.peaks_json).exists())
        else None
    )

    orig_gtf = load_gtf(args.gtf)
    if bool(t_cfg.get("enabled", True)):
        trimmed_gtf, audit_df = trim_reference_transcriptome(
            gtf=orig_gtf,
            fasta_path=fasta_path(cfg),
            sample_conditions=conds,
            short_digests=sr_digests,
            long_digests=lr_digests,
            peak_catalog=peak_cat,
            end_5p_sample_ids=[r["sample_id"] for r in e5_rows],
            end_3p_sample_ids=[r["sample_id"] for r in e3_rows],
            long_rna_sample_ids=[r["sample_id"] for r in lr_rows],
            ends=str(t_cfg.get("ends", "auto")),
            allow_extension=bool(t_cfg.get("allow_extension", False)),
            min_end_seq_reads=int(t_cfg.get("min_end_seq_reads", 25)),
            min_lr_end_reads=int(t_cfg.get("min_lr_end_reads", 10)),
            min_proximal_sr_depth=float(t_cfg.get("min_proximal_sr_depth", 20.0)),
            min_proximal_lr_depth=float(t_cfg.get("min_proximal_lr_depth", 10.0)),
            min_trim_bp=int(t_cfg.get("min_trim_bp", 75)),
            min_peak_trim_bp=int(t_cfg.get("min_peak_trim_bp", 25)),
            min_retained_terminal_bp=int(t_cfg.get("min_retained_terminal_bp", 35)),
            min_distal_peak_usage=float(t_cfg.get("min_distal_peak_usage", 0.15)),
            min_step_drop_ratio=float(t_cfg.get("min_step_drop_ratio", 4.0)),
            pelt_penalty=float(t_cfg.get("pelt_penalty", 12.0)),
            short_read_utr_guard=bool(t_cfg.get("short_read_utr_guard", True)),
            short_read_utr_guard_ratio=float(t_cfg.get("short_read_utr_guard_ratio", 0.35)),
            exon_bin_size_bp=int(p_cfg.get("exon_bin_size_bp", t_cfg.get("exon_bin_size_bp", 100))),
            intron_bin_size_bp=int(p_cfg.get("intron_bin_size_bp", t_cfg.get("intron_bin_size_bp", 300))),
            fdr=float(p_cfg.get("fdr", t_cfg.get("fdr", 0.05))),
            coverage_floor=float(p_cfg.get("coverage_floor", t_cfg.get("coverage_floor", 2.0))),
            intronic_mad_factor=float(
                p_cfg.get("intronic_mad_factor", t_cfg.get("intronic_mad_factor", 1.5))
            ),
        )
    else:
        trimmed_gtf = orig_gtf
        audit_df = pd.DataFrame()

    # Keep all original CDSs strictly intact (`cds_calling.enabled` defaults to false on trim_reference)
    cfg_no_ab_initio = dict(cfg)
    mods_copy = dict(cfg.get("modules") or {})
    cds_copy = dict(mods_copy.get("cds_calling") or {})
    cds_copy.setdefault("enabled", False)
    cds_copy["ab_initio_novel"] = False
    mods_copy["cds_calling"] = cds_copy
    cfg_no_ab_initio["modules"] = mods_copy

    trimmed_gtf, cds_df, struct_df = _run_cds_and_structural_qc(
        cfg=cfg_no_ab_initio,
        target_gtf=trimmed_gtf,
        guide=orig_gtf,
        catalog=None,
        sr_digests=sr_digests,
        peak_cat=peak_cat,
        prepare_external_only=False,
    )

    trimmed_gtf.write_gtf(args.out_gtf, emit_utrs=True)
    Path(args.out_audit).parent.mkdir(parents=True, exist_ok=True)
    audit_df.to_csv(args.out_audit, sep="\t", index=False)
    if args.out_cds_audit:
        Path(args.out_cds_audit).parent.mkdir(parents=True, exist_ok=True)
        cds_df.to_csv(args.out_cds_audit, sep="\t", index=False)
    if args.out_structural_qc:
        Path(args.out_structural_qc).parent.mkdir(parents=True, exist_ok=True)
        struct_df.to_csv(args.out_structural_qc, sep="\t", index=False)
    return 0


def cmd_report_trajectory(args: argparse.Namespace) -> int:
    g0 = load_gtf(args.stage0_gtf)
    g2 = load_gtf(args.stage2_gtf)

    has_1 = bool(
        args.stage1_gtf
        and args.stage1_jcc
        and Path(args.stage1_gtf).exists()
        and Path(args.stage1_jcc).exists()
    )
    has_1a = bool(
        has_1
        and args.stage1a_gtf
        and args.stage1a_jcc
        and Path(args.stage1a_gtf).exists()
        and Path(args.stage1a_jcc).exists()
    )
    if has_1a:
        g1a = load_gtf(args.stage1a_gtf)
        g1 = load_gtf(args.stage1_gtf)
        stage_tsvs = [
            ("stage0", "Stage 0: Initial Reference", args.stage0_jcc),
            ("stage1a", "Stage 1a: Pruned Reference", args.stage1a_jcc),
            ("stage1", "Stage 1b: Pruned + StringTie3", args.stage1_jcc),
            ("stage2", "Stage 2: JCC-Refined Final", args.stage2_jcc),
        ]
        stage_counts = {
            "stage0": (g0.n_genes, g0.n_transcripts),
            "stage1a": (g1a.n_genes, g1a.n_transcripts),
            "stage1": (g1.n_genes, g1.n_transcripts),
            "stage2": (g2.n_genes, g2.n_transcripts),
        }
    elif has_1:
        g1 = load_gtf(args.stage1_gtf)
        if args.route == "prune_reference":
            s1_label = "Stage 1: Pruned Reference"
        elif args.route == "prune_then_augment":
            s1_label = "Stage 1: Pruned + StringTie3"
        else:
            s1_label = "Stage 1: StringTie3 Augmented"
        stage_tsvs = [
            ("stage0", "Stage 0: Initial Reference", args.stage0_jcc),
            ("stage1", s1_label, args.stage1_jcc),
            ("stage2", "Stage 2: JCC-Refined Final", args.stage2_jcc),
        ]
        stage_counts = {
            "stage0": (g0.n_genes, g0.n_transcripts),
            "stage1": (g1.n_genes, g1.n_transcripts),
            "stage2": (g2.n_genes, g2.n_transcripts),
        }
    else:
        s2_label = (
            "Final: Trimmed Reference"
            if args.route == "trim_reference"
            else "Stage 2: Final Cleaned"
        )
        stage_tsvs = [
            ("stage0", "Stage 0: Initial Reference", args.stage0_jcc),
            ("stage2", s2_label, args.stage2_jcc),
        ]
        stage_counts = {
            "stage0": (g0.n_genes, g0.n_transcripts),
            "stage2": (g2.n_genes, g2.n_transcripts),
        }

    summarize_jcc_trajectory(
        stage_cohort_tsvs=stage_tsvs,
        stage_gtf_counts=stage_counts,
        output_summary_tsv=args.out_summary,
        output_gene_trajectory_tsv=args.out_genes,
        output_plot_png=args.out_plot,
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="annotcleaner")
    sub = parser.add_subparsers(dest="subcommand", required=True)

    p_norm = sub.add_parser("normalize-reference")
    p_norm.add_argument("--gtf", required=True)
    p_norm.add_argument("--output", required=True)

    p_jbed = sub.add_parser("gtf-to-junc-bed")
    p_jbed.add_argument("--gtf", required=True)
    p_jbed.add_argument("--output", required=True)

    p_dig = sub.add_parser("bam-digest")
    p_dig.add_argument("--bam", required=True)
    p_dig.add_argument("--sample-id", required=True)
    p_dig.add_argument("--strandedness", default="auto")
    p_dig.add_argument("--out-npz", required=True)
    p_dig.add_argument("--out-sj", default=None)
    p_dig.add_argument("--no-ends", action="store_true")
    p_dig.add_argument("-t", "--threads", type=int, default=4)

    p_ends = sub.add_parser("call-ends")
    p_ends.add_argument("--configfile", required=True)
    p_ends.add_argument("--gtf", required=True)
    p_ends.add_argument("--digest-dir", required=True)
    p_ends.add_argument("--out-catalog-json", required=True)
    p_ends.add_argument("--out-peaks-tsv", required=True)
    p_ends.add_argument("--out-ptf", required=True)
    p_ends.add_argument("--out-features-gtf", required=True)
    p_ends.add_argument("--coord-bam-dir", default=None)

    p_prn = sub.add_parser("prune-stage1")
    p_prn.add_argument("--configfile", required=True)
    p_prn.add_argument("--gtf", required=True)
    p_prn.add_argument("--digest-dir", required=True)
    p_prn.add_argument("--out-gtf", required=True)
    p_prn.add_argument("--out-active-gtf", default=None)
    p_prn.add_argument("--out-audit", required=True)
    p_prn.add_argument("--out-bins", default=None)
    p_prn.add_argument("--peaks-json", default=None)
    p_prn.add_argument("--protect-guides", action="store_true")

    p_mrg = sub.add_parser("merge-assemblies")
    p_mrg.add_argument("--configfile", required=True)
    p_mrg.add_argument("--unit-gtfs", nargs="+", required=True)
    p_mrg.add_argument("--guide-gtf", default=None)
    p_mrg.add_argument("--digest-dir", default=None)
    p_mrg.add_argument("--out-gtf", required=True)
    p_mrg.add_argument("--out-merge-report", required=True)
    p_mrg.add_argument("--out-audit", default=None)
    p_mrg.add_argument("--peaks-json", default=None)
    p_mrg.add_argument("--preguide-only", action="store_true")

    p_jcc = sub.add_parser("jcc-eval")
    p_jcc.add_argument("--configfile", required=True)
    p_jcc.add_argument("--stage", required=True)
    p_jcc.add_argument("--gtf", required=True)
    p_jcc.add_argument("--manifest", required=True)
    p_jcc.add_argument("--outdir", required=True)
    p_jcc.add_argument("--save-bias-dir", default=None)
    p_jcc.add_argument("--coord-bam-dir", default=None)
    p_jcc.add_argument("-t", "--threads", type=int, default=4)

    p_srg = sub.add_parser("jcc-surgery")
    p_srg.add_argument("--configfile", required=True)
    p_srg.add_argument("--gtf", required=True)
    p_srg.add_argument("--guide-gtf", default=None)
    p_srg.add_argument("--digest-dir", required=True)
    p_srg.add_argument("--bias-dir", required=True)
    p_srg.add_argument("--stage1-jcc-dir", required=True)
    p_srg.add_argument("--out-gtf", required=True)
    p_srg.add_argument("--out-audit", required=True)
    p_srg.add_argument("--out-cds-audit", default=None)
    p_srg.add_argument("--out-structural-qc", default=None)
    p_srg.add_argument("--out-orfanage-templates", default=None)
    p_srg.add_argument("--out-td2-fasta", default=None)
    p_srg.add_argument("--prepare-external-cds", action="store_true")
    p_srg.add_argument("--peaks-json", default=None)

    p_ptd = sub.add_parser("prepare-td2-fasta")
    p_ptd.add_argument("--configfile", required=True)
    p_ptd.add_argument("--gtf", required=True)
    p_ptd.add_argument("--guide-gtf", default=None)
    p_ptd.add_argument("--orfanage-gtf", default=None)
    p_ptd.add_argument("--out-td2-fasta", required=True)

    p_fin = sub.add_parser("finalize-stage2")
    p_fin.add_argument("--configfile", required=True)
    p_fin.add_argument("--gtf", required=True)
    p_fin.add_argument("--guide-gtf", default=None)
    p_fin.add_argument("--digest-dir", required=True)
    p_fin.add_argument("--peaks-json", default=None)
    p_fin.add_argument("--orfanage-gtf", default=None)
    p_fin.add_argument("--td2-pep", default=None)
    p_fin.add_argument("--out-gtf", required=True)
    p_fin.add_argument("--out-cds-audit", required=True)
    p_fin.add_argument("--out-structural-qc", required=True)

    p_trm = sub.add_parser("trim-reference")
    p_trm.add_argument("--configfile", required=True)
    p_trm.add_argument("--gtf", required=True)
    p_trm.add_argument("--digest-dir", required=True)
    p_trm.add_argument("--out-gtf", required=True)
    p_trm.add_argument("--out-audit", required=True)
    p_trm.add_argument("--out-cds-audit", default=None)
    p_trm.add_argument("--out-structural-qc", default=None)
    p_trm.add_argument("--peaks-json", default=None)

    p_rep = sub.add_parser("report-trajectory")
    p_rep.add_argument("--stage0-gtf", required=True)
    p_rep.add_argument("--stage0-jcc", required=True)
    p_rep.add_argument("--stage1a-gtf", default=None)
    p_rep.add_argument("--stage1a-jcc", default=None)
    p_rep.add_argument("--stage1-gtf", default=None)
    p_rep.add_argument("--stage1-jcc", default=None)
    p_rep.add_argument("--stage2-gtf", required=True)
    p_rep.add_argument("--stage2-jcc", required=True)
    p_rep.add_argument("--route", required=True)
    p_rep.add_argument("--out-summary", required=True)
    p_rep.add_argument("--out-genes", required=True)
    p_rep.add_argument("--out-plot", required=True)

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    dispatch = {
        "normalize-reference": cmd_normalize_reference,
        "gtf-to-junc-bed": cmd_gtf_to_junc_bed,
        "bam-digest": cmd_bam_digest,
        "call-ends": cmd_call_ends,
        "prune-stage1": cmd_prune_stage1,
        "merge-assemblies": cmd_merge_assemblies,
        "jcc-eval": cmd_jcc_eval,
        "jcc-surgery": cmd_jcc_surgery,
        "prepare-td2-fasta": cmd_prepare_td2_fasta,
        "finalize-stage2": cmd_finalize_stage2,
        "trim-reference": cmd_trim_reference,
        "report-trajectory": cmd_report_trajectory,
    }
    return dispatch[args.subcommand](args)


if __name__ == "__main__":
    raise SystemExit(main())
