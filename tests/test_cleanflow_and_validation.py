from __future__ import annotations

import importlib.util
from pathlib import Path
import shutil

import pytest
import yaml

from config import resolve_config
from samples import load_samples, plan_stringtie_units
from validation import validate_resolved_config


REPO_ROOT = Path(__file__).resolve().parents[1]
CLEANFLOW_PATH = REPO_ROOT / "config" / "bin" / "cleanflow.py"


def _load_cleanflow():
    spec = importlib.util.spec_from_file_location("cleanflow", CLEANFLOW_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_cleanflow_init_explain_validate_and_pairing(tmp_path: Path, capsys):
    cf = _load_cleanflow()
    proj = tmp_path / "proj"
    cfg_dir = proj / "config"
    shutil.copytree(REPO_ROOT / "config" / "_catalog", cfg_dir / "_catalog")

    assert cf.main(["list", "routes"]) == 0
    out_routes = capsys.readouterr().out
    assert "prune_reference" in out_routes
    assert "augment_reference" in out_routes

    assert (
        cf.main(
            [
                "init-run",
                "--route",
                "augment_reference",
                "--recipe",
                "clean_multimodal",
                "--genome",
                "hg38",
                "--run-name",
                "demo_aug",
                "--config-dir",
                str(cfg_dir),
            ]
        )
        == 0
    )
    capsys.readouterr()

    # Populate valid dummy FASTA/GTF/BAM paths
    fa = proj / "genome.fa"
    gtf = proj / "mane.gtf"
    cat_gtf = proj / "gencode.gtf"
    b_sr1 = proj / "sr1.bam"
    b_sr2 = proj / "sr2.bam"
    b_lr1 = proj / "lr1.bam"
    b_3p = proj / "quantseq.bam"
    for p in (fa, gtf, cat_gtf, b_sr1, b_sr2, b_lr1, b_3p):
        p.write_text("placeholder\n", encoding="utf-8")

    ref_yaml = cfg_dir / "references" / "hg38.yaml"
    ref_yaml.write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(fa),
                    "gtf": str(gtf),
                    "catalog_gtf": str(cat_gtf),
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )

    samp_tsv = cfg_dir / "samples" / "demo_aug.tsv"
    samp_tsv.write_text(
        "sample_id\tcondition\tassay_role\tpair_group\tbam\tfastq_1\tfastq_2\tsj_tab\tstrandedness\n"
        f"SR_1\tWT\tshort_rna\tG1\t{b_sr1}\t\t\t\treverse\n"
        f"SR_2\tWT\tshort_rna\tG2\t{b_sr2}\t\t\t\treverse\n"
        f"LR_1\tWT\tlong_rna\tG1\t{b_lr1}\t\t\t\tforward\n"
        f"END3_1\tWT\tend_3p\t\t{b_3p}\t\t\t\tforward\n",
        encoding="utf-8",
    )

    ptr = cfg_dir / "config.yaml"
    assert cf.main(["validate", "--configfile", str(ptr)]) == 0
    val_out = capsys.readouterr().out
    assert "OK: Validated" in val_out

    assert cf.main(["explain", "--configfile", str(ptr)]) == 0
    exp_out = capsys.readouterr().out
    assert "mix_SR_1__LR_1(mixed)" in exp_out
    assert "SR_2(short)" in exp_out

    resolved = resolve_config(ptr)
    rows, fields = load_samples(resolved["samples"], proj)
    errs, warns = validate_resolved_config(resolved, rows, fields)
    assert errs == []
    assert warns == []
    units = plan_stringtie_units(resolved, rows)
    assert [u["kind"] for u in units] == ["mixed", "short"]


def test_cleanflow_route_a_validation_catches_errors(tmp_path: Path):
    cf = _load_cleanflow()
    proj = tmp_path / "proj_a"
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
                "demo_prune",
                "--config-dir",
                str(cfg_dir),
            ]
        )
        == 0
    )

    # Leave reference.fasta and reference.gtf blank -> must report errors
    resolved = resolve_config(cfg_dir / "config.yaml")
    rows, fields = load_samples(resolved["samples"], proj)
    errs, _ = validate_resolved_config(resolved, rows, fields)
    assert any("reference.fasta is required" in e for e in errs)
    assert any("reference.gtf is required" in e for e in errs)

    # Also test invalid unexpressed_genes policy
    resolved["modules"]["pruning"]["unexpressed_genes"] = "bogus_policy"
    errs2, _ = validate_resolved_config(resolved, rows, fields)
    assert any("pruning.unexpressed_genes" in e for e in errs2)
