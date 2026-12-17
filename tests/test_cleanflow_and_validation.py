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


def test_cleanflow_self_contained_in_snakedeploy_workspace_without_workflow_dir(tmp_path: Path):
    """Replicate a `snakedeploy deploy-workflow` workspace containing ONLY `config/` (no `workflow/`)
    and empty PYTHONPATH, verifying `cleanflow.py` runs end-to-end and matches `workflow/lib/validation.py`.
    """
    import os
    import subprocess
    import sys

    ws = tmp_path / "snakedeploy_ws"
    shutil.copytree(REPO_ROOT / "config", ws / "config")
    assert not (ws / "workflow").exists()

    clean_env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}

    def run_cf(*cf_args: str, check: bool = True) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, "config/bin/cleanflow.py", *cf_args],
            cwd=str(ws),
            env=clean_env,
            capture_output=True,
            text=True,
            check=check,
        )

    assert "augment_reference" in run_cf("list", "routes").stdout
    run_cf(
        "init-run",
        "--route",
        "augment_reference",
        "--recipe",
        "clean_lr_or_mix",
        "--genome",
        "hg38",
        "--run-name",
        "mabin_sd",
        "--overwrite",
    )
    run_cf("add-tool", "sra_tools", "--skip-existing")
    run_cf("activate-run", "mabin_sd")

    # Blank reference paths -> must fail cleanly with validation error, NEVER ImportError!
    bad = run_cf("validate", check=False)
    assert bad.returncode == 1
    assert "ImportError" not in bad.stderr
    assert "reference.fasta is required" in bad.stderr

    # Populate valid SRA + reference config
    fa = ws / "genome.fa"
    gtf = ws / "mane.gtf"
    cat = ws / "gencode.gtf"
    for p in (fa, gtf, cat):
        p.write_text("placeholder\n", encoding="utf-8")

    (ws / "config/references/hg38.yaml").write_text(
        yaml.safe_dump(
            {
                "reference": {
                    "name": "hg38",
                    "fasta": str(fa),
                    "gtf": str(gtf),
                    "catalog_gtf": str(cat),
                    "indexes": {"star": None, "minimap2": None},
                }
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    (ws / "config/samples/mabin_sd.tsv").write_text(
        "sample_id\tunit_id\tcondition\tassay_role\tpair_group\tsra_id\tsra_layout\tstrandedness\tlong_read_preset\n"
        "DMSO_sr\tL001\tDMSO\tshort_rna\tDMSO\tSRR32329130\tpaired\treverse\tauto\n"
        "SMG1i_sr\tL001\tSMG1i\tshort_rna\tSMG1i\tSRR32329126\tpaired\treverse\tauto\n"
        "DMSO_lr\tL001\tDMSO\tlong_rna\tDMSO\tSRR32329125\tsingle\tunstranded\tsplice\n"
        "SMG1i_lr\tL001\tSMG1i\tlong_rna\tSMG1i\tSRR32329124\tsingle\tunstranded\tsplice\n",
        encoding="utf-8",
    )

    exp = run_cf("explain")
    assert "mix_DMSO_sr__DMSO_lr(mixed)" in exp.stdout
    assert "4 SRA unit(s)" in exp.stdout
    assert "twopassMode" in run_cf("explain", "tool", "star").stdout
    assert "trimming:" in run_cf("explain", "trimming").stdout
    assert "reference:" in run_cf("explain", "reference").stdout

    ok = run_cf("validate")
    assert "OK: Validated config/runs/mabin_sd.yaml" in ok.stdout

    # Parity check between cleanflow standalone validation and workflow/lib/validation.py
    cf = _load_cleanflow()
    cf_resolved = cf.resolve_config(ws / "config/config.yaml")
    lib_resolved = resolve_config(ws / "config/config.yaml")
    cf_rows, cf_fields = cf.load_samples(cf_resolved["samples"], ws)
    lib_rows, lib_fields = load_samples(lib_resolved["samples"], ws)
    assert cf.validate_resolved_config(cf_resolved, cf_rows, cf_fields) == validate_resolved_config(
        lib_resolved, lib_rows, lib_fields
    )

    cf_resolved["modules"]["alignment"]["splice_guide_source"] = "bad_src"
    lib_resolved["modules"]["alignment"]["splice_guide_source"] = "bad_src"
    assert cf.validate_resolved_config(cf_resolved, cf_rows, cf_fields) == validate_resolved_config(
        lib_resolved, lib_rows, lib_fields
    )
