#!/usr/bin/env python3
"""Local configuration helper for AnnotationCleaner v2.

Materializes, activates, adds tools to, explains, and validates editable configuration
files from config/_catalog/.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
from typing import Any

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None


def require_yaml() -> None:
    if yaml is None:
        raise SystemExit(
            "PyYAML is required. Install it in the active environment (e.g. conda install pyyaml)."
        )


def script_paths(config_root_override: Path | None = None) -> tuple[Path, Path, Path]:
    if config_root_override is not None:
        config_root = config_root_override.resolve()
    else:
        config_root = Path(__file__).resolve().parents[1]
    return config_root.parent, config_root, config_root / "_catalog"


def _ensure_lib_on_path() -> Path:
    lib_dir = Path(__file__).resolve().parents[2] / "workflow" / "lib"
    if str(lib_dir) not in sys.path:
        sys.path.insert(0, str(lib_dir))
    return lib_dir


def load_yaml(path: str | Path) -> dict[str, Any]:
    require_yaml()
    yaml_path = Path(path)
    if not yaml_path.exists():
        raise FileNotFoundError(f"YAML file does not exist: {yaml_path}")
    with yaml_path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    if not isinstance(data, dict):
        raise ValueError(f"YAML file must contain a mapping at top level: {yaml_path}")
    return data


def display_path(path: Path, project_root: Path) -> str:
    try:
        return path.resolve().relative_to(project_root.resolve()).as_posix()
    except ValueError:
        return path.resolve().as_posix()


def catalog_manifest(catalog_root: Path | None = None) -> dict[str, Any]:
    cat = catalog_root or script_paths()[2]
    return load_yaml(cat / "manifest.yaml")


def route_entry(route: str, catalog_root: Path | None = None) -> dict[str, Any]:
    routes = catalog_manifest(catalog_root).get("routes", {})
    if route not in routes:
        raise ValueError(
            f"Unknown route '{route}'. Run: python config/bin/cleanflow.py list routes"
        )
    return routes[route]


def recipe_entry(
    route: str, recipe: str, catalog_root: Path | None = None
) -> dict[str, Any]:
    recipes = route_entry(route, catalog_root).get("recipes", {})
    if recipe not in recipes:
        raise ValueError(
            f"Unknown recipe '{recipe}' for route '{route}'. Run: "
            f"python config/bin/cleanflow.py list recipes --route {route}"
        )
    return recipes[recipe]


def render_template(text: str, replacements: dict[str, str]) -> str:
    for key, value in replacements.items():
        text = text.replace("{{" + key + "}}", value)
    return text


def materialize(
    source: Path,
    destination: Path,
    replacements: dict[str, str],
    overwrite: bool,
    skip_existing: bool,
) -> str:
    existed = destination.exists()
    if existed and not overwrite:
        if skip_existing:
            return f"skip   {destination}"
        raise FileExistsError(
            f"Refusing to overwrite existing file: {destination}. "
            "Use --skip-existing to keep it or --overwrite to replace it."
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(
        render_template(source.read_text(encoding="utf-8"), replacements),
        encoding="utf-8",
    )
    return f"{'update' if existed else 'create'} {destination}"


def write_active_pointer(config_root: Path, run_name: str) -> Path:
    pointer = config_root / "config.yaml"
    pointer.write_text(
        "# Active AnnotationCleaner run pointer.\n"
        "# Switch runs with: python config/bin/cleanflow.py activate-run <run-name>\n"
        f"run_config: config/runs/{run_name}.yaml\n",
        encoding="utf-8",
    )
    return pointer


def command_list(args: argparse.Namespace) -> int:
    if args.kind == "routes":
        for name, data in catalog_manifest().get("routes", {}).items():
            print(f"{name}\t{data.get('description', '')}")
        return 0
    if not args.route:
        raise ValueError("--route is required when listing recipes")
    for name, data in route_entry(args.route).get("recipes", {}).items():
        print(f"{name}\t{data.get('description', '')}")
    return 0


def command_init_run(args: argparse.Namespace) -> int:
    _, default_config_root, catalog_root = script_paths()
    config_root = (
        Path(args.config_dir).resolve() if args.config_dir else default_config_root
    )
    project_root = config_root.parent

    r_entry = route_entry(args.route, catalog_root)
    rec = recipe_entry(args.route, args.recipe, catalog_root)
    replacements = {
        "RUN_NAME": args.run_name,
        "GENOME": args.genome,
        "ROUTE": args.route,
        "RECIPE": args.recipe,
    }

    ref_source = catalog_root / "references" / f"{args.genome}.yaml"
    if not ref_source.exists():
        ref_source = catalog_root / "references" / "hg38.yaml"

    jobs: list[tuple[Path, Path, bool]] = [
        (
            catalog_root / rec["run_template"],
            config_root / "runs" / f"{args.run_name}.yaml",
            False,
        ),
        (
            catalog_root / rec["sample_template"],
            config_root / "samples" / f"{args.run_name}.tsv",
            False,
        ),
        (
            ref_source,
            config_root / "references" / f"{args.genome}.yaml",
            True,
        ),
    ]
    for tool_name in r_entry.get("toolbox", []):
        jobs.append(
            (
                catalog_root / "tools" / f"{tool_name}.yaml",
                config_root / "tools" / f"{tool_name}.yaml",
                True,
            )
        )

    missing_sources = [src for src, _, _ in jobs if not src.exists()]
    if missing_sources:
        raise FileNotFoundError(
            "Catalog files are missing: " + ", ".join(map(str, missing_sources))
        )
    conflicts = [
        dst for _, dst, is_shared in jobs if dst.exists() and not is_shared
    ]
    if conflicts and not (args.overwrite or args.skip_existing):
        raise FileExistsError(
            "Initialization would overwrite existing files:\n  "
            + "\n  ".join(display_path(p, project_root) for p in conflicts)
            + "\nUse --skip-existing to preserve them or --overwrite to replace them."
        )

    for src, dst, is_shared in jobs:
        status = materialize(
            src,
            dst,
            replacements,
            overwrite=args.overwrite,
            skip_existing=(args.skip_existing or is_shared),
        )
        print(f"{status[:6]} {display_path(dst, project_root)}")

    if not args.no_activate:
        ptr = write_active_pointer(config_root, args.run_name)
        print(f"active {display_path(ptr, project_root)} -> config/runs/{args.run_name}.yaml")

    print("\nEdit these files in order:")
    print(
        f"  1. config/samples/{args.run_name}.tsv - replace example samples and BAM, FASTQ, or SRA inputs"
    )
    print(
        f"  2. config/references/{args.genome}.yaml - set FASTA, reference GTF, optional catalog_gtf, and any ready index"
    )
    print(
        f"  3. config/runs/{args.run_name}.yaml - review modules, route settings, and resources"
    )
    print(
        "  4. Files in config/tools/ - adjust advanced tool behavior only when needed"
    )
    print("\nThen run:")
    print("  python config/bin/cleanflow.py explain")
    print("  python config/bin/cleanflow.py validate")
    print("  snakemake --configfile config/config.yaml --use-conda --cores 16")
    return 0


def command_add_tool(args: argparse.Namespace) -> int:
    _, default_config_root, catalog_root = script_paths()
    config_root = (
        Path(args.config_dir).resolve() if args.config_dir else default_config_root
    )
    project_root = config_root.parent
    source = catalog_root / "tools" / f"{args.tool}.yaml"
    if not source.exists():
        available = ", ".join(
            p.stem for p in sorted((catalog_root / "tools").glob("*.yaml"))
        )
        raise ValueError(f"Unknown catalog tool '{args.tool}'. Available: {available}")
    destination = config_root / "tools" / source.name
    status = materialize(
        source,
        destination,
        {},
        overwrite=args.overwrite,
        skip_existing=args.skip_existing,
    )
    print(f"{status[:6]} {display_path(destination, project_root)}")
    print(
        f"Review {display_path(destination, project_root)} before running the workflow."
    )
    return 0


def command_activate_run(args: argparse.Namespace) -> int:
    _, default_config_root, _ = script_paths()
    config_root = (
        Path(args.config_dir).resolve() if args.config_dir else default_config_root
    )
    project_root = config_root.parent
    run_file = config_root / "runs" / f"{args.run_name}.yaml"
    if not run_file.exists():
        raise FileNotFoundError(f"Run config does not exist: {run_file}")
    ptr = write_active_pointer(config_root, args.run_name)
    print(f"Activated {display_path(run_file, project_root)} in {display_path(ptr, project_root)}")
    return 0


def command_explain(args: argparse.Namespace) -> int:
    _ensure_lib_on_path()
    from config import module_enabled, resolve_config
    from params import effective_trimming_config
    from samples import (
        load_samples,
        long_align_samples,
        plan_stringtie_units,
        prealigned_bam_samples,
        sample_ids,
        short_align_samples,
        sra_units,
    )
    from validation import required_tools

    resolved = resolve_config(args.configfile)
    meta = resolved["_cleanflow"]
    project_root = Path(meta["project_root"])
    rows, _ = load_samples(resolved["samples"], project_root)

    if args.topic == "tool":
        if not args.name:
            raise ValueError("Specify a tool name: cleanflow.py explain tool <name>")
        tool_rel = meta["tool_files"].get(args.name)
        if not tool_rel:
            raise ValueError(
                f"Tool '{args.name}' is not present in {meta['config_root']}/tools/. "
                f"Add it with: python config/bin/cleanflow.py add-tool {args.name}"
            )
        tool_path = project_root / tool_rel
        print(f"# Tool file: {tool_rel}")
        print(tool_path.read_text(encoding="utf-8").rstrip())
        return 0

    if args.topic == "trimming" and "trimming" not in (resolved.get("modules") or {}):
        print(f"# Effective trimming settings (derived from {meta['run_config']}):")
        print(yaml.safe_dump({"trimming": effective_trimming_config(resolved)}, sort_keys=False).rstrip())
        return 0

    if args.topic and args.topic in (resolved.get("modules") or {}):
        print(f"# Module '{args.topic}' (defined in {meta['run_config']}):")
        print(yaml.safe_dump({args.topic: resolved["modules"][args.topic]}, sort_keys=False).rstrip())
        return 0

    if args.topic == "reference":
        print(f"# Reference (defined in {meta['reference_file']}):")
        print(yaml.safe_dump({"reference": resolved["reference"]}, sort_keys=False).rstrip())
        return 0

    if args.topic:
        raise ValueError(
            f"Unknown explain topic '{args.topic}'. Expected a module name, 'reference', or 'tool <name>'."
        )

    used_tools = required_tools(resolved, rows)
    inactive_tools = sorted(set(meta["tool_files"]) - set(used_tools))
    enabled_mods = [
        m
        for m, cfg in (resolved.get("modules") or {}).items()
        if (m == "alignment") or module_enabled(resolved, m)
    ]
    n_samples = len(sample_ids(rows))
    n_bam = len(prealigned_bam_samples(rows))
    n_sr_fq = len(short_align_samples(rows))
    n_lr_fq = len(long_align_samples(rows))
    n_sra = len(sra_units(rows))
    fq_label = "FASTQ/SRA" if n_sra else "FASTQ"
    sra_note = f", {n_sra} SRA unit(s)" if n_sra else ""

    print(f"Active pointer : {meta['configfile']}")
    print(f"Run config     : {meta['run_config']}")
    print(f"Route          : {resolved.get('route')}")
    print(
        f"Samples TSV    : {resolved.get('samples')} "
        f"({n_samples} samples / {len(rows)} unit rows: {n_bam} BAM, {n_sr_fq} short-read {fq_label}, {n_lr_fq} long-read {fq_label}{sra_note})"
    )
    print(f"Reference YAML : {meta['reference_file']}")
    print(f"Results dir    : {resolved.get('results_dir')}")
    print(f"Enabled modules: {', '.join(enabled_mods) if enabled_mods else '(none)'}")
    print(f"Active tools   : {', '.join(used_tools)}")
    if inactive_tools:
        print(f"Inactive tools : {', '.join(inactive_tools)}")
    if module_enabled(resolved, "assembly"):
        units = plan_stringtie_units(resolved, rows)
        summary = ", ".join(f"{u['unit_id']}({u['kind']})" for u in units)
        print(f"Assembly units : {summary}")
    return 0


def command_validate(args: argparse.Namespace) -> int:
    _ensure_lib_on_path()
    from config import resolve_config
    from samples import load_samples
    from validation import validate_resolved_config

    resolved = resolve_config(args.configfile)
    project_root = Path(resolved["_cleanflow"]["project_root"])
    rows, fields = load_samples(resolved["samples"], project_root)
    errors, warnings = validate_resolved_config(resolved, rows, sample_fields=fields)

    for w in warnings:
        print(f"WARNING: {w}")
    if errors:
        for e in errors:
            print(f"ERROR: {e}", file=sys.stderr)
        return 1
    print(
        f"OK: Validated {resolved['_cleanflow']['run_config']} "
        f"(route={resolved['route']}, samples={len(rows)})"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cleanflow.py",
        description="Initialize, activate, explain, and validate AnnotationCleaner v2 configurations.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_list = sub.add_parser("list", help="List available cleaning routes or recipes.")
    p_list.add_argument("kind", choices=["routes", "recipes"])
    p_list.add_argument("--route", default=None, help="Route name when listing recipes.")

    p_init = sub.add_parser("init-run", help="Materialize editable files for a new run.")
    p_init.add_argument("--route", required=True, help="Cleaning route (prune_reference or augment_reference).")
    p_init.add_argument("--recipe", required=True, help="Recipe name within the route.")
    p_init.add_argument("--genome", required=True, help="Reference genome slug (e.g. hg38).")
    p_init.add_argument("--run-name", required=True, help="Unique name for this run.")
    p_init.add_argument("--config-dir", default=None, help="Optional alternate config root directory.")
    init_mode = p_init.add_mutually_exclusive_group()
    init_mode.add_argument("--overwrite", action="store_true", help="Overwrite existing files.")
    init_mode.add_argument("--skip-existing", action="store_true", help="Keep existing run/sample files.")
    p_init.add_argument("--no-activate", action="store_true", help="Do not update config/config.yaml.")

    p_tool = sub.add_parser("add-tool", help="Materialize one catalog tool profile into config/tools/.")
    p_tool.add_argument("tool", help="Catalog tool profile name (e.g. sra_tools, cutadapt, orfanage).")
    p_tool.add_argument("--config-dir", default=None, help="Optional alternate config root directory.")
    tool_mode = p_tool.add_mutually_exclusive_group()
    tool_mode.add_argument("--overwrite", action="store_true", help="Overwrite an existing tool profile.")
    tool_mode.add_argument("--skip-existing", action="store_true", help="Keep an existing tool profile unchanged.")

    p_act = sub.add_parser("activate-run", help="Point config/config.yaml to an existing run.")
    p_act.add_argument("run_name", help="Run name under config/runs/<run_name>.yaml.")
    p_act.add_argument("--config-dir", default=None, help="Optional alternate config root directory.")

    p_exp = sub.add_parser("explain", help="Explain the active run, a module, or a tool profile.")
    p_exp.add_argument("topic", nargs="?", default=None, help="Optional module name, 'reference', or 'tool'.")
    p_exp.add_argument("name", nargs="?", default=None, help="Tool name when topic is 'tool'.")
    p_exp.add_argument("--configfile", default="config/config.yaml", help="Path to active pointer or run YAML.")

    p_val = sub.add_parser("validate", help="Validate the active configuration and sample sheet.")
    p_val.add_argument("--configfile", default="config/config.yaml", help="Path to active pointer or run YAML.")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "list":
        return command_list(args)
    if args.command == "init-run":
        return command_init_run(args)
    if args.command == "add-tool":
        return command_add_tool(args)
    if args.command == "activate-run":
        return command_activate_run(args)
    if args.command == "explain":
        return command_explain(args)
    if args.command == "validate":
        return command_validate(args)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
