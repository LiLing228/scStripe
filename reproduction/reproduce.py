#!/usr/bin/env python3
"""Run the local scStripe figure reproduction from a dataset configuration."""
import argparse
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace


PANELS = ("4", "5a", "5b", "5c", "6e", "6f")
PATH_KEYS = {
    "4": ("contacts_npz", "matrix_npz", "track_dir", "cell_map"),
    "5a": ("matrix", "metadata", "marker_reference"),
    "5b": ("scores", "metadata"),
    "5c": ("matrix", "metadata"),
    "6e": ("rna_10x", "metadata", "contact_metadata", "stripe_scores", "pairs_dir", "correlation_table"),
    "6f": ("rna_10x", "metadata", "gene_positions", "score_dir", "catalog_manifest", "reference_pairs"),
}
OPTIONAL_PATHS = {"cell_map", "marker_reference", "contact_metadata", "correlation_table",
                  "score_dir", "catalog_manifest", "reference_pairs"}
OUTPUTS = {
    "4": "figure4af.pdf", "5a": "figure5a_all_schemes.pdf",
    "5b": "figure5b_populations_cycle.pdf", "5c": "figure5c.pdf",
    "6e": "figure6e_combined.pdf",
}


def run_panel(panel, config, out, plots_only):
    if panel == "4":
        from panels import fig4
        fig4.run(config, out)
    elif panel in {"6e", "6f"}:
        if panel == "6e":
            from panels import fig6e as module
        else:
            from panels import fig6f as module
            if config.get("archive_sort", True) and platform.machine().lower() in {"x86_64", "amd64"}:
                key = "NPY_DISABLE_CPU_FEATURES"
                features = os.environ.get(key, "").replace(",", " ").split()
                features.extend(("AVX512F", "AVX512_SKX", "AVX512_ICL", "AVX2"))
                os.environ[key] = ",".join(dict.fromkeys(features))
        module.run(SimpleNamespace(**config), out)
    else:
        import pandas as pd
        from panels import fig5
        if panel == "5a":
            fig5.figure_a_nosub(config["matrix"], config["metadata"], out,
                                config["marker_reference"], config.get("celltypes"))
        elif panel == "5b":
            if plots_only:
                saved = fig5.sc.read_h5ad(out / "5b_stripe_embedding.h5ad", backed="r")
                try:
                    fig5.plot_figure_b(saved, out, stage_order=config.get("stage_order"))
                finally:
                    saved.file.close()
            else:
                md = fig5.metadata_table(config["metadata"])
                if "population_map" in config:
                    md["main_population"] = md["celltype"].map(config["population_map"]).fillna("Other")
                scores, md = fig5.score_table(config["scores"], md)
                fig5.figure_b(scores, md, out, min_features=config.get("min_features", 5000),
                              min_cells=config.get("min_cells", 500), stage_order=config.get("stage_order"))
        elif plots_only:
            ari = pd.read_csv(out / "5c_ari.tsv", sep="	").set_index("analysis")["ARI_all"]
            rna = fig5.sc.read_h5ad(out / "5c_rna_only_embedding.h5ad")
            joint = fig5.sc.read_h5ad(out / "5c_joint_embedding.h5ad")
            fig5.plot_figure_c(rna, joint, ari["RNA only"], ari["RNA + stripe"], out)
        else:
            fig5.figure_c(config["matrix"], config["metadata"], out,
                          min_features=config.get("min_features", 2500), min_cells=config.get("min_cells", 300),
                          skip_first_column=config.get("skip_first_column", True),
                          celltypes=config.get("celltypes"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    configs = parser.add_mutually_exclusive_group(required=True)
    configs.add_argument("--config", type=Path, help="Dataset JSON. Paths are relative to this file.")
    configs.add_argument("--demo", action="store_true", help="Generate and run a tiny synthetic dataset.")
    parser.add_argument("--panel", choices=("all", *PANELS), default="all")
    parser.add_argument("--output", type=Path, help="Default: results/ or demo_results/ with --demo.")
    parser.add_argument("--plots-only", action="store_true", help="Reuse saved inputs for 5b or 5c.")
    parser.add_argument("--check", action="store_true", help="Check configured input paths and exit.")
    args = parser.parse_args()
    if args.plots_only and args.panel not in ("5b", "5c"):
        parser.error("--plots-only requires --panel 5b or --panel 5c")
    root = (args.output or Path("demo_results" if args.demo else "results")).resolve()
    # The analysis processes keep temporary files and plotting caches under the run directory.
    cache = root / ".runtime"
    cache.mkdir(parents=True, exist_ok=True)
    for key in ("TMPDIR", "TMP", "TEMP", "MPLCONFIGDIR", "XDG_CACHE_HOME", "NUMBA_CACHE_DIR"):
        os.environ[key] = str(cache)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ["MPLBACKEND"] = "Agg"
    sys.dont_write_bytecode = True
    if args.demo:
        from demo import generate
        config_path = generate(root / "demo_inputs")
    else:
        config_path = args.config.resolve()
    data = json.loads(config_path.read_text(encoding="utf-8"))
    selected = PANELS if args.panel == "all" else (args.panel,)
    configs_by_panel = {}
    for panel in selected:
        if panel not in data:
            parser.error(f"Missing configuration section {panel!r} in {config_path}")
        cfg = dict(data[panel])
        out = root / f"figure{panel}"
        if args.plots_only:
            names = (("5b_stripe_embedding.h5ad", "5b_cell_coordinates.tsv") if panel == "5b"
                     else ("5c_rna_only_embedding.h5ad", "5c_joint_embedding.h5ad", "5c_ari.tsv"))
            for name in names:
                if not (out / name).is_file():
                    parser.error(f"Missing saved input: {out / name}")
        for key in PATH_KEYS[panel]:
            value = cfg.get(key)
            cfg[key] = (config_path.parent / value).resolve() if value else None
            if not args.plots_only:
                if cfg[key] is None and key not in OPTIONAL_PATHS:
                    parser.error(f"Panel {panel}: configure {key}")
                if cfg[key] is not None and not cfg[key].exists():
                    parser.error(f"Panel {panel}: {key} does not exist: {cfg[key]}")
        if panel == "6f":
            if cfg["score_dir"] is None and cfg["catalog_manifest"] is None:
                parser.error("Panel 6f needs score_dir or catalog_manifest")
            cfg.setdefault("window", 50000)
            cfg.setdefault("min_catalog_rows", 500)
            cfg.setdefault("min_intersection", 15)
        configs_by_panel[panel] = cfg
    if args.check:
        print(f"Inputs available for {', '.join(selected)}")
        return
    if args.panel == "all":
        # Run in separate interpreters so 6f's NumPy sorting setting cannot affect 6e.
        env = dict(os.environ, PYTHONHASHSEED="0")
        for panel in selected:
            subprocess.run([sys.executable, "-B", __file__, "--config", str(config_path),
                            "--output", str(root), "--panel", panel], env=env, check=True)
        return
    if font := data.get("arial_font"):
        font_path = (config_path.parent / font).resolve()
        if not font_path.is_file():
            parser.error(f"Font does not exist: {font_path}")
        os.environ["SCSTRIPE_ARIAL"] = str(font_path)
    cfg = configs_by_panel[args.panel]
    out = root / f"figure{args.panel}"
    out.mkdir(parents=True, exist_ok=True)
    (out / "run_config.json").write_text(json.dumps(
        {"config_file": str(config_path), "panel": args.panel, "plots_only": args.plots_only,
         "parameters": cfg}, default=str, indent=2, ensure_ascii=False), encoding="utf-8")
    run_panel(args.panel, cfg, out, args.plots_only)
    name = OUTPUTS.get(args.panel)
    if name is None:
        window = cfg["window"]
        name = f"UPSET/one_side/{window}/UPSET.gene_and_intervalOverlap.mode_one_side.window_{window}.pdf"
    result = out / name
    if not result.is_file():
        raise RuntimeError(f"Expected plot not generated: {result}")
    print(f"Saved {result}", flush=True)


if __name__ == "__main__":
    main()
