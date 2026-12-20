#!/usr/bin/env python3
"""Run Figures 4, 5a-c and 6e-g from public contact and RNA data."""
import argparse
import gzip
import re
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from check_environment import check_environment
from download_data import download, downloads, prepare_hires, validate_hires

HERE = Path(__file__).resolve().parent
FIGURE4 = HERE / "upstream/figure4"
GENCODE = ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/"
           "release_M19/gencode.vM19.annotation.gtf.gz")


def run(command):
    command = [str(arg) for arg in command]
    print("+", " ".join(command), flush=True)
    subprocess.run(command, check=True)


def configure(root):
    path = root / "public_config.json"
    if path.is_file():
        return path
    cfg = json.loads((HERE / "configs/hires.example.json").read_text())
    for section in cfg.values():
        if isinstance(section, dict):
            for key, value in section.items():
                if isinstance(value, str) and value.startswith("../data/"):
                    section[key] = str(root / value.removeprefix("../"))
    cfg["5c"]["skip_first_column"] = False
    cfg["6e"]["stripe_scores"] = str(root / "data/hires/upstream/figure6e_scores.tsv")
    cfg["6f"]["gene_positions"] = str(root / "data/hires/m19_RNA_gene_position.csv")
    path.write_text(json.dumps(cfg, indent=2) + "\n")
    return path


def check_m19(path):
    with gzip.open(path, "rt") as handle:
        header = handle.read(8192)
        if not re.search(r"\bM19\b", header) or "GRCm38" not in header or "\tgene\t" not in header:
            raise ValueError(f"Expected GENCODE mouse M19 comprehensive CHR GTF: {path}")
        while handle.read(1024 * 1024):
            pass  # Check gzip integrity through EOF.


def fetch_m19(data, source):
    target = data / "reference/gencode.vM19.annotation.gtf.gz"
    if source and not source.startswith("https://"):
        local = Path(source).expanduser().resolve(strict=True)
        if local.name != target.name:
            raise ValueError(f"Supply the original {target.name}")
        source = local.as_uri()
    try:
        download(source or GENCODE, target, validate=check_m19)
    except OSError as exc:
        raise RuntimeError("Cannot read GENCODE M19. Retry with --gencode pointing to the "
                           "same gencode.vM19.annotation.gtf.gz on disk or an HTTPS mirror. "
                           "See PUBLIC_REBUILD.md.") from exc


def fetch(root, dataset, jobs, upstream, cfg, gencode):
    data = root / "data"
    if dataset == "figure4":
        for uri, dest in downloads("fig4-tracks", data):
            download(uri, dest)
        run([upstream, "-B", FIGURE4 / "download_samples.py", "--jobs", jobs])
        return

    for uri, dest in downloads("hires", data):
        download(uri, dest)
    prepare_hires(data, "metadata")
    validate_hires(data / "hires", cfg["6e"]["celltype"])
    download("https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes",
             data / "reference/mm10.chrom.sizes")
    fetch_m19(data, gencode)
    for uri, dest in downloads("hires-all-contacts", data):
        download(uri, dest)


def prepare(root, cfg, dataset, upstream, jobs, converter):
    if dataset == "figure4":
        from download_data import prepare_tracks
        run([upstream, "-B", FIGURE4 / "make_inputs.py", root / "data/figure4", "--jobs", jobs])
        prepare_tracks(root / "data", converter)
    if dataset == "hires":
        import prepare_hires_public
        prepare_hires_public.prepare(root, cfg, upstream, jobs)


def plot(root, config, cfg, dataset, jobs, homer, rscript):
    output = root / "results"
    panels = ("4",) if dataset == "figure4" else ("5a", "5b", "5c", "6e", "6f")
    for panel in panels:
        run([sys.executable, "-B", HERE / "reproduce.py", "--config", config,
             "--panel", panel, "--output", output])
    if dataset == "hires":
        heatmap = (output / "figure6g/mode_one_side/ExprFilter_inCelltype" /
                   "motif_heatmap.distal_end.noCluster.ExprFilter_inCelltype."
                   "sigOnly_qLe0.05.GLOBALdedup.mode_one_side.window_50000.pdf")
        previous = heatmap.stat().st_mtime_ns if heatmap.is_file() else None
        run([sys.executable, "-B", HERE / "panels/fig6g.py",
             "--pairs-root", output / "figure6f", "--rna-10x", cfg["6f"]["rna_10x"],
             "--metadata", cfg["6f"]["metadata"], "--output-dir", output / "figure6g",
             "--threads", jobs, "--homer", homer, "--rscript", rscript])
        if (not heatmap.is_file() or not heatmap.stat().st_size
                or heatmap.stat().st_mtime_ns == previous):
            raise RuntimeError("6g did not produce a new expression-filtered PDF. "
                               "Check the HOMER logs and motif filtering messages.")
        print(f"Saved {heatmap}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("check", "download", "prepare", "plot", "all"))
    parser.add_argument("--dataset", choices=("all", "figure4", "hires"), default="all")
    parser.add_argument("--workdir", type=Path, default=Path("public_run"))
    parser.add_argument("--upstream-python", help="Python 3.10 with public scStripe and Cooler")
    parser.add_argument("--jobs", type=int, default=1, help="Workers or HOMER threads to allocate")
    parser.add_argument("--converter", default="bigWigToBedGraph")
    parser.add_argument("--homer", default="findMotifsGenome.pl")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--gencode", help="Local file or HTTPS mirror of gencode.vM19.annotation.gtf.gz")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    upstream = None
    if args.stage != "plot":
        upstream = shutil.which(args.upstream_python or "")
        if not upstream:
            parser.error("Specify --upstream-python for check, download, prepare, or all")
        upstream = os.path.abspath(upstream)  # Keep the virtualenv symlink, even when changing cwd.
    root = args.workdir.resolve()
    cache = root / ".runtime"
    cache.mkdir(parents=True, exist_ok=True)
    for key in ("TMPDIR", "TMP", "TEMP", "XDG_CACHE_HOME", "MPLCONFIGDIR", "NUMBA_CACHE_DIR", "JOBLIB_TEMP_FOLDER"):
        os.environ[key] = str(cache)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ.update(SCSTRIPE_BASE=str(root), SCSTRIPE_SCRATCH=str(cache), PYTHONHASHSEED="0")
    if args.stage in ("check", "all"):
        check_environment(args, upstream, cache)
        if args.stage == "check":
            return
    config = configure(root)
    cfg = json.loads(config.read_text())
    datasets = ("figure4", "hires") if args.dataset == "all" else (args.dataset,)
    for dataset in datasets:
        print(f"Starting {dataset}: {args.stage}", flush=True)
        if args.stage in ("download", "all"):
            fetch(root, dataset, args.jobs, upstream, cfg, args.gencode)
        if args.stage in ("prepare", "all"):
            prepare(root, cfg, dataset, upstream, args.jobs, args.converter)
        if args.stage in ("plot", "all"):
            plot(root, config, cfg, dataset, args.jobs, args.homer, args.rscript)


if __name__ == "__main__":
    main()
