#!/usr/bin/env python3
"""Run Figures 4, 5a-c and 6e-g from public contact and RNA data."""
import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from download_data import download, downloads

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


def fetch(root, dataset, jobs, upstream):
    data = root / "data"
    profiles = []
    if dataset in ("all", "hires"):
        profiles.extend(("hires", "hires-all-contacts"))
        download("https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes",
                 data / "reference/mm10.chrom.sizes")
        download(GENCODE, data / "reference/gencode.vM19.annotation.gtf.gz")
    if dataset in ("all", "figure4"):
        profiles.append("fig4-tracks")
        # The server downloader handles both direct GEO pairs and archived members,
        # and records the per-cell counts used for the 758-cell filter.
        run([upstream, "-B", FIGURE4 / "download_samples.py", "--jobs", jobs])
    for profile in profiles:
        for uri, dest in downloads(profile, data):
            download(uri, dest)


def prepare(root, cfg, dataset, upstream, jobs, converter):
    if dataset in ("all", "figure4"):
        from download_data import prepare_tracks
        run([upstream, "-B", FIGURE4 / "pipeline.py", "make-inputs", root / "data/figure4", "--jobs", jobs])
        prepare_tracks(root / "data", converter)
    if dataset in ("all", "hires"):
        import prepare_hires_public
        prepare_hires_public.prepare(root, cfg, upstream, jobs)


def plot(root, config, cfg, dataset, jobs, homer, rscript):
    output = root / "results"
    panels = {"figure4": ("4",), "hires": ("5a", "5b", "5c", "6e", "6f"),
              "all": ("4", "5a", "5b", "5c", "6e", "6f")}
    for panel in panels[dataset]:
        run([sys.executable, "-B", HERE / "reproduce.py", "--config", config,
             "--panel", panel, "--output", output])
    if dataset in ("all", "hires"):
        run([sys.executable, "-B", HERE / "panels/fig6g.py",
             "--pairs-root", output / "figure6f", "--rna-10x", cfg["6f"]["rna_10x"],
             "--metadata", cfg["6f"]["metadata"], "--output-dir", output / "figure6g",
             "--threads", jobs, "--homer", homer, "--rscript", rscript])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("download", "prepare", "plot", "all"))
    parser.add_argument("--dataset", choices=("all", "figure4", "hires"), default="all")
    parser.add_argument("--workdir", type=Path, default=Path("public_run"))
    parser.add_argument("--upstream-python", help="Python 3.10 with public scStripe and Cooler")
    parser.add_argument("--jobs", type=int, default=1, help="Workers or HOMER threads to allocate")
    parser.add_argument("--converter", default="bigWigToBedGraph")
    parser.add_argument("--homer", default="findMotifsGenome.pl")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    upstream = None
    if args.stage != "plot":
        upstream = shutil.which(args.upstream_python or "")
        if not upstream:
            parser.error("Specify --upstream-python for download, prepare, or all")
    root = args.workdir.resolve()
    cache = root / ".runtime"
    cache.mkdir(parents=True, exist_ok=True)
    for key in ("TMPDIR", "TMP", "TEMP", "XDG_CACHE_HOME", "MPLCONFIGDIR", "NUMBA_CACHE_DIR", "JOBLIB_TEMP_FOLDER"):
        os.environ[key] = str(cache)
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ.update(SCSTRIPE_BASE=str(root), SCSTRIPE_SCRATCH=str(cache), PYTHONHASHSEED="0")
    config = configure(root)
    cfg = json.loads(config.read_text())
    if args.stage in ("download", "all"):
        fetch(root, args.dataset, args.jobs, upstream)
    if args.stage in ("prepare", "all"):
        prepare(root, cfg, args.dataset, upstream, args.jobs, args.converter)
    if args.stage in ("plot", "all"):
        plot(root, config, cfg, args.dataset, args.jobs, args.homer, args.rscript)


if __name__ == "__main__":
    main()
