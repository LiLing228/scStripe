"""Check analysis dependencies before downloading public contacts."""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def executable(name):
    path = shutil.which(name)
    if not path:
        raise FileNotFoundError(f"Missing executable: {name}. See PUBLIC_REBUILD.md.")
    return path


def check_figure4(converter, cache):
    executable(converter)
    with TemporaryDirectory(dir=cache) as tmp:
        binary = Path(tmp) / "check-zlib"
        subprocess.run([executable("g++"), "-std=c++11", "-x", "c++", "-", "-lz", "-o", binary],
                       input="#include <zlib.h>\nint main(){return !zlibVersion();}\n",
                       text=True, check=True)
        subprocess.run([binary], check=True)


def check_motifs(homer, rscript):
    program = Path(executable(homer)).resolve()
    env = dict(os.environ, PATH=str(program.parent) + os.pathsep + os.environ["PATH"])
    subprocess.run([executable("perl"), "-c", program], env=env, check=True)
    # Standard HOMER installs keep config.txt alongside bin/. Some package
    # managers place it elsewhere, so allow the installed path to be supplied.
    config = Path(os.environ.get("HOMER_CONFIG_FILE", program.parent.parent / "config.txt"))
    if not config.is_file():
        raise FileNotFoundError(f"Set HOMER_CONFIG_FILE to the installed config.txt (tried {config})")
    if not re.search(r"(?m)^\s*mm10\s", config.read_text(errors="replace")):
        raise RuntimeError(f"No mm10 entry in {config}. Run perl configureHomer.pl -install mm10")
    check = """
    packages <- c("JASPAR2022","TFBSTools","org.Mm.eg.db","AnnotationDbi","data.table","stringr")
    missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
    if (length(missing)) stop(paste("Missing R packages:", paste(missing, collapse=", ")))
    print(sapply(packages, function(x) as.character(packageVersion(x))))
    """
    subprocess.run([executable(rscript), "--vanilla", "-e", check], check=True)


def check_environment(args, upstream, cache):
    if sys.version_info[:2] != (3, 10):
        raise RuntimeError("Use Python 3.10 for both environments")
    for interpreter in (sys.executable, upstream):
        subprocess.run([interpreter, "-B", "-m", "pip", "check"], check=True)
    subprocess.run([sys.executable, "-B", "-c",
                    "import scanpy, anndata, igraph, louvain, umap, openpyxl, upsetplot, "
                    "sklearn, matplotlib.pyplot, seaborn, h5py, numba, threadpoolctl"], check=True)
    subprocess.run([upstream, "-B", "-c",
                    "import sys; assert sys.version_info[:2] == (3, 10); "
                    "from cooler.util import mad; from scStripe import stripe_detect, stripe_post; "
                    "from scStripe.stripe_score import run_stripe_scores; "
                    "from scStripe.add_stripiness import run"], check=True)
    subprocess.run([upstream, "-B", "-m", "scStripe.cli", "--help"],
                   stdout=subprocess.DEVNULL, check=True)
    if args.dataset in ("all", "figure4"):
        check_figure4(args.converter, cache)
    if args.dataset in ("all", "hires"):
        check_motifs(args.homer, args.rscript)
    free = shutil.disk_usage(cache).free / 2**30
    print(f"Environment checks passed. {free:.1f} GiB free on the work filesystem "
          "(check your quota separately).", flush=True)
