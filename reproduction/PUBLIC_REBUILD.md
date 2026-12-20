# Figures 4–6 from public data

Run `build_public.py` to download contacts and RNA counts, call and score
stripes, and plot Figures 4a–f, 5a–c and 6e–g. If you already have score
tables or want to compare with archived results, see [Prepared inputs](DATASETS.md).

## Get the code

```bash
git clone --branch public-data-reproduction --single-branch https://github.com/shengfu728/scStripe_f456.git
cd scStripe_f456/reproduction
```

If you already have the branch, enter `reproduction/` from the repository
root. All commands below start in the directory containing `build_public.py`.
No private score tables, contact maps, annotation spreadsheets or server
directories are required. Use a fresh work directory for the first run.

## Install

Use Linux or WSL2 and Python 3.10 for both environments. Install Git, a C++
compiler with zlib development headers, and UCSC
[bigWigToBedGraph](https://hgdownload.soe.ucsc.edu/admin/exe/) on PATH for
Figure 4. The upstream environment pins the scStripe revision used to prepare
the inputs and keeps NumPy and Cooler separate from the plotting environment.

On Linux x86-64 with Git, Python 3.10 (including venv), g++, zlib headers,
Perl, R with development tools, curl, make and unzip installed, the
following puts the UCSC binary in a project-local directory. On other
platforms install the matching UCSC binary instead.

```bash
mkdir -p .tools/bin
curl -fL --retry 3 https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bigWigToBedGraph -o .tools/bin/bigWigToBedGraph
chmod u+x .tools/bin/bigWigToBedGraph
export PATH="$PWD/.tools/bin:$PATH"
```

Use the two interpreters explicitly throughout.

```bash
python3.10 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
python3.10 -m venv .venv-upstream
.venv-upstream/bin/python -m pip install 'scStripe @ git+https://github.com/LiLing228/scStripe.git@b215600cb1f278572ef984ef86c22a922e59a9bb'
.venv-upstream/bin/python -m scStripe.cli --help
```

For Figure 6g, install [HOMER](http://homer.ucsd.edu/homer/introduction/install.html)
including the mouse genome and masked sequence. If HOMER and mm10 are
already installed, put its `bin` directory on PATH and skip this block.
For a local installation, place the official `configureHomer.pl` installer
in `.tools/homer/` and run the following commands.

```bash
(cd .tools/homer && perl configureHomer.pl -install && perl configureHomer.pl -install mm10)
export PATH="$PWD/.tools/homer/bin:$PATH"
```

Restore both PATH entries in new shells. If the installed HOMER config
is outside the usual location next to `bin/`, set `HOMER_CONFIG_FILE` to
its absolute `config.txt` path for the check. Install the R packages into
a writable library visible to `Rscript --vanilla`. Keep the same R library
on the compute node. Re-export `R_LIBS_USER` when opening a new shell.

```bash
mkdir -p .tools/R
export R_LIBS_USER="$PWD/.tools/R"
Rscript --vanilla -e 'install.packages(c("BiocManager","data.table","stringr"), repos="https://cloud.r-project.org"); BiocManager::install(c("JASPAR2022","TFBSTools","org.Mm.eg.db","AnnotationDbi"), ask=FALSE)'
```

## Check and run

The offline tests cover both metadata spellings, barcode matching, annotation
release, retries, download order and the 6f to 6g selection. The environment
check also imports the analysis dependencies, compiles and runs a small
zlib test, checks the HOMER mm10 entry and loads all six R packages.

```bash
.venv/bin/python -m unittest -v test_public
.venv/bin/python build_public.py check --upstream-python .venv-upstream/bin/python
```

The full command repeats the environment checks. It finishes Figure 4
before starting HiRES, so a GENCODE connection failure leaves Figure 4
available. Choose a compute node with sufficient RAM and disk space.

```bash
.venv/bin/python build_public.py all --upstream-python .venv-upstream/bin/python --jobs 4
```

Or run the stages separately, on a compute node with enough disk and the
requested CPU allocation. Use `--dataset figure4` for the human data branch
or `--dataset hires` for Figures 5 and 6. Repeat the same dataset and
`--workdir` at each stage.

```bash
.venv/bin/python build_public.py download --upstream-python .venv-upstream/bin/python --jobs 4
.venv/bin/python build_public.py prepare --upstream-python .venv-upstream/bin/python --jobs 4
.venv/bin/python build_public.py plot --jobs 4
```

Downloads and generated inputs go in `public_run/data/`. The runner creates
`public_run/public_config.json` and writes the PDFs under
`public_run/results/figure*/`. Retain the work directory to resume after
an interruption. Use a new work directory when changing the dataset or
upstream parameters, as successful intermediates are reused. You can run
any of Figures 4 through 6f individually after preparation:

```bash
.venv/bin/python reproduce.py --config public_run/public_config.json --panel 5a --output public_run/results
```

The contact archive for HiRES alone is about 75 GiB. Plan for both the archive and the
extracted compressed contacts, plus Coolers, human contacts, ICE scratch,
score matrices and output. Scoring all HiRES catalogs across cells and the
5c grid are long computations. The HiRES preparation streams each pool into
Cooler and scores compressed pairs directly. Place the work directory on a
filesystem intended for large analysis jobs. If needed, supply explicit
`--converter`, `--homer` or `--rscript` executable paths.

### Downloads and recovery

The HiRES download converts GEO's `Celltype` column to `Cell type` without
changing labels or cell order. It checks the stage, cell cycle, RNA barcodes
and 6e cell type before fetching the large archive. For the current release
expect 7,469 barcodes, 21 cell types and 476 early neurons. The checks do
not select cells by these counts.

The downloader retries failed transfers up to three attempts. A retry
starts the individual file again. On a slow connection you can instead
download the [GEO archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223917/suppl/GSE223917_RAW.tar)
with a resumable client. Place only a **complete** archive in
`public_run/data/hires/raw/GSE223917_RAW.tar`. Keep unfinished downloads
under another filename. For example, to resume the public archive download
in the default work directory on Linux, use the following block only if the
completed archive is missing.

```bash
(
  set -e
  mkdir -p public_run/data/hires/raw
  cd public_run/data/hires/raw
  test ! -e GSE223917_RAW.tar
  curl -fL -C - -o GSE223917_RAW.tar.part https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223917/suppl/GSE223917_RAW.tar
  tar -tf GSE223917_RAW.tar.part >/dev/null
  mv GSE223917_RAW.tar.part GSE223917_RAW.tar
)
```

For GENCODE, use the
[M19 comprehensive CHR annotation](https://www.gencodegenes.org/mouse/release_M19.html)
for mouse GRCm38. If the default EBI download fails, pass the identical
compressed file from another connection, or its HTTPS mirror URL. Example
after Figure 4 has completed, from the same working directory:

```bash
.venv/bin/python build_public.py all --dataset hires --jobs 4 \
  --upstream-python .venv-upstream/bin/python \
  --gencode /path/to/gencode.vM19.annotation.gtf.gz
```

The runner checks the M19 header and gzip stream. It never substitutes a
different annotation. A valid cached file takes precedence. Use a fresh
`--workdir` for new inputs. On low-memory machines reduce `--jobs` to 1.
Dense chromosome maps and per-cell matrices still require substantial RAM.
For example, a single 19,548 by 19,548 float64 matrix needs about 2.85 GiB
before temporary copies. The raw HiRES archive alone exceeds 80 GB in
decimal units. Check your quota as well as filesystem free space.

## What is rebuilt

| Figure | Public inputs and computation |
| --- | --- |
| 4 | [GEO GSE281150](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281150) and its subseries, plus 4DN signals. Audit the 810 GEO samples, retain the expected 758 at 200,000 valid contacts, form 5 kb genome-wide pixels, apply ICE, detect and record the EBF1 candidate, then extract the local cache. The figure uses the configured EBF1 coordinates, rescoring six segments per cell before Ward grouping. Public 4DN tracks are the same substitutes used in the reproduction. |
| 5a–c | [GEO GSE223917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917). Convert embryo metadata and RNA counts, pool HiRES contacts by annotated type, create balanced 10 kb maps, detect on chr1–19 with windows 200 and steps 50, and annotate stripiness. Score each detected catalog across all annotated embryo cells with q1=0/q2=0.5, merge the catalogs and join RNA by barcode. Run the released marker and embedding code on the generated tables. |
| 6e | Score the fixed Otx2 example coordinates directly in early neurons from the same public HiRES contacts. Select representatives at run time and read their contact maps from the extracted files. |
| 6f | Use the reconstructed per-type catalogs, HiRES RNA and [GENCODE M19](https://www.gencodegenes.org/mouse/release_M19.html) gene positions. The conversion keeps one interval per symbol, choosing the longest when symbols repeat. Run the released candidate pairing, FC and quartile selection. |
| 6g | Use the 6f output, HiRES RNA, HOMER mm10 and the R motif mapping libraries. The pipeline computes motif enrichment and regenerates the expression-filtered heatmaps. |

## Results and comparisons

Look under `public_run/results/` for these outputs.

| Directory | Main result |
| --- | --- |
| `figure4/` | `figure4af.pdf` |
| `figure5a/` | `figure5a_all_schemes.pdf` |
| `figure5b/` | `figure5b_populations_cycle.pdf` and `figure5b_stages.pdf` |
| `figure5c/` | `figure5c.pdf` and `5c_ari.tsv` |
| `figure6e/` | `figure6e_combined.pdf` |
| `figure6f/UPSET/one_side/50000/` | UpSet PDF |
| `figure6g/mode_one_side/ExprFilter_inCelltype/` | Distal-end heatmap and q matrix |

Figure 6g takes every cell type with a positive TOP25 count in the current
6f 50 kb one-sided summary. This includes Epiblast and PS when it qualifies.
The workflow checks for a newly written expression-filtered heatmap.

Public rebuilding and archive validation answer different questions. The
public run scores newly detected catalogs. In 5c the first column is the
feature ID and all remaining columns are real barcodes, so the runner sets
`skip_first_column` to `false`. The prepared-input template can accommodate
an extra leading data column. The 4DN substitutes, regenerated catalogs,
gene annotation and installed HOMER databases can affect marker order,
UMAP/ARI, cell examples, pair counts and motif statistics. No filtering
threshold is adjusted to force archived counts. For an independent comparison,
see the [optional archive checks](DATASETS.md#configure-and-run) for 5a
marker membership and order, 6f pairs and 6g q matrices.
