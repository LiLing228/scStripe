# Rebuild figures directly from public data

Use this route to recreate Figures 4a–f, 5a–c and 6e–g from public contact
files. No server paths or privately prepared inputs enter the workflow. The
alternate [prepared-input route](DATASETS.md) is useful for existing matrices
and archive comparisons.

## Install

Use Linux or WSL2 and Python 3.10 for both environments. Install Git, a C++
compiler with zlib development headers, and UCSC
[bigWigToBedGraph](https://hgdownload.soe.ucsc.edu/admin/exe/) on PATH for
Figure 4. The upstream environment uses the scStripe checkout recorded on
the reproduction server, with its own NumPy and Cooler versions.

```bash
python3.10 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
python3.10 -m venv .venv-upstream
.venv-upstream/bin/python -m pip install 'scStripe @ git+https://github.com/LiLing228/scStripe.git@b215600cb1f278572ef984ef86c22a922e59a9bb'
.venv-upstream/bin/python -m scStripe.cli --help
```

For 6g install [HOMER](http://homer.ucsd.edu/homer/introduction/install.html)
with its public mm10 package using `perl configureHomer.pl -install mm10`
in the HOMER installation. Set up R and these libraries.

```bash
Rscript -e 'install.packages(c("BiocManager","data.table","stringr"), repos="https://cloud.r-project.org"); BiocManager::install(c("JASPAR2022","TFBSTools","org.Mm.eg.db","AnnotationDbi"), ask=FALSE)'
```

## Run from the repository root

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

The contact archive for HiRES alone is about 75 GB. Plan for both the archive and the
extracted compressed contacts, plus Coolers, human contacts, ICE scratch,
score matrices and output. Scoring all HiRES catalogs across cells and the
5c grid are long computations. The HiRES preparation streams each pool into
Cooler and scores compressed pairs directly. Place the work directory on a
filesystem intended for large analysis jobs. If needed, supply explicit
`--converter`, `--homer` or `--rscript` executable paths.

## What is rebuilt

| Figure | Public inputs and computation |
| --- | --- |
| 4 | [GEO GSE281150](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281150) and its subseries, plus 4DN signals. Audit the 810 GEO samples, retain the expected 758 at 200,000 valid contacts, form 5 kb genome-wide pixels, apply ICE, detect and record the EBF1 candidate, then extract the local cache. The figure uses the configured EBF1 coordinates, rescoring six segments per cell before Ward grouping. Public 4DN tracks are the same substitutes used in the reproduction. |
| 5a–c | [GEO GSE223917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917). Convert embryo metadata and RNA counts, pool HiRES contacts by annotated type, create balanced 10 kb maps, detect on chr1–19 with windows 200 and steps 50, and annotate stripiness. Score each detected catalog across all annotated embryo cells with q1=0/q2=0.5, merge the catalogs and join RNA by barcode. Run the released marker and embedding code on the generated tables. |
| 6e | Score the fixed Otx2 example coordinates directly in early neurons from the same public HiRES contacts. Select representatives at run time and read their contact maps from the extracted files. |
| 6f | Use the reconstructed per-type catalogs, HiRES RNA and [GENCODE M19](https://www.gencodegenes.org/mouse/release_M19.html) gene positions. The conversion keeps one interval per symbol, choosing the longest when symbols repeat. Run the released candidate pairing, FC and quartile selection. |
| 6g | Use the 6f output, HiRES RNA, HOMER mm10 and the R motif mapping libraries. The pipeline computes motif enrichment and regenerates the expression-filtered heatmaps. |

This route reproduces the workflow using regenerated inputs. Marker
membership and order, UMAP/ARI, selected representative cells, and motif
statistics can differ from the server figures when the regenerated catalogs
or annotations differ. No archive-based marker or motif ordering is applied.
