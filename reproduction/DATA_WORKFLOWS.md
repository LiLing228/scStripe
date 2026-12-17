# Data preparation and figure workflows

Use the [public-data workflow](#start-from-public-data) to generate all inputs
from public contacts, or use the [prepared-input workflow](#start-from-prepared-inputs)
if you already have compatible matrices.

## Start from public data

Use this workflow to generate Figures 4a–f, 5a–c and 6e–g from public contact files.

### Install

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

### Run from the repository root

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

### What is rebuilt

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

## Start from prepared inputs

Run these commands from the repository root after installing the Python
environment above. The download profiles can also prepare individual public inputs.

### Public downloads

Append `--list` to any `download` command to print source URLs and local paths
without downloading. The default data directory is `data/`. To preview a
different directory, use `python download_data.py --data-dir /path/to/data download hires --list`.
If you use a different data directory, update the JSON paths as well.

| Download profile | Files | Public source |
| --- | --- | --- |
| `hires` | Mouse embryo cell annotations (XLSX) and gene-by-cell RNA UMI counts (compressed TSV) | [GEO GSE223917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917) |
| `fig6e-contacts` | Four single-cell contact files for the packaged HiRES example | [GSM7003122](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7003122), [GSM7006163](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7006163), [GSM7002478](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7002478), [GSM7002099](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7002099) |
| `fig4-tracks` | GM12878 hg38 H3K27ac, CTCF and RAD21 signal tracks (bigWig). These public tracks are substitutes for the corresponding source figure tracks. | [4DN H3K27ac](https://data.4dnucleome.org/files-processed/4DNFIQOVR1Q3/), [4DN CTCF](https://data.4dnucleome.org/files-processed/4DNFIRPH78IF/), [4DN RAD21](https://data.4dnucleome.org/files-processed/4DNFIC7WS3LO/) |
| `fig4-pairs` | Raw human GM12878 single-cell contact files for the 810 accessions in [the packaged manifest](upstream/figure4/samples.json). The target figure uses the 758 retained cells. | [GEO GSE281150 and subseries](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281150) |
| `hires-all-contacts` | Full HiRES GEO contact archive. Optional for upstream score generation or a different cohort. | [GEO GSE223917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917) |
| `mm10-annotation` | mm10 chromosome sizes and UCSC refGene table. Optional starting material for a replacement 6f annotation. | [UCSC mm10 sizes](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes), [UCSC mm10 refGene](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz) |

#### HiRES for Figures 5 and 6

```bash
python download_data.py download hires
python download_data.py prepare-hires
python download_data.py download fig6e-contacts
```

`prepare-hires` writes the annotation TSV and a gene-by-cell Matrix Market
directory while preserving the order and values of the UMI table. Use
`prepare-hires --section metadata` to prepare just the annotation TSV.
The four direct contact downloads are for the example release cohort
(`OrgbEX152218`, `OrgeEX053254`, `OrgaEX151337`, `OrgaEX151073`).
Figure 6e selects the four representatives at runtime from the supplied score
table. A different table, cohort, or order among tied scores can select other
barcodes. If the program reports missing contacts, place the matching
`<barcode>.pairs.gz` files in `data/hires/contacts/`. The GEO series provides
the corresponding per-cell sample records. The full archive is a separate,
large download.

#### Figure 4 tracks and optional raw contacts

Install UCSC [bigWigToBedGraph](https://hgdownload.soe.ucsc.edu/admin/exe/) for
your platform and make it available on your PATH, or pass its path with
`prepare-tracks --converter /path/to/bigWigToBedGraph`.

```bash
python download_data.py download fig4-tracks
python download_data.py prepare-tracks
python download_data.py download fig4-pairs --list
# Optional: download raw source contacts for upstream processing.
# python download_data.py download fig4-pairs
```

`prepare-tracks` extracts hg38 chr5:158600000–159200000. The raw contact
downloads go in `data/figure4/raw_pairs/`. The release starts Figure 4 from a
local contact cache and an already normalized 5 kb pooled ICE matrix. Preparing
those products from GEO involves selecting the cells (the reproduction applied
a 200,000-valid-contact minimum), extracting both flanks and the locus from
each cell, pooling contacts on the hg38 bins and applying genome-wide ICE. Once
you have the local contacts TSV (`cell`, `pos1`, `pos2` as tab-delimited
headers, 1-based positions) and the headerless pooled ICE matrix TSV cropped
to the display window, package them as follows.

```bash
python prepare_inputs.py figure4 \
  --contacts local_contacts.tsv --matrix cropped_ice.tsv --output-dir data/figure4
```

### Additional prepared inputs

Paths below are relative to the repository root. Add the exact intermediates
for the archived figures, or provide compatible inputs and record how they
were produced. Compatible inputs can change the resulting plots.

| Used by | File or directory | Required contents or source |
| --- | --- | --- |
| 4 | `data/figure4/ebf1_contacts.npz` | `local_contacts` (N×2 ordered cis positions), `cell_indptr`, and `cells`. The contact TSV converter above creates it. |
| 4 | `data/figure4/ebf1_pooled_ice.npz` | `matrix`, the 5 kb pooled ICE matrix cropped to the configured hg38 display window. The converter packs the supplied normalized values. |
| 4 | `data/figure4/tracks/{H3K27ac,CTCF,RAD21}.bedGraph` | Generated by `prepare-tracks`. Provide matching chromosome/build tracks for a different locus. |
| 5a, 5c | `data/hires/hires_embryo_combined_stripe_gene_matrix_1102.tsv` | Feature-by-cell matrix with IDs in the first column and `stripe_` on stripe feature IDs. Supply the archived matrix for its exact feature and barcode set. |
| 5b | `data/hires/all_stripe_signal_ratios_all_celltypes_concatenated.tsv` | Stripe-by-cell TSV with `stripe_id` and barcode headers. Supply or regenerate the combined signal-ratio table. |
| 5a–c, 6e–g | `data/hires/GSE223917_HiRES_emb_metadata.tsv` | Generated by `prepare-hires`. Uses `Cellname` and `Cell type`, plus `Stage` and `Cellcycle phase` for 5b. |
| 6e–g | `data/hires/embryo_RNA_10x/` | Generated by `prepare-hires`. Contains `matrix.mtx`, `genes.tsv`, and `barcodes.tsv`. |
| 6e, 6f | `data/hires/stripe_scores/` | `stripe_score_early_neurons.tsv` for 6e and per-type `stripe_score_<celltype>.tsv` catalogs for 6f. Each uses 11 leading metadata columns (`chr,pos1,pos2,chr2,pos3,pos4` first), then barcode columns and final `celltype_stripe`. Supply or regenerate the scored catalogs. |
| 6e | `data/hires/contacts/<barcode>.pairs.gz` | Raw contacts for the four representatives selected at runtime. Coordinate fields must occupy columns 2–5 as `chr1,pos1,chr2,pos2`. |
| 6f | `data/hires/m19_RNA_gene_position.csv` | Mouse mm10 gene symbols and intervals. Use the matching annotation for archived comparisons. For a replacement prepare a CSV with `gene,chr,strand,start,end` and one consistent gene interval per symbol. The optional UCSC profile downloads source annotation for this step. |
| 6g | `results/figure6f/` | Generated by 6f. Keep its summary and `one_side/50000/` TOP25 and BOTTOM25 tables together. The 6g full pipeline also requires HOMER's public mm10 installation and the R packages listed below. |

The processed stripe matrices and score catalogs are separate from the GEO
downloads. For upstream generation see
[scStripe's HiRES preparation and stripe detection](https://github.com/LiLing228/scStripe/wiki/Example-0---Preparing-HiRES-data-and-detecting-stripes)
and [marker-stripe example](https://github.com/LiLing228/scStripe/wiki/Example-1---Identifying-marker-stripes).
If you already have compatible stripe-by-cell and gene-by-cell TSVs with
feature IDs in the first column, use the packager below to create a new
combined matrix.

```bash
python prepare_inputs.py combined --scores my_stripe_scores.tsv \
  --rna my_gene_by_cell.tsv --output data/hires/combined.tsv
```

Set both the 5a and 5c `matrix` entries to `../data/hires/combined.tsv`.
For 5c set `skip_first_column` to `false` when all data columns are valid
barcodes. Keep the example setting when using the original input layout.

### Configure and run

```bash
cp configs/hires.example.json configs/local.json
```

The JSON resolves paths relative to `configs/local.json`. To switch datasets,
change these paths and keep cell barcodes consistent across inputs. Match the
chromosome build, stripe coordinates and bin size to the input data. For
Figure 4 verify the stripe, flanks, display range, and Ward cluster mapping.
For Figure 6e verify the selected gene, cohort, stripe and contact directory.
Use `catalog_manifest` under 6f to specify custom cell type names and score
paths in a `celltype` / `score_file` TSV. Optional author validation files
can be wired up through `5a.marker_reference`, `6f.reference_pairs` and 6g's
`--reference-qmat-root`. The public downloads do not contain these archives.

Check and run a single panel after preparing its inputs. Replace `5a` with
`4`, `5b`, `5c`, `6e` or `6f` as needed.

```bash
python reproduce.py --config configs/local.json --panel 5a --check
python reproduce.py --config configs/local.json --panel 5a --output results
```

If all six panel inputs are ready, omit `--panel` on those two commands.
`--check` checks configured paths. Figure 6e checks the selected barcodes'
contact files during its run.

#### Run Figure 6g after Figure 6f

Install [HOMER](http://homer.ucsd.edu/homer/introduction/install.html), make
`findMotifsGenome.pl` available on PATH, and from the HOMER installation
directory run `perl configureHomer.pl -install mm10`. Install the R packages
into an R library accessible to the `Rscript` used for this run.

```bash
Rscript -e 'install.packages(c("BiocManager","data.table","stringr"), repos="https://cloud.r-project.org"); BiocManager::install(c("JASPAR2022","TFBSTools","org.Mm.eg.db","AnnotationDbi"), ask=FALSE)'
python reproduce.py --config configs/local.json --panel 6f --output results
python panels/fig6g.py --pairs-root results/figure6f \
  --rna-10x data/hires/embryo_RNA_10x \
  --metadata data/hires/GSE223917_HiRES_emb_metadata.tsv \
  --output-dir results/figure6g --threads 1
```

Set `--homer` or `--rscript` to an executable path if needed. To redraw from
previous motif results, use `--homer-base` and `--expression-table`.
