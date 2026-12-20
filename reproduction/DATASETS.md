# Prepared inputs for Figures 4–6

To start with public contact files, follow [Public-data rebuild](PUBLIC_REBUILD.md).
The instructions below also support running on existing prepared inputs.

Run these commands in `reproduction/` with the plotting environment activated
(`source .venv/bin/activate`) after [installation](PUBLIC_REBUILD.md#install). The release includes a download script and the accession
list. Real data files are obtained separately.

## Public downloads

Append `--list` to any `download` command to print source URLs and local paths
without downloading. The default data directory is `data/`. To preview a
different directory, use `python download_data.py --data-dir /path/to/data download hires --list`.
If you use a different data directory, update the JSON paths as well.

| Download profile | Files | Public source |
| --- | --- | --- |
| `hires` | Mouse embryo cell annotations (XLSX) and gene-by-cell RNA UMI counts (compressed TSV) | [GEO GSE223917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917) |
| `fig6e-contacts` | Four single-cell contact files for the packaged HiRES example | [GSM7003122](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7003122), [GSM7006163](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7006163), [GSM7002478](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7002478), [GSM7002099](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7002099) |
| `fig4-tracks` | GM12878 hg38 H3K27ac, CTCF and RAD21 signal tracks (bigWig). These public tracks are substitutes for the corresponding source figure tracks. | [4DN H3K27ac](https://data.4dnucleome.org/files-processed/4DNFIQOVR1Q3/), [4DN CTCF](https://data.4dnucleome.org/files-processed/4DNFIRPH78IF/), [4DN RAD21](https://data.4dnucleome.org/files-processed/4DNFIC7WS3LO/) |
| `fig4-pairs` | Raw human GM12878 single-cell contact files for the 810 accessions in [the packaged manifest](configs/fig4_geo_samples.tsv). The target figure uses the 758 retained cells. | [GEO GSE281150 and subseries](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281150) |
| `hires-all-contacts` | Full HiRES GEO contact archive. Optional for upstream score generation or a different cohort. | [GEO GSE223917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917) |
| `mm10-annotation` | mm10 chromosome sizes and UCSC refGene table. For custom data only. The public build uses GENCODE M19 for 6f. | [UCSC mm10 sizes](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes), [UCSC mm10 refGene](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz) |

### HiRES for Figures 5 and 6

```bash
python download_data.py download hires
python download_data.py prepare-hires
python download_data.py download fig6e-contacts
```

`prepare-hires` maps the GEO column `Celltype` to `Cell type` and writes the annotation TSV and a gene-by-cell Matrix Market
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

### Figure 4 tracks and optional raw contacts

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
downloads go in `data/figure4/raw_pairs/`. The prepared-input route uses a
local contact cache and a normalized 5 kb pooled ICE matrix.
[The public workflow](PUBLIC_REBUILD.md) builds both files. Preparing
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

## Additional prepared inputs

Paths below are relative to `reproduction/`. Add the exact intermediates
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

## Configure and run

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
can be specified with `5a.marker_reference`, `6f.reference_pairs` and 6g's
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

### Run Figure 6g after Figure 6f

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
