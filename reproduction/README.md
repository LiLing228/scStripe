# scStripe | Figures 4–6

The scripts cover the EBF1 locus in GM12878 (4a–f), cell types in the
HiRES mouse embryo (5a–c), and gene expression and motif enrichment at
HiRES stripes (6e–g).

## Start here

```bash
git clone --branch public-data-reproduction --single-branch https://github.com/shengfu728/scStripe_f456.git
cd scStripe_f456/reproduction
```

If the branch is already checked out, run `cd reproduction` from the clone root.
For the full analysis follow [Install and run from public data](PUBLIC_REBUILD.md#install).
The commands below assume this directory contains `build_public.py`.

| Starting point | Entry point | Guide |
| --- | --- | --- |
| Public contacts and RNA counts | `build_public.py` | [Download, score and plot](PUBLIC_REBUILD.md) |
| Existing matrices and cell annotations | `reproduce.py`, then `panels/fig6g.py` | [Input files and commands](DATASETS.md) |
| A small installation test | `reproduce.py --demo` | [Quick start](#quick-start) |

The two routes use the same figure scripts. The public workflow prepares
the inputs and runs 6g after 6f. The demo covers 4 through 6f.

## Quick start

Use Python 3.10. On Windows use Linux through WSL2 for the scientific Python
dependencies. Run in `reproduction/`.

```bash
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py --demo
```

The demo uses synthetic data and writes plots to `demo_results/figure*/`.

## Run with prepared inputs

Copy the configuration template and set your local input paths. Paths in JSON
are relative to the JSON file. Use a different output directory for each
dataset.

```bash
cp configs/hires.example.json configs/local.json
python reproduce.py --config configs/local.json --check
python reproduce.py --config configs/local.json --output results
```

Use `--panel 4`, `5a`, `5b`, `5c`, `6e` or `6f` to run one figure. After a
5b or 5c run, add `--plots-only` to reuse embeddings from the same output
directory. Each panel records the resolved parameters in `run_config.json`.

## Inputs

| Panel | Required inputs | Settings to review for a new dataset |
|---|---|---|
| 4a–f | Local cis contact NPZ, pooled ICE matrix NPZ, bedGraph tracks | Chromosome, locus, display range, stripe and flank coordinates, Ward-to-group map |
| 5a | Combined feature-by-cell TSV and metadata | Cell types to display, optional marker reference |
| 5b | Stripe-by-cell TSV and metadata | Minimum features/cells, population map, stage order |
| 5c | Combined feature-by-cell TSV and metadata | Minimum features/cells, target cell types, first-column setting |
| 6e | 10x RNA, metadata, a per-type stripe score table and local contact pairs | Target gene, cell type, stripe and genomic display window |
| 6f | 10x RNA, metadata, gene positions and per-type scores | Proximity window, minimum catalog size and UpSet threshold |

### Table formats

- **Metadata:** TSV with `Cellname` and `Cell type`. For 5b also provide
  `Cellcycle phase` and `Stage`. Barcodes must agree with input column names.
  For 5b, optional `population_map` maps normalized cell type names to
  `Embryonic tissues`, `ExE endoderm`, `ExE ectoderm`, or `Blood`. Use
  `stage_order` to list your stage labels. For 5a/5c, optional `celltypes`
  lists normalized names (replace spaces with underscores).
- **4a–f:** contacts NPZ keys are `local_contacts` (N×2, ordered cis mate
  positions, 1-based), `cell_indptr` and `cells`. The pooled NPZ has key
  `matrix`, spanning `display_bp`. The code consumes ICE values. To convert a
  local single-chromosome, locus-filtered TSV with `cell,pos1,pos2` columns
  and a headerless pooled matrix TSV, use:

  ```bash
  python prepare_inputs.py figure4 --contacts my_contacts.tsv --matrix my_ice.tsv --output-dir data/figure4
  ```

  Supply `H3K27ac.bedGraph`, `CTCF.bedGraph` and `RAD21.bedGraph` in the track
  directory. A `cell_map` TSV with `cache_cell,cell` columns can convert
  accession IDs to the names used for clustering. Include the local window
  and both flanks in the contact input. Reassess the EBF1 Ward mapping for a
  different locus or cohort.
- **5a/5c:** a TSV with feature IDs in column 1 and barcodes in the header.
  Use the `stripe_` prefix for stripe rows. To create a combined file from
  stripe and gene score tables:

  ```bash
  python prepare_inputs.py combined --scores my_stripe_scores.tsv --rna my_gene_by_cell.tsv --output data/hires/combined.tsv
  ```

  Point the config to that file. Set 5c `skip_first_column` to `false` if all
  barcode columns should be included. The template skips the first data column after reading feature IDs.
  The public workflow keeps every barcode in its combined matrix. For 5a, `marker_reference`
  may point to the archived `gene,cluster` TSV for membership validation and
  ordering. Use `null` for a new dataset. 5b accepts stripe scores with a
  `stripe_id` column, barcodes, and optional columns such as `pvalue`.
- **6e/6f RNA:** a 10x directory with uncompressed `matrix.mtx` (genes ×
  cells), `genes.tsv` (symbols in column 2 when present), and `barcodes.tsv`.
  The per-cell-type score TSV has 11 leading metadata columns (the first
  six are `chr,pos1,pos2,chr2,pos3,pos4`), then barcode columns, and a final
  `celltype_stripe` column.
- **6e contacts:** local `<barcode>.txt`, `<barcode>.pairs`, or
  `<barcode>.pairs.gz`, with `chr1,pos1,chr2,pos2` in columns 2–5. Optional
  `contact_metadata` supplies the contact cohort. Optional `correlation_table`
  uses `gene,pearson_r,pearson_p` and the corresponding six `stripe_`-prefixed
  coordinate columns; the selected coordinates must match the configured
  stripe. Without it the specified stripe is used directly.
- **6f:** use `stripe_score_<celltype>.tsv` filenames under `score_dir`, or
  set `catalog_manifest` to a TSV containing `celltype,score_file`. Its paths
  are relative to the manifest. Gene positions are CSV with
  `gene,chr,strand,start,end`. Optional `reference_pairs` is the author’s
  `one_side/50000` directory used to check all three pair tables.

## Figure 4 | EBF1 segments and groups

[fig4.py](panels/fig4.py) counts contacts for each cell. The pooled ICE
matrix supplies the background in 4a. The score calculation uses the
individual pairs, with one pseudocount in the numerator and denominator.

    score = (anchor count + 1) / ((left flank count + right flank count) / 2 + 1)

For the hg38 EBF1 example the anchor is chr5:159080001–159110000 and the
span is chr5:158680001–159110000 (1-based, inclusive). Each flank is 30 kb.
R1 to R6 cover 0–20%, 20–40%, 40–50%, 50–60%, 60–70% and 70–80% of the
span from the distal end. The horizontal lines follow the bp cuts even
when they fall inside a 5 kb bin. The score table starts with R1. Panels
4b, 4c, 4e and 4f display R6 first.

### How 13 Ward clusters become 7 groups

1. Sort the cell IDs, then standardize each of the six raw score columns
   across cells. Use Euclidean distance and Ward linkage. Cut the tree
   with `fcluster(t=13, criterion="maxclust")`. The script requires 13
   distinct clusters and renumbers the sorted labels from 0 through 12.
2. Look up each cluster in `4.ward_to_group` in
   [hires.example.json](configs/hires.example.json). The keys are cluster
   IDs and the values are group IDs. The lookup was recovered by joining
   the archived `hclust_labels.tsv` and `cell_to_group.tsv` on `cell` in
   `both_EBF1_submat_5kb_wid6/hierarchical_0_20_40_50_60_70_80/`.
   Each cluster mapped to a single group across all 758 cells.
3. In 4e, sort by group and then by decreasing mean raw score within the
   group. The heatmap shows log2 scores. In 4f, calculate the fraction of
   cells with a raw score ≥ 1.5 for each segment within each group.

| Group in 4e–f | Ward cluster IDs | Cells in the archive | Archived mean score profile |
| --- | --- | ---: | --- |
| 1 | 1, 2 | 119 | Highest at R1 (3.14) |
| 2 | 0, 10 | 77 | Highest at R2 (3.55) |
| 3 | 11, 12 | 98 | Highest at R3 (3.26) |
| 4 | 3, 8 | 103 | Highest at R4 (3.07) |
| 5 | 4, 5 | 139 | Highest at R5 (3.00) |
| 6 | 6, 7 | 101 | Highest at R6 (3.34) |
| 7 | 9 | 121 | All six means below 1 |

These means describe the archived groups. For example, cluster 0 and
cluster 10 both map to group 2 regardless of which segment has the
highest score in an individual cell. Group 7 contains cluster 9 alone.
The archive counts and means above are for reference only.

Cluster IDs can change with the cohort, cell order or locus. For a new
dataset, inspect `cluster_raw_score_centers.tsv` and `hclust_labels.tsv`
before interpreting the groups. Set `ward_to_group` for the new clusters.
The separate `cell_map` option only translates cell IDs.

## Figure 5 | Marker stripes and embeddings

- **5a** uses the `Stripe_topn4000_nosub` analysis. Binarize each stripe
  above its median and retain fractions strictly between 5% and 95%.
  Scanpy flags 4,000 highly variable features. The t-test uses all retained
  binary stripes in `ad.raw`. For each cell type, keep up to ten stripes
  with positive log fold change and adjusted P < 0.05, ordered by adjusted
  P. The heatmap displays scaled log-normalized values from −2 to 2 in
  steps of 0.5. Matched cells retain the input matrix column order before
  grouping by cell type. With a marker reference, membership is checked
  before applying the archived order.
- **5b** uses one stripe UMAP for population, cell cycle and developmental
  stage. All views rotate 180° around the center of the full embedding.
- **5c** compares 35 RNA PCs with 20 RNA plus 15 stripe PCs. RNA alone
  uses the cells retained by RNA filtering. The joint analysis uses the
  intersection. Both runs use the same grid of 30 or 35 neighbors and
  Louvain resolution 1.5 or 2.0. The summary plot uses the setting with
  the highest joint ARI and rotates only the RNA panel. Both panels share
  the cell-type colors from 5b and a single legend. ARI compares Louvain
  clusters with cell-type annotations. The saved embeddings in 5b and 5c
  retain their original coordinates.

## Figure 6e–f | Cell groups and gene–stripe pairs

For a stripe, count cells with a score ≥ 2. At least ten must qualify.
Cap the group size at the larger of ten and 30% of the cells rounded
down. Select the same number of cells from each end of the score ranking.
The two groups must be disjoint.

In **6e**, the four contact maps show the two ends of each group within
the configured cell type. The combined panel reports the number of cells
expressing the gene and mean log1p(CP10k) across the group, including zeros.

In **6f**, test whether the TSS lies in the anchor extended toward the
stripe by 50 kb. Compute the ratio of mean expression in the high and low
groups after reversing log1p, adding 1e-8 to each mean. Within each cell
type, TOP25 and BOTTOM25 refer to **pairs** at or above the 75th percentile
and at or below the 25th percentile of fold change. Ties at the cutoffs
are included. UpSet intersections use merged intervals for the same gene
and chromosome. The plot shows up to 21 of the largest intersections
that meet the minimum size. The side bars show original pair counts.

## Figure 6g

Use TOP25 pairs as foreground and BOTTOM25 pairs as background. The full
run takes cell types with TOP25 pairs from the 50 kb one-sided summary
including Epiblast and PS whenever it qualifies. The number of types
depends on the detected stripes and pairs. HOMER tests anchors and distal
ends. The heatmaps show distal ends only.

All three views require a mapped gene and q ≤ 0.05 for row selection.
Each HOMER results table must contain the adjusted `q-value (Benjamini)`
column. A missing column stops the analysis.
`ExprFilter_inCelltype` also requires expression in at least 10% of cells
of that type. `ExprFilter_ALLcells` applies the same cutoff across cells.
`NoExprFilter_mappedGeneOnly` omits the expression cutoff. Each motif is
listed once under the first qualifying cell type in sorted order. Its
row shows −log10(q) across all displayed types.

Install HOMER with mm10 and the R packages listed in the command help.

```bash
python panels/fig6g.py --help
python panels/fig6g.py --pairs-root results/figure6f \
    --rna-10x data/hires/embryo_RNA_10x \
    --metadata data/hires/GSE223917_HiRES_emb_metadata.tsv \
    --output-dir results/figure6g --threads 1
```

For plotting only, supply `--homer-base` and `--expression-table` with
existing HOMER results and motif expression flags. If provided,
`--reference-qmat-root` verifies the matrices and applies the archive's
row order. Launch 6g separately from the synthetic demo.

## Analysis versions

The panel numbers in this package follow the paper. The working notebooks
used earlier figure numbers. These notes identify the methods used here.

| Panel | Analysis used in this package |
| --- | --- |
| 4a–f | EBF1 six-window scoring with both flanks. The Ward procedure follows `generate_matrix.ipynb`. The 13-cluster cut and group lookup follow the archived EBF1 tables described above. |
| 5a | The no-subtype stripe section of the marker heatmap notebook, saved as `Stripe_topn4000_nosub`. |
| 5b | The March 2026 stripe-only UMAP script (`fig5a_umap_just_stripes_4groups_大于1.py`, `strict_filter`). |
| 5c | The March 2026 shared-parameter grid (`fig5b_umap_same_para_RNAonly_RNAplusStripe_大于1.py`). |
| 6e | `code123.ipynb`, cells 3 and 18. Both views select the configured cell type. |
| 6f | `code123.ipynb`, cells 4 and 5. The package sets the sort order for tied scores before computing fold changes. |
| 6g | `code123.ipynb`, cells 9, 12 and 13, with the HOMER background and mouse gene mapping steps. |

Notebook indices start at zero. The notebooks and archive files are
references for the methods. Running from public data does not require them.

## Data and attribution

The scripts follow the [scStripe study](https://doi.org/10.64898/2026.09.16.751930)
and use the [scStripe software](https://github.com/LiLing228/scStripe).
Figure 4 uses GM12878 contacts and public 4DN tracks as substitutes for
the original tracks. Figures 5 and 6 use HiRES mouse embryos. See
[Data sources](DATASETS.md) for accessions and file formats.
The package contains code and manifests. Data, optional archive tables
and fonts are supplied separately. Set `arial_font` to a local font path
to use Arial.
