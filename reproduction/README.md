# scStripe figure reproduction

My reproductions of Figures 4a–f, 5a–c and 6e–g.

See [Preparing data](DATASETS.md) for public download commands, required
intermediates, directory layout, and figure-by-figure run commands.

## Reproduced figures

[Browse the reproduced Figure 4, 5 and 6 PDFs](figures/README.md).

## Rebuild from public raw data

See [Public-data rebuild](PUBLIC_REBUILD.md) for the workflow from GEO contact
files through stripe detection, scoring, and all figure panels.

## Quick start

Use Python 3.10. On Windows use Linux through WSL2 for the scientific Python
dependencies. Run from the repository directory:

```bash
python3.10 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py --demo
```

The demo generates a small **synthetic** dataset and runs all six figure
commands. PDFs are written to the panel directories under `demo_results/`.
These plots demonstrate the workflow and are not biological results.

## Run on real data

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
  barcode columns should be included. The HiRES template preserves the
  source reproduction's first-column behavior. For 5a, `marker_reference`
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

## Reproduction details

- The packaging preserves the 5a single page with color range −2 to 2 at
  0.5 intervals, the center symmetry of 5b views, and the rotation of 5c's
  RNA-only panel. Plots can differ slightly with OS and font availability.
  Supply your own Arial file using `arial_font` for closer typography.
- Real-data figures require the corresponding prepared data. This code
  release does not include real contact maps, author archive tables, fonts,
  or server environments. The mouse embryo data originate from HiRES GEO
  [GSE223917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE223917).
  Raw data alone do not include the processed stripe score catalogs. Use the
  [scStripe project](https://github.com/LiLing228/scStripe) for upstream
  preparation, or supply equivalent scored stripes and pooled matrices.
- Cite the original scStripe study and input datasets. Figure 4 uses public
  ChIP track substitutes and a pooled ICE map. Figure 5a follows
  `Stripe_topn4000_nosub`, and 6e/6f adapt the original notebook-based
  grouping and pairing workflows. Review publication terms for any additional
  original author material or data you add to the repository.

## Figure 6g

This workflow uses mouse mm10, the 50 kb one-sided window, and Figure 6f's
TOP25 and BOTTOM25 tables. Install HOMER with mm10 and the R packages
listed in the command's help, in addition to the Python requirements.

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
