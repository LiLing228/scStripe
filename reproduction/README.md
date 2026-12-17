# scStripe figure reproduction

Workflows for Figures 4a–f, 5a–c and 6e–g.

- [Figures from the paper](figures/README.md)
- [Run from public contact data](DATA_WORKFLOWS.md#start-from-public-data)
- [Run with prepared inputs](DATA_WORKFLOWS.md#start-from-prepared-inputs)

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

## Reproduction details

The panel entry point is `reproduce.py`. It writes the resolved parameters to
each panel's `run_config.json`. Figures 5b and 5c can reuse saved embeddings with
`--plots-only`. Figure 6g uses the Figure 6f pair tables and runs through
`panels/fig6g.py`. See the [data guide](DATA_WORKFLOWS.md) for input formats and
complete commands.

The 5a color range is −2 to 2 with 0.5 intervals. The 5b UMAP views and the 5c
RNA-only view use the same rotations as the released workflow. Supply an Arial
font with `arial_font` for matching typography. Data and software versions can
affect regenerated figures.
