"""Convert local contact or score tables to the reproduction input formats."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def prepare_figure4(contacts, matrix, output):
    table = pd.read_csv(contacts, sep="\t", dtype={"cell": str})[["cell", "pos1", "pos2"]]
    if table.empty or table.isna().any().any():
        raise ValueError("Contact TSV requires non-empty cell, pos1 and pos2 columns")
    for column in ("pos1", "pos2"):
        values = pd.to_numeric(table[column], errors="raise")
        if not np.isfinite(values).all() or (values < 1).any() or (values % 1 != 0).any():
            raise ValueError(f"{column} must contain positive integer genomic coordinates")
        table[column] = values.astype(np.int64)
    cells = table["cell"].unique().tolist()
    table["cell"] = pd.Categorical(table["cell"], categories=cells)
    table = table.sort_values("cell", kind="stable")
    sizes = table.groupby("cell", observed=False).size().to_numpy()
    pairs = np.sort(table[["pos1", "pos2"]].to_numpy(), axis=1)
    pooled = np.loadtxt(matrix, delimiter="\t", ndmin=2)
    if pooled.shape[0] != pooled.shape[1] or not np.isfinite(pooled).all():
        raise ValueError("Pooled matrix must be a finite, square headerless TSV")
    output.mkdir(parents=True, exist_ok=True)
    np.savez(output / "ebf1_contacts.npz", cells=np.asarray(cells, dtype=str),
             local_contacts=pairs, cell_indptr=np.r_[0, sizes.cumsum()])
    np.savez(output / "ebf1_pooled_ice.npz", matrix=pooled)


def combine_tables(scores, rna, output, stripe_id):
    score_columns = pd.read_csv(scores, sep="\t", nrows=0).columns
    gene_columns = pd.read_csv(rna, sep="\t", nrows=0).columns
    gene_id = gene_columns[0]
    cells = [cell for cell in gene_columns[1:] if cell in score_columns and cell != stripe_id]
    if stripe_id not in score_columns or not cells:
        raise ValueError("The stripe ID column and common score/RNA barcode columns are required")
    if output.resolve() in {scores.resolve(), rna.resolve()}:
        raise ValueError("Combined output must be different from both inputs")
    output.parent.mkdir(parents=True, exist_ok=True)
    first = True
    seen = set()
    for path, key, prefix in ((scores, stripe_id, "stripe_"), (rna, gene_id, "")):
        for chunk in pd.read_csv(path, sep="\t", usecols=[key, *cells],
                                 dtype={key: str}, chunksize=512):
            ids = prefix + chunk[key]
            if ids.isna().any() or ids.duplicated().any() or any(value in seen for value in ids):
                raise ValueError(f"Invalid or duplicate row identifier in {path}")
            if not prefix and ids.str.startswith("stripe").any():
                raise ValueError("Gene names starting with 'stripe' are reserved")
            seen.update(ids)
            chunk = chunk[cells]
            chunk.index = ids.rename(None)
            chunk.to_csv(output, sep="\t", mode="w" if first else "a", header=first)
            first = False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    fig4 = modes.add_parser("figure4")
    fig4.add_argument("--contacts", type=Path, required=True)
    fig4.add_argument("--matrix", type=Path, required=True)
    fig4.add_argument("--output-dir", type=Path, required=True)
    merged = modes.add_parser("combined")
    merged.add_argument("--scores", type=Path, required=True)
    merged.add_argument("--rna", type=Path, required=True)
    merged.add_argument("--output", type=Path, required=True)
    merged.add_argument("--stripe-id", default="stripe_id")
    args = parser.parse_args()
    if args.mode == "figure4":
        prepare_figure4(args.contacts, args.matrix, args.output_dir)
    else:
        combine_tables(args.scores, args.rna, args.output, args.stripe_id)


if __name__ == "__main__":
    main()
