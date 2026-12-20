#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 5. Scanpy marker stripes, stripe UMAP and RNA versus joint clustering."""
from __future__ import annotations
import os
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D
from scipy import sparse
from sklearn.metrics import (adjusted_rand_score, normalized_mutual_info_score,
                             fowlkes_mallows_score, silhouette_score)
from sklearn.neighbors import NearestNeighbors


SEED = 0
MAJOR_TYPES = {
    "ExE_endoderm": "ExE endoderm",
    "ExE_ectoderm": "ExE ectoderm",
    "blood": "Blood",
}
EMBRYONIC_TYPES = {
    "early_mesenchyme", "early_mesoderm", "intermediate_mesoderm",
    "mix_late_mesenchyme", "myocytes", "neural_ectoderm", "neural_tube",
    "early_neurons", "radial_glias", "oligodendrocytes_and_progenitors",
    "notochord", "NMP", "epithelial_cells", "epiblast_and_PS", "mitosis",
    "ExE_mesoderm", "endoderm", "schwann_cell_precursors",
}
TARGET_TYPES = EMBRYONIC_TYPES | set(MAJOR_TYPES)
STAGES = ["E70", "E75", "E80", "E85", "E95", "EX05", "EX15"]
STAGE_LABELS = dict(zip(STAGES, ["E7.0", "E7.5", "E8.0", "E8.5", "E9.5", "E10.5", "E11.5"]))
AUTHOR_CELLTYPE_ORDER = [
    "mitosis", "blood", "ExE_endoderm", "ExE_ectoderm", "epiblast_and_PS",
    "neural_ectoderm", "NMP", "neural_tube", "notochord", "radial_glias",
    "oligodendrocytes_and_progenitors", "early_neurons", "schwann_cell_precursors",
    "early_mesoderm", "ExE_mesoderm", "early_mesenchyme", "intermediate_mesoderm",
    "myocytes", "mix_late_mesenchyme", "endoderm", "epithelial_cells",
]
# 5b. Stripe UMAP
AUTHOR_5B_CELLTYPE_COLORS = dict(zip(AUTHOR_CELLTYPE_ORDER, [
    "#b9babc", "#f3995c", "#f4be79", "#bdabcd", "#a6d29d", "#a3c1da",
    "#94b4d0", "#85a7c5", "#7298bb", "#668db2", "#577faa", "#557aa6",
    "#466e9f", "#f29584", "#e48b7d", "#d87c72", "#ca6e69", "#c0635f",
    "#b65857", "#f59c62", "#f09eb0",
]))
AUTHOR_5B_CYCLE_COLORS = {
    "G0": "#8E4B9F", "G1": "#C8B0D4", "Early-S": "#8FD1C4",
    "Mid-S": "#63C0A8", "Late-S": "#4BAF7B", "G2": "#3F944F", "M": "#E7793E",
}
# 5c. RNA and RNA + stripe palettes
AUTHOR_5C_CELLTYPE_COLORS = dict(zip(AUTHOR_CELLTYPE_ORDER, [
    "#BDBDBD", "#F7941D", "#FBB040", "#B39EB5", "#8DC63F", "#92C5DE",
    "#4393C3", "#2166AC", "#053061", "#4B6FA5", "#B2CFE5", "#165588",
    "#08306B", "#F57C6C", "#F28B82", "#DE6C65", "#C8504D", "#B13B3A",
    "#911A24", "#FF9900", "#F7A7B5",
]))

try:
    font_path = Path(os.environ.get("SCSTRIPE_ARIAL", ""))
    if font_path.is_file():
        fm.fontManager.addfont(str(font_path))
        author_font = fm.FontProperties(fname=str(font_path)).get_name()
    else:
        author_font = "DejaVu Sans"
except Exception:
    author_font = "DejaVu Sans"
plt.rcParams.update({
    "font.family": author_font, "font.size": 8, "axes.labelsize": 8,
    "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "axes.linewidth": 0.6, "xtick.major.width": 0.5,
    "ytick.major.width": 0.5, "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 300, "figure.dpi": 100,
})


def savefig(fig, path: Path) -> None:
    fig.tight_layout()
    fig.savefig(path.with_suffix(".pdf"), dpi=300, bbox_inches="tight", transparent=True)
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight", transparent=True)
    plt.close(fig)


def metadata_table(path: Path) -> pd.DataFrame:
    md = pd.read_excel(path) if path.suffix.lower() in {".xls", ".xlsx"} else pd.read_csv(path, sep="\t")
    required = {"Cellname", "Cell type"}
    if not required.issubset(md.columns):
        raise ValueError(f"Metadata missing {required - set(md.columns)}")
    md["Cellname"] = md["Cellname"].astype(str)
    if md["Cellname"].duplicated().any():
        raise ValueError("Metadata has duplicate Cellname values")
    md = md.set_index("Cellname")
    # Use Python strings for categorical labels written to h5ad.
    md["celltype"] = md["Cell type"].astype(object).str.replace(" ", "_", regex=False)
    md["main_population"] = "Other"
    md.loc[md["celltype"].isin(EMBRYONIC_TYPES), "main_population"] = "Embryonic tissues"
    for cell_type, pop in MAJOR_TYPES.items():
        md.loc[md["celltype"] == cell_type, "main_population"] = pop
    return md


def score_table(path: Path, md: pd.DataFrame, filter_pvalue: bool = True) -> tuple[pd.DataFrame, pd.DataFrame]:
    table = pd.read_csv(path, sep="\t")
    if filter_pvalue and "pvalue" in table.columns:
        table = table.loc[pd.to_numeric(table["pvalue"], errors="raise") <= 1].copy()
    if "stripe_id" not in table.columns:
        table = table.rename(columns={table.columns[0]: "stripe_id"})
    if table["stripe_id"].duplicated().any():
        raise ValueError("stripe_id values are not unique")
    table = table.set_index("stripe_id")
    cells = [c for c in table.columns if c in md.index]
    if not cells:
        raise ValueError("No score-table columns match metadata Cellname")
    scores = table[cells].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(scores.to_numpy()).all() or (scores.to_numpy() < 0).any():
        raise ValueError("Stripe score matrix has negative or non-finite values")
    return scores, md.loc[cells].copy()


def colors_for(types: list[str]) -> dict[str, tuple]:
    palette = list(plt.get_cmap("tab20").colors) + list(plt.get_cmap("tab20b").colors)
    if len(types) > len(palette):
        raise ValueError("More than 40 cell types; extend categorical palette")
    return {t: palette[i] for i, t in enumerate(types)}


def author_style_axis(ax) -> None:
    """Format the UMAP axes shared by panels 5b and 5c."""
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.tick_params(axis="both", which="major", length=2.0, width=0.5,
                   direction="out", color="black", labelcolor="black")
    for spine in ("left", "bottom"):
        ax.spines[spine].set_linewidth(0.6)
        ax.spines[spine].set_color("black")
    ax.spines["right"].set_visible(False)
    ax.spines["top"].set_visible(False)


def plot_groups(ax, coords: np.ndarray, labels: pd.Series, palette: dict, title: str,
                size: float = 6, order=None, stage: bool = False) -> None:
    vals = labels.astype("string").fillna("Unknown").astype(str).to_numpy()
    order = list(order) if order is not None else sorted(set(vals))
    if len(vals):
        frame = pd.DataFrame({"UMAP_1": coords[:, 0], "UMAP_2": coords[:, 1], "group": vals})
        sns.scatterplot(data=frame, x="UMAP_1", y="UMAP_2", hue="group",
                        hue_order=order, palette=palette, s=size, linewidth=0,
                        legend=False, ax=ax, rasterized=True)
    ax.set_title(title, fontsize=8 if stage else 9)
    ax.set_xlabel("" if stage else "UMAP 1")
    ax.set_ylabel("" if stage else "UMAP 2")
    author_style_axis(ax)


def author_display_label(value: str) -> str:
    words = str(value).replace("_", " ").split()
    if words and words[0] not in {"NMP", "ExE"}:
        words[0] = words[0].capitalize()
    return " ".join(words)


def author_legend(order, palette, path: Path, *, fig_size=None, fontsize=8,
                  format_labels=True) -> None:
    if fig_size is None:
        fig_size = (1.8, max(2.8, 0.28 * len(order)))
    fig = plt.figure(figsize=fig_size)
    ax = fig.add_subplot(111)
    ax.axis("off")
    handles = [Line2D([0], [0], marker="o", linestyle="none",
                      markerfacecolor=palette[key], markeredgecolor="none",
                      markersize=6) for key in order]
    labels = [author_display_label(key) if format_labels else str(key) for key in order]
    ax.legend(handles=handles, labels=labels, loc="center", frameon=False, ncol=1,
              handletextpad=0.4, borderaxespad=0.0, fontsize=fontsize)
    savefig(fig, path)


def verify_5a_nosub_markers(actual: pd.DataFrame, reference_path: Path) -> pd.DataFrame:
    """Require identical marker membership, then put recomputed rows in archive order."""
    from collections import Counter, defaultdict, deque

    columns = ["gene", "cluster"]
    expected = pd.read_csv(reference_path, sep="\t", dtype=str)[columns]
    actual = actual[columns].astype(str).reset_index(drop=True)
    actual_keys = list(actual.itertuples(index=False, name=None))
    expected_keys = list(expected.itertuples(index=False, name=None))
    observed, reference = Counter(actual_keys), Counter(expected_keys)
    if observed != reference:
        raise ValueError(
            f"5a marker archive mismatch: {len(actual)} recomputed, {len(expected)} archived, "
            f"{sum((observed & reference).values())} matched. "
            f"Examples only in recomputation: {list((observed - reference).elements())[:5]}; "
            f"only in archive: {list((reference - observed).elements())[:5]}"
        )
    positions = defaultdict(deque)
    for index, key in enumerate(actual_keys):
        positions[key].append(index)
    ordered = actual.iloc[[positions[key].popleft() for key in expected_keys]].reset_index(drop=True)
    print(f"[VERIFY] Stripe_topn4000_nosub: {len(ordered)} marker members match the archive "
          f"and have been arranged in archive order", flush=True)
    return ordered


# 5a. Marker stripes by cell type (Stripe_topn4000_nosub)
def figure_a_nosub(score_path: Path, metadata_path: Path, out: Path, reference_path=None, celltypes=None) -> dict:
    """Plot marker stripes by cell type without subdividing the cell types."""
    raw = pd.read_csv(score_path, sep="\t", index_col=0)
    scores = raw.loc[raw.index.str.startswith("stripe")].copy()
    del raw
    # Strip one prefix only, e.g. stripe_stripe-19 becomes stripe-19.
    scores.index = scores.index.str.replace(r"^stripe[_-]", "", regex=True)
    md = pd.read_csv(metadata_path, sep="\t").set_index("Cellname")
    md["Cell.type"] = md["Cell type"].str.replace(" ", "_", regex=False)
    # Preserve matrix column order for both single-panel and full runs.
    common_cells = scores.columns.intersection(md.index, sort=False)
    scores = scores[common_cells]
    # Binarize each stripe at its median across matched cells.
    binary = scores.gt(scores.median(axis=1), axis=0).astype(int)
    del scores
    prevalence = binary.mean(axis=1)
    ad = sc.AnnData(binary.loc[(prevalence > 0.05) & (prevalence < 0.95)].T)
    del binary
    ad.obs = md.loc[ad.obs_names].copy()
    ad.obs["Cell.type"] = pd.Categorical(ad.obs["Cell.type"])
    ad.raw = ad.copy()
    ad.obs["celltype"] = ad.obs["Cell.type"]
    ad = ad[ad.obs["celltype"].notna()].copy()
    ad.obs["celltype"] = ad.obs["celltype"].cat.remove_unused_categories()

    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    # HVGs are annotated only. The t-test uses the full binary matrix in ad.raw.
    sc.pp.highly_variable_genes(ad, n_top_genes=4000, subset=False)
    sc.tl.rank_genes_groups(ad, groupby="celltype", method="t-test",
                            only_positive=True, use_raw=True)
    markers = sc.get.rank_genes_groups_df(ad, group=None)
    markers.to_csv(out / "5a_nosub_all_markers.tsv", sep="\t", index=False)
    significant = markers.loc[(markers["pvals_adj"] < 0.05) & (markers["logfoldchanges"] > 0)]
    top10 = (significant.groupby("group", observed=False)
             .apply(lambda group: group.nsmallest(10, "pvals_adj"))
             .reset_index(drop=True))
    marker_map = top10[["names", "group"]].rename(columns={"names": "gene", "group": "cluster"})
    if reference_path is not None:
        marker_map = verify_5a_nosub_markers(marker_map, reference_path)
    marker_map.to_csv(out / "5a_nosub_top10_marker_map.tsv", sep="\t", index=False)
    top_stripes = marker_map["gene"].drop_duplicates().tolist()

    # Scale the log-normalized values for display after marker selection.
    del ad.raw
    plot_data = ad[ad.obs["celltype"].isin(celltypes or TARGET_TYPES)].copy()
    plot_data.obs["celltype"] = pd.Categorical(
        plot_data.obs["celltype"].map(lambda value: value.replace("_", " ").capitalize())
    ).remove_unused_categories()
    sc.pp.scale(plot_data, zero_center=True, max_value=5)

    with plt.rc_context({"font.family": author_font, "font.size": 8,
                         "axes.labelsize": 8, "axes.titlesize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.6,
                         "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "xtick.direction": "out", "ytick.direction": "out",
                         "pdf.fonttype": 42, "ps.fonttype": 42,
                         "savefig.dpi": 300, "figure.dpi": 100}):
        axes = sc.pl.heatmap(plot_data, var_names=top_stripes, groupby="celltype",
                             use_raw=False, show=False, cmap="YlGnBu", vmin=-2, vmax=2,
                             swap_axes=True, dendrogram=False, figsize=(12, 4))
        axes["heatmap_ax"].images[0].colorbar.set_ticks(np.linspace(-2, 2, 9))
        fig = plt.gcf()
        for ax in fig.axes:
            ax.tick_params(axis="both", which="major", length=2, width=0.5,
                           direction="out", labelsize=7.2, color="black", labelcolor="black")
            for side in ("left", "bottom"):
                ax.spines[side].set_linewidth(0.6)
                ax.spines[side].set_color("black")
            for side in ("right", "top"):
                ax.spines[side].set_visible(False)
            for label in [ax.xaxis.label, ax.yaxis.label, *ax.get_xticklabels(), *ax.get_yticklabels()]:
                label.set_fontsize(7.2)
                label.set_fontfamily(author_font)
            plt.setp(ax.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor")
        for label in fig.texts:
            label.set_fontsize(7.2)
            label.set_fontfamily(author_font)
        fig.tight_layout()
        from tempfile import TemporaryDirectory
        with TemporaryDirectory(prefix=".figure5a_", dir=out) as temp_dir:
            page = Path(temp_dir) / "figure5a.pdf"
            fig.savefig(page, bbox_inches="tight", dpi=300)
            page.replace(out / "figure5a_all_schemes.pdf")
        plt.close(fig)
    return {"source": str(score_path), "method": "Stripe_topn4000_nosub",
            "marker_archive": str(reference_path) if reference_path is not None else None,
            "marker_archive_verified": reference_path is not None,
            "marker_rows": len(marker_map), "shown_stripes": len(top_stripes)}


# 5b. Stripe scores only (strict_filter)
def figure_b(scores: pd.DataFrame, md: pd.DataFrame, out: Path, min_features=5000, min_cells=500,
             stage_order=None) -> dict:
    md = md.loc[md["main_population"] != "Other"].copy()
    scores = scores.loc[:, md.index]
    # The neutral score is 1. Retain values below 1.
    transformed = scores.mask(np.isclose(scores, 1.0), 0.0)
    x = sc.AnnData(transformed.T.to_numpy(dtype="float32"), obs=md.copy())
    x.var_names = transformed.index.astype(str)
    sc.pp.filter_cells(x, min_genes=min_features)
    sc.pp.filter_genes(x, min_cells=min_cells)
    x = x[x.obs["main_population"] != "Other"].copy()
    if x.n_obs < 36 or x.n_vars < 21:
        raise ValueError("Fig. 5b has too few cells/stripes after published filters")
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    sc.pp.scale(x, max_value=10)
    sc.tl.pca(x, n_comps=min(100, x.n_obs - 1, x.n_vars - 1),
              svd_solver="arpack", random_state=SEED)
    sc.pp.neighbors(x, n_neighbors=35, n_pcs=20, random_state=SEED)
    sc.tl.louvain(x, resolution=1.0, random_state=SEED, key_added="cluster")
    sc.tl.umap(x, min_dist=0.01, spread=5, random_state=SEED)
    x.write_h5ad(out / "5b_stripe_embedding.h5ad")
    x.obs.assign(UMAP1=x.obsm["X_umap"][:, 0],
                 UMAP2=x.obsm["X_umap"][:, 1]).to_csv(out / "5b_cell_coordinates.tsv", sep="\t")
    plot_figure_b(x, out, stage_order=stage_order)
    return {"cells": x.n_obs, "stripes": x.n_vars,
            "pca_computed": x.obsm["X_pca"].shape[1], "neighbor_pcs": 20,
            "neighbors": 35, "louvain_resolution": 1.0,
            "author_parameter_set": "strict_filter", "min_features": min_features, "min_cells": min_cells,
            "umap_min_dist": 0.01, "umap_spread": 5}


def plot_figure_b(x: sc.AnnData, out: Path, stage_order=None) -> None:
    coords = np.asarray(x.obsm["X_umap"], dtype=float)
    # Rotate all panels around the same center, including the stage subsets.
    # Keep the original coordinates in the h5ad file.
    twice_center = coords.min(axis=0) + coords.max(axis=0)
    draw_coords = twice_center - coords
    pop_labels = x.obs["main_population"].map({
        "Embryonic tissues": "embryonic_tissues", "ExE endoderm": "ExE_endoderm",
        "ExE ectoderm": "ExE_ectoderm", "Blood": "blood",
    }).astype(str)
    pop_order = sorted(pop_labels.unique())
    pop_colors = dict(zip(pop_order, sns.color_palette("tab20", len(pop_order))))
    cycle_col = "Cellcycle phase"
    if cycle_col not in x.obs.columns:
        raise ValueError("Metadata lacks 'Cellcycle phase' needed for Fig. 5b")
    cycle_labels = x.obs[cycle_col].astype("string").fillna("Unknown")
    cycle_order = [name for name in AUTHOR_5B_CYCLE_COLORS if name in cycle_labels.values]
    cycle_order += sorted(set(cycle_labels.values) - set(cycle_order))
    cycle_colors = dict(AUTHOR_5B_CYCLE_COLORS)
    for name, color in zip(cycle_order, sns.color_palette("tab20", len(cycle_order))):
        cycle_colors.setdefault(name, color)
    # Population and cell cycle
    fig, axes = plt.subplots(1, 2, figsize=(6, 3))
    plot_groups(axes[0], draw_coords, pop_labels, pop_colors,
                "Stripe score - 4 main groups", order=pop_order)
    plot_groups(axes[1], draw_coords, cycle_labels, cycle_colors,
                "Stripe score - cell cycle phase", order=cycle_order)
    savefig(fig, out / "figure5b_populations_cycle")
    for name, title, labels, palette, order in (
            ("figure5b_populations", "Stripe score - 4 main groups", pop_labels, pop_colors, pop_order),
            ("figure5b_cycle", "Stripe score - cell cycle phase", cycle_labels, cycle_colors, cycle_order)):
        single, ax = plt.subplots(figsize=(3, 3))
        plot_groups(ax, draw_coords, labels, palette, title, order=order)
        savefig(single, out / name)
        author_legend(order, palette, out / (name + "_legend"))

    if "Stage" not in x.obs.columns:
        raise ValueError("Metadata lacks 'Stage' needed for Fig. 5b")
    # Subset the same embedding by stage.
    coordinate_table = pd.read_csv(out / "5b_cell_coordinates.tsv", sep="\t", index_col=0)
    if not coordinate_table.index.equals(x.obs_names):
        raise ValueError("Saved 5b coordinates do not match the population/cycle cells")
    stage_coords = coordinate_table[["UMAP1", "UMAP2"]].to_numpy(dtype=float)
    if not np.isfinite(stage_coords).all():
        raise ValueError("Saved 5b coordinates contain non-finite values")
    stage_coords = twice_center - stage_coords
    type_labels = x.obs["celltype"].astype("string").fillna("Unknown")
    type_order = [name for name in AUTHOR_CELLTYPE_ORDER if name in type_labels.values]
    type_order += sorted(set(type_labels.values) - set(type_order))
    type_colors = dict(AUTHOR_5B_CELLTYPE_COLORS)
    for name, color in zip(type_order, sns.color_palette("tab20", len(type_order))):
        type_colors.setdefault(name, color)
    stages = stage_order or STAGES
    fig, axes = plt.subplots(1, len(stages), figsize=(2.1 * len(stages), 2.2), squeeze=False)
    for ax, stage in zip(axes[0], stages):
        stage_mask = x.obs["Stage"].astype(str).to_numpy() == stage
        if stage_mask.any():
            plot_groups(ax, stage_coords[stage_mask], type_labels.iloc[np.flatnonzero(stage_mask)],
                        type_colors, stage, size=6, order=type_order, stage=True)
        else:
            plot_groups(ax, np.empty((0, 2)), type_labels.iloc[[]], type_colors,
                        stage, size=6, order=type_order, stage=True)
    fig.suptitle("Stripe score - all cell types by stage", y=1.02, fontsize=9)
    savefig(fig, out / "figure5b_stages")
    author_legend(type_order, type_colors, out / "figure5b_stages_legend")


# 5c. RNA alone and RNA plus stripes (March 2026 grid)
def figure_c(rna_path, metadata_path, out, min_features=2500, min_cells=300,
             skip_first_column=True, celltypes=None):
    """Compare RNA and joint embeddings on the four March 2026 grid settings."""
    import itertools
    expr = pd.read_csv(rna_path, sep="\t", index_col=0)
    if skip_first_column:
        expr = expr.iloc[:, 1:]
    expr.columns = expr.columns.astype(str)
    md = metadata_table(metadata_path)
    md = md.loc[md.celltype.isin(celltypes or TARGET_TYPES)]
    cells = expr.columns.intersection(md.index)
    expr = expr.loc[:, cells]
    md = md.loc[cells]
    stripe_rows = expr.index.astype(str).str.startswith("stripe")
    stripe_values = expr.loc[stripe_rows].astype(float)
    stripe_values = stripe_values.mask(stripe_values == 1, 0.0)
    gene_values = expr.loc[~stripe_rows].astype(float)
    stripe = sc.AnnData(stripe_values.T)
    gene = sc.AnnData(gene_values.T)
    stripe.obs["celltype"] = md.celltype.astype(str).values
    gene.obs["celltype"] = md.celltype.astype(str).values

    def preprocess(adata):
        # Filter RNA and stripes independently.
        adata = adata.copy()
        sc.pp.filter_cells(adata, min_genes=min_features)
        sc.pp.filter_genes(adata, min_cells=min_cells)
        if not adata.n_obs or not adata.n_vars:
            raise ValueError("No cells/features remain after author grid filtering")
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, n_top_genes=min(5000, adata.n_vars), flavor="seurat")
        if adata.var.highly_variable.sum() > 0:
            adata = adata[:, adata.var.highly_variable].copy()
        sc.pp.scale(adata, max_value=10)
        n_pcs = min(128, adata.n_obs - 1, adata.n_vars - 1)
        if n_pcs < 35:
            raise ValueError("Fewer than 35 PCA components remain")
        sc.tl.pca(adata, n_comps=n_pcs, svd_solver="arpack", random_state=0)
        return adata

    # The four Louvain runs share the same two PCA fits.
    stripe, gene = preprocess(stripe), preprocess(gene)
    shared = stripe.obs_names.intersection(gene.obs_names)
    if len(shared) < 50:
        raise ValueError("Fewer than 50 cells pass both modality filters")
    # Use shared cells for the joint analysis and all retained RNA cells for RNA alone.
    xs = stripe.obsm["X_pca"][stripe.obs_names.get_indexer(shared), :15]
    xg = gene.obsm["X_pca"][gene.obs_names.get_indexer(shared), :20]
    x_joint = np.concatenate((xs, xg), axis=1)
    x_rna = gene.obsm["X_pca"][:, :35]

    def evaluate(adata, neighbors):
        labels = adata.obs.celltype.astype(str).to_numpy()
        clusters = adata.obs.louvain.astype(str).to_numpy()
        counts = pd.Series(labels).value_counts()
        asw = (float(silhouette_score(adata.X, labels, metric="euclidean"))
               if len(counts) >= 2 and counts.min() >= 2 else float("nan"))
        k = min(neighbors, adata.n_obs - 1)
        nn = NearestNeighbors(n_neighbors=k + 1, metric="euclidean").fit(adata.X)
        indices = nn.kneighbors(adata.X, return_distance=False)[:, 1:]
        return {"n_cells": adata.n_obs,
                "ARI_all": float(adjusted_rand_score(labels, clusters)),
                "NMI_all": float(normalized_mutual_info_score(labels, clusters)),
                "FMI_all": float(fowlkes_mallows_score(labels, clusters)),
                "ASW_all": asw,
                "kNN_all": float((labels[indices] == labels[:, None]).mean())}

    def draw(adata, method, values, directory):
        directory.mkdir(parents=True, exist_ok=True)
        tag = "ALL" + "".join(
            "_" + key + ("nan" if not np.isfinite(values[key + "_all"])
                         else f"{values[key + '_all']:.3f}")
            for key in ("ARI", "NMI", "FMI", "ASW", "kNN"))
        for key, name, palette in (
                ("celltype", "umap_celltype", AUTHOR_5B_CELLTYPE_COLORS),
                ("louvain", "umap_clustersALL", None)):
            labels = adata.obs[key].astype(str)
            if palette:
                known = [ct for ct in palette if ct in set(labels)]
                additional = sorted(set(labels) - set(known))
                order = known + additional
                colors = {ct: palette[ct] for ct in known}
                colors.update(zip(additional, sns.color_palette("tab20", len(additional))))
            else:
                order = sorted(labels.unique(), key=int)
                colors = dict(zip(order, sns.color_palette("tab20", len(order))))
            frame = pd.DataFrame(adata.obsm["X_umap"], columns=["UMAP_1", "UMAP_2"])
            frame["color"] = labels.to_numpy()
            fig, ax = plt.subplots(figsize=(3, 3))
            sns.scatterplot(data=frame, x="UMAP_1", y="UMAP_2", hue="color",
                            hue_order=order, palette=colors, s=5, linewidth=0,
                            legend=False, ax=ax, rasterized=False)
            ax.set_title(f"{method} | {tag}" if key == "celltype"
                         else f"{method} | Louvain(all) | {tag}")
            fig.tight_layout()
            destination = directory / f"{name}__{tag}.pdf"
            fig.savefig(destination, transparent=True, bbox_inches="tight")
            plt.close(fig)
            author_legend(order, colors, directory / f"{name}__{tag}_legend",
                          fig_size=(2.0, max(2.5, 0.22 * len(order))), fontsize=7)

    rows, best = [], None
    for comb_id, (neighbors, resolution) in enumerate(
            itertools.product((30, 35), (1.5, 2.0))):
        settings = {"comb_id": comb_id, "stripe_min_features": min_features,
                    "stripe_min_cells": min_cells, "stripe_n_top_features": 5000,
                    "gene_min_features": min_features, "gene_min_cells": min_cells,
                    "gene_n_top_features": 5000, "TOTAL_DIM_FIXED": 35,
                    "gene_dim_joint": 20, "stripe_dim_joint": 15,
                    "n_neighbors": neighbors, "resolution_all": resolution,
                    "stripe_missing_rule": "value == 1 -> 0 (missing); values < 1 kept",
                    "pipeline": "NO subcluster, only global clustering"}
        combo = out / "5c_grid" / f"comb_{comb_id:04d}"
        combo.mkdir(parents=True, exist_ok=True)
        (combo / "combo_config.json").write_text(json.dumps(settings, indent=2), encoding='utf-8')
        results = {}
        for method, matrix, ids in (("joint_RNAplusStripe", x_joint, shared),
                                    ("rna_only", x_rna, gene.obs_names)):
            adata = sc.AnnData(X=np.asarray(matrix))
            adata.obs_names = ids.astype(str)
            adata.obs["celltype"] = md.loc[ids, "celltype"].astype(str).values
            sc.pp.neighbors(adata, n_neighbors=neighbors, use_rep="X")
            sc.tl.louvain(adata, resolution=resolution, random_state=0,
                          key_added="louvain")
            sc.tl.umap(adata, min_dist=0.01, spread=5, random_state=0)
            values = evaluate(adata, neighbors)
            directory = combo / method
            draw(adata, method, values, directory)
            pd.DataFrame([{"comb_id": comb_id, "method": method, **values}]).to_csv(
                directory / "global_metrics.csv", index=False)
            results[method] = (adata, values)
        joint, jm = results["joint_RNAplusStripe"]
        rna, rm = results["rna_only"]
        rows.append({"status": "ok", **settings,
                     **{"JOINT_" + k: v for k, v in jm.items()},
                     **{"RNA_" + k: v for k, v in rm.items()}})
        # Keep the first setting with the highest joint ARI.
        if best is None or jm["ARI_all"] > best[1]["ARI_all"]:
            best = (joint, jm, rna, rm, settings)

    grid = pd.DataFrame(rows).sort_values("JOINT_ARI_all", ascending=False)
    grid.to_csv(out / "5c_grid_summary_sorted_by_ARI.csv", index=False)
    joint, jm, rna, rm, settings = best
    pd.DataFrame([{"analysis": "RNA only", **rm},
                  {"analysis": "RNA + stripe", **jm}]).to_csv(
        out / "5c_ari.tsv", sep="\t", index=False)
    rna.write_h5ad(out / "5c_rna_only_embedding.h5ad")
    joint.write_h5ad(out / "5c_joint_embedding.h5ad")
    joint.obs.assign(UMAP1=joint.obsm["X_umap"][:, 0],
                     UMAP2=joint.obsm["X_umap"][:, 1]).to_csv(
        out / "5c_cell_coordinates.tsv", sep="\t")
    plot_figure_c(rna, joint, rm["ARI_all"], jm["ARI_all"], out)
    return {"method": "author 2026-03-20 grid", "grid_combinations": len(grid),
            "selected_comb_id": settings["comb_id"],
            "selected_neighbors": settings["n_neighbors"],
            "selected_resolution": settings["resolution_all"],
            "rna_only_ari": rm["ARI_all"], "rna_stripe_ari": jm["ARI_all"],
            "shared_cells": len(shared), "rna_only_cells": gene.n_obs}


def plot_figure_c(rna, joint, rna_ari: float, joint_ari: float, out: Path) -> None:
    # Use one cell-type key across both cohorts, including RNA-only cells.
    present = set(rna.obs["celltype"].astype(str)) | set(joint.obs["celltype"].astype(str))
    order = [ct for ct in AUTHOR_CELLTYPE_ORDER if ct in present]
    order += sorted(present.difference(order))
    palette = dict(AUTHOR_5B_CELLTYPE_COLORS)
    for ct, color in zip(order, sns.color_palette("tab20", len(order))):
        palette.setdefault(ct, color)

    fig, axes = plt.subplots(1, 2, figsize=(6, 3))
    for ax, adata, ari, title in zip(axes, (rna, joint), (rna_ari, joint_ari),
                                     ("RNA", "RNA + stripe")):
        coords = adata.obsm["X_umap"]
        if ax is axes[0]:
            # Rotate the RNA panel for display.
            coords = np.asarray(coords, dtype=float)
            coords = coords.min(axis=0) + coords.max(axis=0) - coords
        labels = adata.obs["celltype"].astype(str)
        plot_groups(ax, coords, labels, palette, f"{title} | ARI = {ari:.3f}",
                    size=5, order=order)
    handles = [Line2D([], [], marker="o", linestyle="none", markersize=5,
                      markerfacecolor=palette[ct], markeredgecolor="none",
                      label=author_display_label(ct)) for ct in order]
    fig.legend(handles=handles, title="Cell types", loc="center left",
               bbox_to_anchor=(1, 0.5), ncol=2 if len(order) > 12 else 1,
               frameon=False, fontsize=7, handletextpad=0.4, columnspacing=1)
    savefig(fig, out / "figure5c")
