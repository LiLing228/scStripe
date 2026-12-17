#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import os
from pathlib import Path

# The expression and contact plots adapt the original notebook-based reproduction.
# Preserve the score threshold, cap, barcode order and display coordinates.
def author_expression(args, output):
    # 精修一张图
    # 只绘制 Otx2 的 stripe score + gene expression refined figure
    # 并输出/保存 top-middle-bottom 分组表达统计

    import os
    import re
    import numpy as np
    import pandas as pd
    import scipy.io
    import scipy.sparse as sp
    import scanpy as sc
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from scipy.stats import pearsonr, spearmanr
    from matplotlib import font_manager as fm

    # =========================
    # Font: Arial
    # =========================
    ARIAL_PATH = os.environ.get("SCSTRIPE_ARIAL", "")
    if os.path.exists(ARIAL_PATH):
        fm.fontManager.addfont(ARIAL_PATH)
        ARIAL_NAME = fm.FontProperties(fname=ARIAL_PATH).get_name()
    else:
        ARIAL_NAME = "DejaVu Sans"

    mpl.rcParams.update({
        "font.family": ARIAL_NAME,
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.linewidth": 1,
        "xtick.major.width": 1,
        "ytick.major.width": 1,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "pdf.fonttype": 42,
        "ps.fonttype": 42
    })

    # =========================
    # Params
    # =========================
    CELLTYPE = args.celltype
    WINDOW = 50_000
    ALPHA = 0.05
    TARGET_GENE = args.gene

    CORR_TSV = args.correlation_table
    TENX_DIR = str(args.rna_10x)
    META_PATH = args.metadata
    STRIPE_PATH = args.stripe_scores
    OUT_DIR = str(output / "expression")
    os.makedirs(OUT_DIR, exist_ok=True)

    # ---- 分组 & FC ----
    STRIPE_THRESH = 2.0
    MIN_TOP_N = 10
    MAX_TOP_FRAC = 0.30
    USE_EXPM1_FOR_FC = True
    EPS = 1e-8

    # corr 表里的 6 列 stripe 信息
    STRIPE_KEY_COLS = ["stripe_chr", "stripe_pos1", "stripe_pos2", "stripe_chr2", "stripe_pos3", "stripe_pos4"]

    # 可选：如果一个 gene 对应多行，只取 pearson_r 最大的一行
    USE_BEST_ROW_FOR_GENE = True

    # =========================
    # Helpers
    # =========================
    def normalize_celltype(s):
        return re.sub(r"_+", "_", str(s).strip().replace(" ", "_"))

    def normalize_chr(s):
        s = str(s).strip()
        return s if s.lower().startswith("chr") else "chr" + s

    def normalize_6col_key_row(row, cols):
        chr1 = normalize_chr(row[cols[0]])
        p1   = int(float(row[cols[1]]))
        p2   = int(float(row[cols[2]]))
        chr2 = normalize_chr(row[cols[3]])
        p3   = int(float(row[cols[4]]))
        p4   = int(float(row[cols[5]]))
        return (chr1, p1, p2, chr2, p3, p4)

    def to_dense(x):
        if sp.issparse(x):
            return np.asarray(x.toarray()).ravel()
        return np.asarray(x).ravel()

    def split_groups_by_threshold_and_cap(stripe_vec: np.ndarray):
        s = np.asarray(stripe_vec, float)
        order = np.argsort(-s)  # desc
        s_sorted = s[order]
        n = int(s_sorted.size)

        if n == 0:
            return np.array([], int), np.array([], int), np.array([], int), order, 0, "empty"

        top_n_ge2 = int(np.sum(s_sorted >= STRIPE_THRESH))
        if top_n_ge2 < MIN_TOP_N:
            return np.array([], int), np.array([], int), np.array([], int), order, top_n_ge2, "fail_min_top_n"

        cap_n = int(np.floor(n * MAX_TOP_FRAC))
        cap_n = max(cap_n, MIN_TOP_N)

        rule_used = "threshold_ge2"
        top_n = top_n_ge2
        if top_n > cap_n:
            top_n = cap_n
            rule_used = "cap_top30pct"

        if top_n * 2 > n:
            return np.array([], int), np.array([], int), np.array([], int), order, top_n_ge2, "fail_overlap_top_bottom"

        top_idx = order[:top_n]
        bot_idx = order[-top_n:]
        mid_idx = order[top_n:-top_n]
        return top_idx, mid_idx, bot_idx, order, top_n_ge2, rule_used

    def compute_fc(expr_vec: np.ndarray, top_idx: np.ndarray, bot_idx: np.ndarray):
        x = np.asarray(expr_vec, float)
        x_top = x[top_idx]
        x_bot = x[bot_idx]

        x_top = x_top[np.isfinite(x_top)]
        x_bot = x_bot[np.isfinite(x_bot)]
        if x_top.size == 0 or x_bot.size == 0:
            return np.nan, np.nan, np.nan

        if USE_EXPM1_FOR_FC:
            x_top = np.expm1(x_top)
            x_bot = np.expm1(x_bot)

        mean_top = float(np.mean(x_top))
        mean_bot = float(np.mean(x_bot))
        fc = (mean_top + EPS) / (mean_bot + EPS)
        return fc, mean_top, mean_bot

    def safe_corr(x, y):
        pr = pp = sr = spv = np.nan
        x = np.asarray(x, float)
        y = np.asarray(y, float)
        ok = np.isfinite(x) & np.isfinite(y)
        x = x[ok]
        y = y[ok]
        if x.size >= 3 and (np.std(x) > 0) and (np.std(y) > 0):
            pr, pp = pearsonr(y, x)   # corr(expr, stripe)
            sr, spv = spearmanr(y, x)
        return pr, pp, sr, spv

    def build_stripe_key_df(stripe_meta: pd.DataFrame) -> pd.DataFrame:
        c_chr1, c_p1, c_p2, c_chr2, c_p3, c_p4 = "chr", "pos1", "pos2", "chr2", "pos3", "pos4"

        key_df = pd.DataFrame({
            "chr":  stripe_meta[c_chr1].astype(str).str.strip().map(normalize_chr),
            "pos1": pd.to_numeric(stripe_meta[c_p1], errors="coerce"),
            "pos2": pd.to_numeric(stripe_meta[c_p2], errors="coerce"),
            "chr2": stripe_meta[c_chr2].astype(str).str.strip().map(normalize_chr),
            "pos3": pd.to_numeric(stripe_meta[c_p3], errors="coerce"),
            "pos4": pd.to_numeric(stripe_meta[c_p4], errors="coerce"),
        })

        key_df = key_df.dropna()
        key_df["pos1"] = key_df["pos1"].astype(np.int64)
        key_df["pos2"] = key_df["pos2"].astype(np.int64)
        key_df["pos3"] = key_df["pos3"].astype(np.int64)
        key_df["pos4"] = key_df["pos4"].astype(np.int64)

        key_df["key_tuple"] = list(zip(
            key_df["chr"], key_df["pos1"], key_df["pos2"],
            key_df["chr2"], key_df["pos3"], key_df["pos4"]
        ))
        return key_df

    def summarize_group_expression(expr_vec_sorted, top_n):
        """
        输入:
            expr_vec_sorted: 已按 stripe score 升序排序后的 expr 向量
            top_n: top/bottom 每组细胞数
        返回:
            summary dict
        """
        expr_vec_sorted = np.asarray(expr_vec_sorted, float)
        n = len(expr_vec_sorted)

        if top_n <= 0 or top_n * 2 > n:
            raise ValueError(f"Invalid top_n={top_n} for n={n}")

        bottom_expr = expr_vec_sorted[:top_n]
        middle_expr = expr_vec_sorted[top_n:n-top_n]
        top_expr    = expr_vec_sorted[n-top_n:]

        def group_stats(x):
            x = np.asarray(x, float)
            total_n = len(x)
            expr_n = int(np.sum(np.isfinite(x) & (x > 0)))
            expr_frac = expr_n / total_n if total_n > 0 else np.nan

            mean_keep0 = float(np.nanmean(x)) if total_n > 0 else np.nan

            x_nonzero = x[np.isfinite(x) & (x > 0)]
            mean_drop0 = float(np.mean(x_nonzero)) if len(x_nonzero) > 0 else np.nan

            return {
                "total_n": total_n,
                "expr_n": expr_n,
                "expr_frac": expr_frac,
                "mean_keep0": mean_keep0,
                "mean_drop0": mean_drop0,
            }

        bottom_stats = group_stats(bottom_expr)
        middle_stats = group_stats(middle_expr)
        top_stats    = group_stats(top_expr)

        ratio_keep0 = (
            top_stats["mean_keep0"] / bottom_stats["mean_keep0"]
            if np.isfinite(top_stats["mean_keep0"]) and np.isfinite(bottom_stats["mean_keep0"]) and bottom_stats["mean_keep0"] != 0
            else np.nan
        )
        ratio_drop0 = (
            top_stats["mean_drop0"] / bottom_stats["mean_drop0"]
            if np.isfinite(top_stats["mean_drop0"]) and np.isfinite(bottom_stats["mean_drop0"]) and bottom_stats["mean_drop0"] != 0
            else np.nan
        )

        summary = {
            "bottom": bottom_stats,
            "middle": middle_stats,
            "top": top_stats,
            "top_over_bottom_mean_keep0": ratio_keep0,
            "top_over_bottom_mean_drop0": ratio_drop0,
        }
        return summary

    def refined_plot(vec_df: pd.DataFrame,
                     gene_name: str,
                     celltype: str,
                     stripe_key: tuple,
                     pearson_r_tbl: float,
                     pearson_p_tbl: float,
                     pr2: float,
                     pp2: float,
                     sr2: float,
                     spv2: float,
                     fc: float,
                     top_n: int,
                     rule_used: str,
                     out_pdf: str):
        """
        上：expr bar
        下：stripe score line
        细胞按 stripe score 升序
        左/中/右背景分别对应 bottom / middle / top 分组，但不在图上标注文字
        """
        df = vec_df.copy()
        df = df[np.isfinite(df["stripe_score"].to_numpy(float))].copy()
        if df.shape[0] == 0:
            raise RuntimeError("All stripe_score are NaN, cannot plot.")

        # asc
        order = np.argsort(df["stripe_score"].to_numpy(float))
        df = df.iloc[order].reset_index(drop=True)

        stripe_sorted = df["stripe_score"].to_numpy(float)
        expr_sorted = df["expr"].to_numpy(float)

        n = len(df)
        left_end = top_n
        mid_end = n - top_n

        # 高度调大一点
        fig = plt.figure(figsize=(8, 4.5))
        gs = fig.add_gridspec(2, 1, height_ratios=[1.35, 1.1], hspace=0.08)
        ax1 = fig.add_subplot(gs[0, 0])
        ax2 = fig.add_subplot(gs[1, 0], sharex=ax1)

        x = np.arange(n)

        # ---------- 背景分组 ----------
        if top_n > 0 and top_n * 2 <= n:
            ax1.axvspan(-0.5, left_end - 0.5, color="#D9EAF7", alpha=0.6, lw=0)
            ax2.axvspan(-0.5, left_end - 0.5, color="#D9EAF7", alpha=0.6, lw=0)

            ax1.axvspan(left_end - 0.5, mid_end - 0.5, color="#F3F3F3", alpha=0.7, lw=0)
            ax2.axvspan(left_end - 0.5, mid_end - 0.5, color="#F3F3F3", alpha=0.7, lw=0)

            ax1.axvspan(mid_end - 0.5, n - 0.5, color="#F9D9D9", alpha=0.6, lw=0)
            ax2.axvspan(mid_end - 0.5, n - 0.5, color="#F9D9D9", alpha=0.6, lw=0)

        # ---------- 上：expr bar ----------
        ax1.bar(x, expr_sorted, width=1.0, linewidth=0, color="#4C78A8")
        ax1.set_ylabel("Gene expression\n(log1p normalized)")
        ax1.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        ax1.set_xticks([])  # 去掉 x 轴 tick
        ax1.spines["top"].set_visible(False)
        ax1.spines["right"].set_visible(False)

        # ---------- 下：stripe line ----------
        ax2.plot(x, stripe_sorted, linewidth=1.3, color="#E45756")
        ax2.axhline(STRIPE_THRESH, linestyle="--", linewidth=1, color="gray")
        ax2.set_ylabel("Stripe score")
        ax2.set_xlabel("Cells sorted by stripe score (ascending)")
        ax2.set_xticks([])                 # 去掉 x 轴 tick
        ax2.tick_params(axis="x", bottom=False, labelbottom=False)
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)

        chr1, p1, p2, chr2, p3, p4 = stripe_key

        title = ' | '.join(
            f"{name}: expressed {int((values>0).sum())}/{len(values)}; mean={values.mean():.3f}"
            for name,values in [('bottom',expr_sorted[:top_n]),('top',expr_sorted[-top_n:])])
        ax1.set_title(title, fontsize=8.5)

        plt.tight_layout()
        plt.savefig(out_pdf, dpi=300, bbox_inches="tight")
        plt.close()

    # =========================
    # 0) Load corr table
    # =========================
    if CORR_TSV is None:
        row = dict(zip(STRIPE_KEY_COLS, args.stripe))
        row.update(gene=TARGET_GENE, pearson_r=np.nan, pearson_p=np.nan)
        corr_tbl = pd.DataFrame([row])
    else:
        corr_tbl = pd.read_csv(CORR_TSV, sep="\t", dtype=str)

    need_cols = {"gene", "pearson_r", "pearson_p"} | set(STRIPE_KEY_COLS)
    missing = [c for c in sorted(need_cols) if c not in corr_tbl.columns]
    if missing:
        raise ValueError(f"CORR_TSV missing columns: {missing}\nGot columns: {list(corr_tbl.columns)}")

    corr_tbl["pearson_r"] = pd.to_numeric(corr_tbl["pearson_r"], errors="coerce")
    corr_tbl["pearson_p"] = pd.to_numeric(corr_tbl["pearson_p"], errors="coerce")
    corr_tbl["gene"] = corr_tbl["gene"].astype(str)

    gene_tbl = corr_tbl[corr_tbl["gene"] == TARGET_GENE].copy()
    if gene_tbl.shape[0] == 0:
        raise RuntimeError(f"{TARGET_GENE} not found in CORR_TSV")

    if USE_BEST_ROW_FOR_GENE:
        if np.isfinite(gene_tbl["pearson_r"]).any():
            best_idx = gene_tbl["pearson_r"].idxmax()
            gene_row = gene_tbl.loc[best_idx]
        else:
            gene_row = gene_tbl.iloc[0]
    else:
        gene_row = gene_tbl.iloc[0]

    expected_key = (str(args.stripe[0]), int(args.stripe[1]), int(args.stripe[2]),
                    str(args.stripe[3]), int(args.stripe[4]), int(args.stripe[5]))
    selected_key = normalize_6col_key_row(gene_row, STRIPE_KEY_COLS)
    if selected_key != expected_key:
        raise ValueError(f'Correlation-selected stripe {selected_key} differs from configured stripe {expected_key}')
    print("[INFO] Selected row for gene:")
    print(gene_row[["gene", "pearson_r", "pearson_p"] + STRIPE_KEY_COLS].to_dict())

    pearson_r_tbl = float(gene_row["pearson_r"]) if np.isfinite(gene_row["pearson_r"]) else np.nan
    pearson_p_tbl = float(gene_row["pearson_p"]) if np.isfinite(gene_row["pearson_p"]) else np.nan

    # =========================
    # 1) Load RNA matrix + preprocess
    # =========================
    print("[1] Load 10x matrix...")
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        X = scipy.io.mmread(os.path.join(TENX_DIR, "matrix.mtx")).tocsr()
    genes = pd.read_csv(os.path.join(TENX_DIR, "genes.tsv"), sep="\t", header=None, dtype=str)
    barcodes = pd.read_csv(os.path.join(TENX_DIR, "barcodes.tsv"), header=None, dtype=str)[0].tolist()
    gene_names = genes.iloc[:, 1].astype(str).tolist() if genes.shape[1] >= 2 else genes.iloc[:, 0].astype(str).tolist()

    adata_all = sc.AnnData(X.T)
    adata_all.var_names = pd.Index(gene_names, dtype=str)
    adata_all.obs_names = pd.Index(barcodes, dtype=str)

    print("[2] Attach celltype...")
    meta = pd.read_csv(META_PATH, sep="\t", dtype=str)
    if "Cellname" not in meta.columns:
        raise ValueError("META missing 'Cellname'")

    ct_col = None
    for k in ["Cell type", "cell type", "celltype", "Celltype", "cell_type"]:
        if k in meta.columns:
            ct_col = k
            break
    if ct_col is None:
        raise ValueError(f"META missing cell type col. Columns={list(meta.columns)}")

    meta["celltype"] = meta[ct_col].map(normalize_celltype)
    meta = meta.set_index("Cellname")
    adata_all.obs["celltype"] = meta.reindex(adata_all.obs_names)["celltype"]
    adata_all = adata_all[~adata_all.obs["celltype"].isna()].copy()

    print("[3] Preprocess ONCE...")
    sc.pp.filter_genes(adata_all, min_cells=int(0.1 * adata_all.n_obs))
    sc.pp.normalize_total(adata_all, target_sum=1e4)
    sc.pp.log1p(adata_all)

    CELLTYPE_N = normalize_celltype(CELLTYPE)
    adata = adata_all[adata_all.obs["celltype"] == CELLTYPE_N].copy()
    print(f"[INFO] Cells in {CELLTYPE_N}: {adata.n_obs}")

    if TARGET_GENE not in adata.var_names:
        raise RuntimeError(f"{TARGET_GENE} not found in adata.var_names after preprocessing")

    cell_barcodes = list(adata.obs_names)

    # =========================
    # 2) Load stripe file + map key -> row
    # =========================
    print("[4] Load stripe file...")
    stripe_df = pd.read_csv(STRIPE_PATH, sep="\t", dtype=str)
    if stripe_df.shape[1] < 13:
        raise ValueError(f"Stripe file too few columns: {stripe_df.shape[1]}")

    stripe_meta = stripe_df.iloc[:, :11].copy()
    stripe_scores = stripe_df.iloc[:, 11:-1].copy().apply(pd.to_numeric, errors="coerce")

    use_cols = [c for c in stripe_scores.columns if c in set(cell_barcodes)]
    if len(use_cols) == 0:
        raise RuntimeError("No stripe score columns match target celltype barcodes.")
    stripe_scores = stripe_scores[use_cols]

    stripe_key_df = build_stripe_key_df(stripe_meta)

    dup = stripe_key_df["key_tuple"].duplicated(keep=False)
    if dup.any():
        bad = stripe_key_df.loc[dup, "key_tuple"].value_counts().head(10)
        raise RuntimeError(
            "Stripe key (6-col) is not unique in stripe file.\n"
            f"Example duplicated keys:\n{bad}"
        )

    key_to_row = {k: i for i, k in enumerate(stripe_key_df["key_tuple"].tolist())}

    stripe_key = normalize_6col_key_row(gene_row, STRIPE_KEY_COLS)
    stripe_row = key_to_row.get(stripe_key, None)
    if stripe_row is None:
        raise RuntimeError(f"Stripe key for {TARGET_GENE} not found in stripe score file:\n{stripe_key}")

    print(f"[INFO] stripe_row for {TARGET_GENE}: {stripe_row}")
    print(f"[INFO] stripe_key: {stripe_key}")

    # =========================
    # 3) Build vectors
    # =========================
    stripe_vec_full = stripe_scores.iloc[stripe_row].reindex(cell_barcodes).to_numpy(float)
    expr_vec_full = to_dense(adata[:, TARGET_GENE].X)

    vec_df = pd.DataFrame({
        "barcode": cell_barcodes,
        "expr": expr_vec_full,
        "stripe_score": stripe_vec_full,
    })

    good = np.isfinite(vec_df["expr"].to_numpy(float)) & np.isfinite(vec_df["stripe_score"].to_numpy(float))
    s = vec_df.loc[good, "stripe_score"].to_numpy(float)
    e = vec_df.loc[good, "expr"].to_numpy(float)

    top_idx, mid_idx, bot_idx, order_desc, top_n_ge2, rule_used = split_groups_by_threshold_and_cap(s)

    fc = np.nan
    top_n = 0
    mean_top = np.nan
    mean_bot = np.nan
    if top_idx.size > 0 and bot_idx.size > 0:
        top_n = int(top_idx.size)
        fc, mean_top, mean_bot = compute_fc(e, top_idx, bot_idx)

    corr_mask = np.isfinite(s) & np.isfinite(e) & (e > 0)
    pr2, pp2, sr2, spv2 = safe_corr(s[corr_mask], e[corr_mask])

    print(f"[INFO] top_n={top_n}, FC={fc}, rule={rule_used}")
    print(f"[INFO] Table Pearson: r={pearson_r_tbl}, p={pearson_p_tbl}")
    print(f"[INFO] Recompute Pearson: r={pr2}, p={pp2}")
    print(f"[INFO] Recompute Spearman: r={sr2}, p={spv2}")

    # =========================
    # 3.5) Summarize expression in bottom/middle/top
    # =========================
    vec_df_sorted = vec_df[np.isfinite(vec_df["stripe_score"].to_numpy(float))].copy()
    vec_df_sorted = vec_df_sorted.iloc[np.argsort(vec_df_sorted["stripe_score"].to_numpy(float))].reset_index(drop=True)

    expr_sorted = vec_df_sorted["expr"].to_numpy(float)
    group_summary = summarize_group_expression(expr_sorted, top_n=top_n)

    print("\n[INFO] Expression cell counts / total cells by group:")
    for g in ["bottom", "middle", "top"]:
        s0 = group_summary[g]
        print(
            f"{g:>6s}: "
            f"expr_cells = {s0['expr_n']} / {s0['total_n']} "
            f"({s0['expr_frac']:.4f})"
        )

    print("\n[INFO] Mean expression by group:")
    for g in ["bottom", "middle", "top"]:
        s0 = group_summary[g]
        print(
            f"{g:>6s}: "
            f"mean_keep0 = {s0['mean_keep0']:.6f}, "
            f"mean_drop0 = {s0['mean_drop0']:.6f}"
        )

    print("\n[INFO] Top / Bottom mean ratio:")
    print(f"keep0  : {group_summary['top_over_bottom_mean_keep0']:.6f}")
    print(f"drop0  : {group_summary['top_over_bottom_mean_drop0']:.6f}")

    # =========================
    # 4) Save vectors + summary + plot
    # =========================
    safe_gene = re.sub(r"[^\w\-\.\+]", "_", TARGET_GENE)
    out_vec_tsv = os.path.join(OUT_DIR, f"{CELLTYPE_N}_{WINDOW}_{safe_gene}.vectors.tsv")
    out_pdf = os.path.join(OUT_DIR, f"{CELLTYPE_N}_{WINDOW}_{safe_gene}.tracks.refined.pdf")
    out_summary_tsv = os.path.join(OUT_DIR, f"{CELLTYPE_N}_{WINDOW}_{safe_gene}.summary.tsv")

    vec_df.to_csv(out_vec_tsv, sep="\t", index=False)

    # summary table
    summary_rows = []
    for g in ["bottom", "middle", "top"]:
        s0 = group_summary[g]
        summary_rows.append({
            "gene": TARGET_GENE,
            "celltype": CELLTYPE_N,
            "group": g,
            "expr_cells": s0["expr_n"],
            "total_cells": s0["total_n"],
            "expr_fraction": s0["expr_frac"],
            "mean_keep0": s0["mean_keep0"],
            "mean_drop0": s0["mean_drop0"],
            "top_over_bottom_mean_keep0": group_summary["top_over_bottom_mean_keep0"],
            "top_over_bottom_mean_drop0": group_summary["top_over_bottom_mean_drop0"],
            "table_pearson_r": pearson_r_tbl,
            "table_pearson_p": pearson_p_tbl,
            "recompute_pearson_r": pr2,
            "recompute_pearson_p": pp2,
            "recompute_spearman_r": sr2,
            "recompute_spearman_p": spv2,
            "fc_from_compute_fc": fc,
            "top_n": top_n,
            "rule_used": rule_used,
            "stripe_chr": stripe_key[0],
            "stripe_pos1": stripe_key[1],
            "stripe_pos2": stripe_key[2],
            "stripe_chr2": stripe_key[3],
            "stripe_pos3": stripe_key[4],
            "stripe_pos4": stripe_key[5],
        })

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(out_summary_tsv, sep="\t", index=False)

    refined_plot(
        vec_df=vec_df,
        gene_name=TARGET_GENE,
        celltype=CELLTYPE_N,
        stripe_key=stripe_key,
        pearson_r_tbl=pearson_r_tbl,
        pearson_p_tbl=pearson_p_tbl,
        pr2=pr2,
        pp2=pp2,
        sr2=sr2,
        spv2=spv2,
        fc=fc,
        top_n=top_n,
        rule_used=rule_used,
        out_pdf=out_pdf
    )

    print("[DONE] Saved vector:", out_vec_tsv)
    print("[DONE] Saved summary:", out_summary_tsv)
    print("[DONE] Saved figure:", out_pdf)

def author_contacts(args, output):
    # 14 可视化示例 stripe 的四个 stripe score cell
    import os
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    import matplotlib.patches as patches
    from matplotlib.ticker import MultipleLocator

    # =====================================================
    # PATH
    # =====================================================

    stripe_file = args.stripe_scores
    pairs_dir = str(args.pairs_dir)
    outdir = str(output / "contacts")
    os.makedirs(outdir, exist_ok=True)

    # =====================================================
    # PARAMETERS
    # =====================================================

    RES = args.resolution
    START_BIN, END_BIN = args.display_bins
    SIZE = END_BIN - START_BIN
    STRIPE_THRESH = 2.0
    MAX_TOP_FRAC = 0.30
    MIN_TOP_N = 10
    CHR, POS1, POS2, CHR2, POS3, POS4 = args.stripe
    if CHR != CHR2 or SIZE <= 0 or RES <= 0:
        raise ValueError('Figure 6e requires a cis stripe and a valid display window')
    GENE_NAME = args.gene
    GENE_CHR, GENE_START, GENE_END, GENE_STRAND = args.gene_interval
    MOTIF_NAME = args.motif_label

    # =====================================================
    # LOAD STRIPE SCORE
    # =====================================================

    annotations = pd.read_csv(args.contact_metadata or args.metadata, sep='\t')
    early = set(annotations.loc[annotations['Cell type'].str.replace(' ', '_') == args.celltype.replace(' ', '_'), 'Cellname'])
    barcode_path = args.rna_10x / 'barcodes.tsv'
    barcode_order = pd.read_csv(barcode_path, header=None)[0].astype(str).tolist()
    cohort = [c for c in barcode_order if c in early]
    header = pd.read_csv(stripe_file,sep='\t',nrows=0).columns
    missing=set(cohort)-set(header)
    if missing:raise ValueError('Missing early-neuron score columns: '+str(sorted(missing)))
    position_cols=['chr','pos1','pos2','chr2','pos3','pos4']
    df = pd.read_csv(stripe_file, sep='\t', usecols=position_cols+cohort)
    scores = df.loc[:,cohort].apply(pd.to_numeric,errors='raise')
    if not len(cohort) or not np.isfinite(scores.to_numpy()).all():
        raise ValueError('Empty/nonfinite early-neuron score cohort')

    # =====================================================
    # FIND TARGET STRIPE
    # =====================================================

    row = df[
        (df["chr"] == CHR) &
        (df["pos1"] == POS1) &
        (df["pos2"] == POS2) &
        (df["chr2"] == CHR2) &
        (df["pos3"] == POS3) &
        (df["pos4"] == POS4)
    ]

    if row.shape[0] == 0:
        raise ValueError("Target stripe not found in stripe score file.")

    stripe_idx = row.index[0]
    print("Target stripe row index:", stripe_idx)

    stripe_vec = scores.iloc[stripe_idx].values.astype(float)
    cells = np.array(scores.columns.tolist())

    # =====================================================
    # REPLICATE split_groups_by_threshold_and_cap
    # =====================================================

    order = np.argsort(-stripe_vec)   # descending
    s_sorted = stripe_vec[order]
    n = len(stripe_vec)

    top_n = int(np.sum(s_sorted >= STRIPE_THRESH))
    cap_n = int(np.floor(n * MAX_TOP_FRAC))
    cap_n = max(cap_n, MIN_TOP_N)

    if top_n > cap_n:
        top_n = cap_n

    if top_n < MIN_TOP_N:
        raise ValueError(f"Top group too small: top_n={top_n}")

    if top_n * 2 > n:
        raise ValueError(f"Top and bottom groups overlap: top_n={top_n}, n={n}")

    top_idx = order[:top_n]
    bot_idx = order[-top_n:]

    top_cells = cells[top_idx]
    bot_cells = cells[bot_idx]

    cells_to_plot = {
        "TOP_MAX": top_cells[0],     # 第一组最高
        "TOP_MIN": top_cells[-1],    # 第一组最低
        "BOT_MAX": bot_cells[0],     # 第三组最高
        "BOT_MIN": bot_cells[-1],    # 第三组最低
    }

    pair_paths = local_pairs(cells_to_plot.values(), args.pairs_dir)

    print("Cells selected:")
    for k, v in cells_to_plot.items():
        print(k, v)

    # =====================================================
    # PRINT STRIPE SCORES FOR SELECTED CELLS
    # =====================================================

    print("\nStripe score for selected cells:")

    cell_to_score = dict(zip(cells, stripe_vec))

    for tag, cell in cells_to_plot.items():
        score = cell_to_score.get(cell, np.nan)
        print(f"{tag:8s}  {cell:20s}  score = {score:.4f}")

    # =====================================================
    pd.DataFrame({'cell': cells, 'stripe_score': stripe_vec}).to_csv(
        os.path.join(outdir, 'all_cell_scores.tsv'), sep='\t', index=False)
    pd.DataFrame([{'role': k, 'cell': v, 'score': cell_to_score[v],
                   'n_cells': n, 'n_top': top_n} for k,v in cells_to_plot.items()]).to_csv(
        os.path.join(outdir, 'representatives.tsv'), sep='\t', index=False)

    # STRIPE LOCAL POSITION IN THE FIXED WINDOW
    # POS1,POS2 -> 行
    # POS3,POS4 -> 列
    # =====================================================

    row_bin_start = POS1 // RES
    row_bin_end   = POS2 // RES

    col_bin_start = POS3 // RES
    col_bin_end   = POS4 // RES

    local_row_start = row_bin_start - START_BIN
    local_row_end   = row_bin_end   - START_BIN

    local_col_start = col_bin_start - START_BIN
    local_col_end   = col_bin_end   - START_BIN

    rect_height = local_row_end - local_row_start   # y方向
    rect_width  = local_col_end - local_col_start   # x方向

    print(f"Row bins: {row_bin_start}-{row_bin_end}")
    print(f"Col bins: {col_bin_start}-{col_bin_end}")
    print(f"Window bins: {START_BIN}-{END_BIN}")
    print(f"Local row bins: {local_row_start}-{local_row_end}")
    print(f"Local col bins: {local_col_start}-{local_col_end}")

    if local_row_start < 0 or local_row_end > SIZE or local_col_start < 0 or local_col_end > SIZE:
        print("WARNING: stripe is not fully inside the chosen window!")

    # =====================================================
    # DRAW GENE / MOTIF ON TOP OF HEATMAP
    # =====================================================

    def _px_to_ax(ax):
        rend = ax.figure.canvas.get_renderer()
        bb = ax.get_window_extent(renderer=rend)
        return (1.0 / bb.width, 1.0 / bb.height)

    def _taper_bar_h(ax, x0, x1, y, strand="+",
                     bar_px=5, tip_px=10,
                     base_lw=1.2, base_color="gray", body_color="gray",
                     z_base=3, z_body=4):
        """
        在 ax.transAxes 坐标系里画一个横向带箭头的 gene bar
        """
        ax.plot([0, 1], [y, y], transform=ax.transAxes, lw=base_lw,
                color=base_color, clip_on=False, zorder=z_base)

        ax_per_px_x, ax_per_px_y = _px_to_ax(ax)
        h = (bar_px * ax_per_px_y) / 2.0
        tip = min((x1 - x0) * 0.5, max((x1 - x0) * 0.12, tip_px * ax_per_px_x))

        if x1 <= x0:
            return

        if strand == "+":
            pts = np.array([
                [x0,     y - h],
                [x1-tip, y - h],
                [x1,     y],
                [x1-tip, y + h],
                [x0,     y + h]
            ])
        else:
            pts = np.array([
                [x0+tip, y - h],
                [x1,     y - h],
                [x1,     y + h],
                [x0+tip, y + h],
                [x0,     y]
            ])

        poly = patches.Polygon(
            pts, closed=True, facecolor=body_color, edgecolor=body_color,
            transform=ax.transAxes, clip_on=False, zorder=z_body
        )
        ax.add_patch(poly)

    def draw_gene_on_top(ax, gene_name, g0_bp, g1_bp, strand, win_start_bp, win_end_bp,
                         y_top=1.05, bar_px=5, tip_px=12,
                         base_color="gray", gene_color="gray",
                         text_fontsize=10):
        """
        在 heatmap 上方画 gene 位置
        """
        L = win_end_bp - win_start_bp
        if L <= 0:
            return

        # gene 与窗口求交
        gg0 = max(g0_bp, win_start_bp)
        gg1 = min(g1_bp, win_end_bp)
        if gg1 <= gg0:
            return

        f0 = np.clip((gg0 - win_start_bp) / L, 0, 1)
        f1 = np.clip((gg1 - win_start_bp) / L, 0, 1)

        if np.isclose(f0, f1):
            f1 = min(1.0, f0 + 0.01)

        _taper_bar_h(
            ax, f0, f1, y_top, strand=strand,
            bar_px=bar_px, tip_px=tip_px,
            base_lw=1.2, base_color=base_color, body_color=gene_color
        )

        fmid = 0.5 * (f0 + f1)
        ax.text(
            fmid, y_top + 0.02, gene_name,
            transform=ax.transAxes,
            ha="center", va="bottom",
            fontsize=text_fontsize,
            fontstyle="italic",
            color="gray",
            clip_on=False,
            zorder=7
        )

    def draw_motif_on_top(ax, motif_name, motif_bp, win_start_bp, win_end_bp,
                          y_top=1.05, line_px=5, text_fontsize=9,
                          color="gray"):
        """
        在 heatmap 上方灰线处画一个 motif 竖线标记
        风格与 gene annotation 完全一致
        """

        L = win_end_bp - win_start_bp
        if L <= 0:
            return

        if motif_bp < win_start_bp or motif_bp > win_end_bp:
            return

        f = np.clip((motif_bp - win_start_bp) / L, 0, 1)

        ax_per_px_x, ax_per_px_y = _px_to_ax(ax)
        half_h = (line_px * ax_per_px_y) / 2.0

        # 竖线（灰色，和 gene 一样）
        ax.plot(
            [f, f], [y_top - half_h, y_top + half_h],
            transform=ax.transAxes,
            color=color,
            lw=1.2,
            clip_on=False,
            zorder=6
        )

        # motif 名称（灰色）
        ax.text(
            f, y_top + half_h + 0.015,
            motif_name,
            transform=ax.transAxes,
            ha="center", va="bottom",
            fontsize=text_fontsize,
            color=color,
            clip_on=False,
            zorder=7
        )


    # =====================================================
    # BUILD CONTACT MATRIX FROM PAIRS
    # =====================================================

    def build_matrix_from_pairs(cell_name):
        path = str(pair_paths[cell_name])
        if not os.path.exists(path):
            raise FileNotFoundError(f"Pairs file not found: {path}")

        mat = np.zeros((SIZE, SIZE), dtype=int)

        # 第2、3、4、5列 => python 0-based usecols=[1,2,3,4]
        dfp = pd.read_csv(
            path,
            sep="\t",
            header=None,
            usecols=[1, 2, 3, 4],
            names=["chr1", "pos1", "chr2", "pos2"],
            comment="#", compression="infer"
        )

        # 兼容 "14" / "chr14"
        dfp["chr1"] = dfp["chr1"].astype(str).str.strip().apply(
            lambda x: x if x.startswith("chr") else "chr" + x
        )
        dfp["chr2"] = dfp["chr2"].astype(str).str.strip().apply(
            lambda x: x if x.startswith("chr") else "chr" + x
        )

        # 只保留 chr14-chr14
        dfp = dfp[(dfp["chr1"] == CHR) & (dfp["chr2"] == CHR)].copy()

        bin1 = (dfp["pos1"].values // RES)
        bin2 = (dfp["pos2"].values // RES)

        mask = (
            (bin1 >= START_BIN) & (bin1 < END_BIN) &
            (bin2 >= START_BIN) & (bin2 < END_BIN)
        )

        bin1 = bin1[mask] - START_BIN
        bin2 = bin2[mask] - START_BIN

        # 构建对称 contact matrix
        for i, j in zip(bin1, bin2):
            mat[i, j] += 1
            if i != j:
                mat[j, i] += 1

        return mat

    # =====================================================
    # PLOT
    # 主对角线: 左上 -> 右下
    # 所以用 origin='upper'
    # =====================================================
    for tag, cell in cells_to_plot.items():
        print("Processing:", tag, cell)

        mat = build_matrix_from_pairs(cell)

        fig, ax = plt.subplots(figsize=(2, 2))
        im = ax.imshow(mat, cmap="Reds", origin="upper")

        # stripe 黑色矩形框
        rect = patches.Rectangle(
            (local_col_start, local_row_start),   # x=列, y=行
            rect_width,
            rect_height,
            linewidth=0.5,
            edgecolor="black",
            facecolor="none"
        )
        ax.add_patch(rect)

        # 去掉刻度值和刻度线
        ax.set_xticks([])
        ax.set_yticks([])
        ax.tick_params(left=False, bottom=False, labelleft=False, labelbottom=False)

        cbar = plt.colorbar(im, ax=ax)
        cbar.ax.yaxis.set_major_locator(MultipleLocator(1))

        # gene / motif 标注（画在上方）
        win_start_bp = START_BIN * RES
        win_end_bp   = END_BIN * RES

        # motif 放在黑框右边界对应列
        MOTIF_BP = col_bin_end * RES

        if GENE_CHR == CHR:
            draw_gene_on_top(
                ax=ax,
                gene_name=GENE_NAME,
                g0_bp=GENE_START,
                g1_bp=GENE_END,
                strand=GENE_STRAND,
                win_start_bp=win_start_bp,
                win_end_bp=win_end_bp,
                y_top=1.05,
                bar_px=5,
                tip_px=12,
                base_color="gray",
                gene_color="gray",
                text_fontsize=10
            )

        draw_motif_on_top(
            ax=ax,
            motif_name=MOTIF_NAME,
            motif_bp=MOTIF_BP,
            win_start_bp=win_start_bp,
            win_end_bp=win_end_bp,
            y_top=1.05,
            line_px=5,
            text_fontsize=10,
            color="gray"
        )

        out = os.path.join(outdir, f"{tag}_{cell}.pdf")
        plt.savefig(out, dpi=300, bbox_inches="tight")
        plt.savefig(out.replace(".pdf", ".png"), dpi=300, bbox_inches="tight")
        plt.close()

    print("DONE.")

def local_pairs(cells, directory):
    paths = {}
    for cell in dict.fromkeys(cells):
        names = (f'{cell}.txt', f'{cell}.pairs', f'{cell}.pairs.gz')
        match = next((directory / name for name in names if (directory / name).is_file()), None)
        if match is None:
            raise FileNotFoundError(f'Missing local pairs for {cell} in {directory}; expected {names}')
        paths[cell] = match
    return paths


def combined_example(args, output):
    import re
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    contacts=output/'contacts'
    reps=pd.read_csv(contacts/'representatives.tsv',sep='\t').set_index('role')
    scores=pd.read_csv(contacts/'all_cell_scores.tsv',sep='\t').set_index('cell')
    gene = re.sub(r'[^\w\-\.\+]', '_', args.gene)
    name = f"{args.celltype.replace(' ', '_')}_50000_{gene}.vectors.tsv"
    vectors=pd.read_csv(output/'expression'/name,sep='\t').set_index('barcode')
    df=scores.join(vectors[['expr']],how='left')
    if df.expr.isna().any():raise ValueError('Contact/expression cell cohorts differ')
    descending=np.argsort(-df.stripe_score.to_numpy())
    df=df.iloc[descending[::-1]]
    n=int(reps.iloc[0].n_top)
    groups={'bottom':df.iloc[:n],'top':df.iloc[-n:]}
    stats=pd.DataFrame([dict(group=k,expressed=int((v.expr>0).sum()),total=len(v),
        mean_all_cells=float(v.expr.mean()),mean_expressing_cells=float(v.loc[v.expr>0,'expr'].mean())) for k,v in groups.items()])
    stats.to_csv(output/'combined_group_expression.tsv',sep='\t',index=False)
    fig=plt.figure(figsize=(15,8));gs=fig.add_gridspec(2,4,width_ratios=[1,1,1.6,1.6],hspace=.3)
    for role,(r,c) in zip(['BOT_MIN','TOP_MIN','BOT_MAX','TOP_MAX'],[(0,0),(0,1),(1,0),(1,1)]):
        row=reps.loc[role];ax=fig.add_subplot(gs[r,c]);ax.imshow(plt.imread(contacts/f'{role}_{row.cell}.png'));ax.axis('off')
        ax.set_title(f'{role}: {row.cell}\nS={row.score:.2f}',fontsize=10)
    a=fig.add_subplot(gs[0,2:]);b=fig.add_subplot(gs[1,2:],sharex=a)
    x=np.arange(len(df));a.vlines(x,0,df.expr,color='#4C78A8',lw=.65);b.plot(x,df.stripe_score,color='#E45756')
    for ax in [a,b]:
        ax.axvspan(-.5,n-.5,color='#D9EAF7',zorder=-1)
        ax.axvspan(len(df)-n-.5,len(df)-.5,color='#F9D9D9',zorder=-1)
    a.set_title(' | '.join(f"{r.group}: expressed {r.expressed}/{r.total}; mean={r.mean_all_cells:.3f}" for r in stats.itertuples()),fontsize=10)
    a.set_ylabel(f'{args.gene} log1p(CP10k)');b.set_ylabel('Stripe score');b.set_xlabel('Cells ordered by stripe score');b.axhline(2,color='gray',ls='--')
    fig.suptitle(f'{args.celltype.replace(chr(95), chr(32))}: {args.gene} | mean includes zero-expression cells')
    fig.savefig(output/'figure6e.pdf',bbox_inches='tight')
    fig.savefig(output/'figure6e.png',dpi=200,bbox_inches='tight')
    fig.savefig(output/'figure6e_combined.pdf',bbox_inches='tight')
    fig.savefig(output/'figure6e_combined.png',dpi=200,bbox_inches='tight');plt.close(fig)

def run(args, output):
    output.mkdir(parents=True, exist_ok=True)
    author_expression(args, output)
    author_contacts(args, output)
    combined_example(args, output)
