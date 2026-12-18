#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import os
import sys
from pathlib import Path
import argparse
sys.dont_write_bytecode = True
for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'

# Figure 6g. Motif enrichment at stripe distal ends
def author_motif_heatmaps(args, output):
    # Compare mapped motifs with expression measured within cell type or across cells.
    import os, re, glob
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    import seaborn as sns
    import matplotlib as mpl
    import matplotlib.font_manager as fm

    # Plot settings
    ARIAL_PATH = os.environ.get("SCSTRIPE_ARIAL", "")
    ARIAL_UNICODE_PATH = ""
    ARIAL_ITALIC_PATH = ""

    # Use the supplied font when available.
    if os.path.exists(ARIAL_PATH):
        fm.fontManager.addfont(ARIAL_PATH)
        ARIAL_NAME = fm.FontProperties(fname=ARIAL_PATH).get_name()
    else:
        ARIAL_NAME = "DejaVu Sans"

    if os.path.exists(ARIAL_UNICODE_PATH):
        fm.fontManager.addfont(ARIAL_UNICODE_PATH)
        unicode_font = fm.FontProperties(fname=ARIAL_UNICODE_PATH)
    else:
        unicode_font = None

    if os.path.exists(ARIAL_ITALIC_PATH):
        fm.fontManager.addfont(ARIAL_ITALIC_PATH)
        ARIAL_ITALIC = fm.FontProperties(fname=ARIAL_ITALIC_PATH)
    else:
        ARIAL_ITALIC = None

    mpl.rcParams.update({
        "font.family": ARIAL_NAME,
        "mathtext.fontset": "stix",
        "font.size": 7,
        "axes.labelsize": 8,
        "axes.titlesize": 9,
        "legend.fontsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.dpi": 300,
        "figure.dpi": 100,
    })
    # HOMER results and motif-to-gene mapping
    HOMER_BASE = str(args.homer_base)

    # Expression flags for each cell type and for all cells
    EXPR_AWARE_TSV = str(args.expression_table)

    OUT_DIR_BASE = str(output)
    os.makedirs(OUT_DIR_BASE, exist_ok=True)

    # Distal-end heatmap settings
    PROX_MODES = ["one_side"]
    WINDOW_LIST = args.windows
    TAGS = ["distal_end"]

    Q_CUTOFF = 0.05
    P_MIN = 1e-300
    VMAX = 6.0
    MASK_NONSIG_IN_PLOT = False

    FIG_W = 8
    ROW_H = 0.15
    FIG_H_MIN = 3.5

    PLOT_NO_CLUSTER = True
    PLOT_CLUSTER = False

    PVAL_COL_PREFERRED = "q-value (Benjamini)"

    # Accepted column names for mapped mouse genes
    MAPPED_GENE_COL_CANDIDATES = [
        "mapped_gene_best",
        "mapped_gene",
        "mapped_gene_best2",
        "gene",
        "Gene",
    ]

    EXPR_FLAG_INCT_CANDIDATES = [
        "expr_ge10pct_in_ct",
        "expr_ge10pct_inCT",
        "expr_ge10pct_in_celltype",
        "expr_ge10pct_by_celltype",
        "expr_ge10pct_byCelltype",
    ]

    EXPR_FLAG_ALL_CANDIDATES = [
        "expr_ge10pct_ALLcells",
        "expr_ge10pct_allcells",
        "expr_ge10pct_ALL_cells",
    ]

    # Read motif and expression tables.
    def normalize_celltype(s: str) -> str:
        return re.sub(r"_+", "_", str(s).strip().replace(" ", "_"))

    def normalize_mode(s: str) -> str:
        return re.sub(r"_+", "_", str(s).strip())

    def scan_windows_for_mode(base: str, mode: str):
        mdir = os.path.join(base, f"mode_{normalize_mode(mode)}")
        ws = []
        for p in glob.glob(os.path.join(mdir, "window_*")):
            b = os.path.basename(p)
            m = re.fullmatch(r"window_(\d+)", b)
            if m:
                ws.append(int(m.group(1)))
        return sorted(set(ws))

    def scan_celltypes_for_mode_window(base: str, mode: str, window: int):
        wdir = os.path.join(base, f"mode_{normalize_mode(mode)}", f"window_{int(window)}")
        if not os.path.isdir(wdir):
            return []
        cts = []
        for p in glob.glob(os.path.join(wdir, "*")):
            if os.path.isdir(p):
                cts.append(normalize_celltype(os.path.basename(p)))
        return sorted(set(cts) & set(args.celltypes))

    def knownresults_path(base: str, mode: str, window: int, celltype: str, tag: str) -> str:
        return os.path.join(
            base,
            f"mode_{normalize_mode(mode)}",
            f"window_{int(window)}",
            celltype,
            f"{tag}.TOP25_vs_BG",
            "knownResults.txt"
        )

    def shorten_motif_name(x: str) -> str:
        s = str(x).strip()
        s = s.split("/", 1)[0].strip()
        s = s.split("(", 1)[0].strip()
        s = s.split(",", 1)[0].strip()
        return s

    def pretty_celltype(ct: str) -> str:
        ct = str(ct).replace("_", " ")
        return ct[:1].upper() + ct[1:]

    def find_pval_col(df: pd.DataFrame) -> str:
        if PVAL_COL_PREFERRED in df.columns:
            return PVAL_COL_PREFERRED
        cols_low = {c.lower(): c for c in df.columns}
        for key, orig in cols_low.items():
            k = key.strip()
            if ("q-value" in k) or ("p-value" in k) or (k in ["q", "p"]):
                return orig
        raise ValueError(f"Cannot find p/q-value column. Columns={list(df.columns)}")

    def load_knownResults_motif_to_q_all(fp: str) -> pd.Series:
        df = pd.read_csv(fp, sep="\t", dtype=str)
        if "Motif Name" not in df.columns:
            raise ValueError(f"[{fp}] Missing 'Motif Name'. Columns={list(df.columns)}")

        qcol = find_pval_col(df)
        df = df.rename(columns={qcol: "qval_raw"}).copy()
        df["qval_raw"] = pd.to_numeric(df["qval_raw"], errors="coerce")
        df = df.dropna(subset=["qval_raw"]).copy()

        df["motif_short"] = df["Motif Name"].map(shorten_motif_name)
        df = df.sort_values("qval_raw", ascending=True)
        df = df.drop_duplicates(subset="motif_short", keep="first")

        return pd.Series(df["qval_raw"].astype(float).values,
                         index=df["motif_short"].astype(str))

    def q_to_score(Q: pd.DataFrame) -> pd.DataFrame:
        Q = Q.apply(pd.to_numeric, errors="coerce")
        Q = Q.clip(lower=P_MIN)
        return -np.log10(Q)

    def plot_heatmap_no_cluster(M: pd.DataFrame, title: str, out_pdf: str, vmax: float):
        if M.empty:
            print("[WARN] Empty matrix, skip heatmap")
            return
        M_plot = M.clip(lower=0.0, upper=vmax)
        fig_h = max(FIG_H_MIN, ROW_H * M_plot.shape[0])
        plt.figure(figsize=(FIG_W, fig_h))
        ax = sns.heatmap(
            M_plot, cmap="Reds", vmin=0, vmax=vmax,
            linewidths=0.3, linecolor="white",
            cbar_kws={"label": "-log10(q)"},
            xticklabels=True, yticklabels=True
        )
        ax.set_title(title, fontsize=10, pad=10)
        ax.tick_params(axis="y", labelsize=7)
        ax.tick_params(axis="x", labelsize=7, rotation=20)
        plt.setp(ax.get_xticklabels(), ha="right")
        plt.tight_layout()
        plt.savefig(out_pdf, bbox_inches="tight")
        plt.close()

    def plot_clustermap(M: pd.DataFrame, title: str, out_pdf: str, vmax: float):
        if M.empty:
            print("[WARN] Empty matrix, skip clustermap")
            return
        M_plot = M.clip(lower=0.0, upper=vmax)
        fig_h = max(3.5, 0.16 * M_plot.shape[0])
        cg = sns.clustermap(
            M_plot,
            method="average", metric="correlation",
            cmap="Reds", vmin=0, vmax=vmax,
            figsize=(8, fig_h),
            dendrogram_ratio=(0.12, 0.12),
            cbar_pos=(0.92, 0.25, 0.02, 0.35),
            row_cluster=True, col_cluster=True,
            xticklabels=True, yticklabels=True
        )
        cg.fig.suptitle(title, y=1.02, fontsize=10)
        cg.ax_heatmap.tick_params(axis="y", labelsize=7)
        cg.ax_heatmap.tick_params(axis="x", labelsize=7, rotation=15)
        plt.setp(cg.ax_heatmap.get_xticklabels(), ha="right")
        cg.savefig(out_pdf, bbox_inches="tight")
        plt.close()

    def find_col_case_insensitive(df: pd.DataFrame, candidates):
        for c in candidates:
            if c in df.columns:
                return c
        cols_low = {x.lower(): x for x in df.columns}
        for c in candidates:
            if c.lower() in cols_low:
                return cols_low[c.lower()]
        return None

    def truthy_series(s: pd.Series) -> pd.Series:
        return s.astype(str).str.lower().isin(["true", "1", "t", "yes", "y"])

    # 1. Match motifs to mouse genes and expression flags.
    expr_df = pd.read_csv(EXPR_AWARE_TSV, sep="\t", dtype=str)
    expr_df.columns = [c.strip() for c in expr_df.columns]

    for c in ["mode", "window", "tag", "celltype"]:
        if c not in expr_df.columns:
            raise ValueError(f"Mapping table missing column '{c}'. Columns={list(expr_df.columns)}")

    token_col = find_col_case_insensitive(expr_df, ["motif_short", "tf_token_raw", "tf_token", "motif_name", "Motif Name"])
    if token_col is None:
        raise ValueError(f"Cannot find TF token column. Columns={list(expr_df.columns)}")

    mapped_gene_col = find_col_case_insensitive(expr_df, MAPPED_GENE_COL_CANDIDATES)
    if mapped_gene_col is None:
        raise ValueError(f"Cannot find mapped gene column. Columns={list(expr_df.columns)}")

    expr_flag_inct_col = find_col_case_insensitive(expr_df, EXPR_FLAG_INCT_CANDIDATES)
    if expr_flag_inct_col is None:
        raise ValueError(f"Cannot find expr flag (in_ct). Candidates={EXPR_FLAG_INCT_CANDIDATES}. Columns={list(expr_df.columns)}")

    expr_flag_all_col = find_col_case_insensitive(expr_df, EXPR_FLAG_ALL_CANDIDATES)
    if expr_flag_all_col is None:
        raise ValueError(f"Cannot find expr flag (ALLcells). Candidates={EXPR_FLAG_ALL_CANDIDATES}. Columns={list(expr_df.columns)}")

    expr_df["mode"] = expr_df["mode"].map(normalize_mode)
    expr_df["celltype"] = expr_df["celltype"].map(normalize_celltype)
    expr_df["tag"] = expr_df["tag"].astype(str)
    expr_df["window"] = pd.to_numeric(expr_df["window"], errors="coerce")

    if token_col in ["motif_name", "Motif Name"]:
        expr_df["motif_short"] = expr_df[token_col].map(shorten_motif_name)
    else:
        expr_df["motif_short"] = expr_df[token_col].astype(str).map(shorten_motif_name)

    gene_ok = expr_df[mapped_gene_col].astype(str).str.strip()
    gene_ok = ~gene_ok.isin(["", "NA", "Na", "na", "nan", "None", "none"])

    expr_pass_inct = truthy_series(expr_df[expr_flag_inct_col])
    expr_pass_all  = truthy_series(expr_df[expr_flag_all_col])

    print(f"[INFO] Mapping table: {EXPR_AWARE_TSV}")
    print(f"[INFO] token_col={token_col} -> motif_short")
    print(f"[INFO] mapped_gene_col={mapped_gene_col}")
    print(f"[INFO] expr_flag_inct_col={expr_flag_inct_col}")
    print(f"[INFO] expr_flag_all_col={expr_flag_all_col}")

    # Index each filter by mode, window, interval and cell type.
    allow_noexpr = {}
    allow_inct = {}
    allow_all = {}

    for m, w, tg, ct, ms, ok_gene, ok_inct, ok_all in zip(
        expr_df["mode"], expr_df["window"], expr_df["tag"], expr_df["celltype"], expr_df["motif_short"],
        gene_ok, expr_pass_inct, expr_pass_all
    ):
        if not np.isfinite(w):
            continue
        key = (str(m), int(w), str(tg), str(ct))
        if ok_gene:
            allow_noexpr.setdefault(key, set()).add(ms)
            if ok_inct:
                allow_inct.setdefault(key, set()).add(ms)
            if ok_all:
                allow_all.setdefault(key, set()).add(ms)

    print(f"[INFO] allow_noexpr keys={len(allow_noexpr)}")
    print(f"[INFO] allow_inct   keys={len(allow_inct)}")
    print(f"[INFO] allow_all    keys={len(allow_all)}")

    # 2. Keep mapped motifs that pass both the q-value and expression filters.
    def get_sig_and_allowed(q_all: pd.Series, allow_set: set, q_cut: float) -> pd.Series:
        q_all = pd.to_numeric(q_all, errors="coerce").dropna()
        q_sig = q_all[q_all <= q_cut]
        if q_sig.empty or not allow_set:
            return pd.Series(dtype=float)
        q_keep = q_sig[q_sig.index.isin(list(allow_set))]
        return q_keep.sort_values(ascending=True)

    # 3. Draw one heatmap per filter.
    print(f"[INFO] MODES: {PROX_MODES}")
    print(f"[INFO] TAGS: {TAGS}")
    print(f"[INFO] Sig threshold: q <= {Q_CUTOFF}")
    print("[INFO] GLOBAL DEDUP: a motif is assigned to the first celltype where it passes criteria.")

    VERSIONS = [
        ("NoExprFilter_mappedGeneOnly", allow_noexpr, "filter: mapped-to-gene AND q<=cutoff (NO expr filter)"),
        ("ExprFilter_inCelltype",       allow_inct,   "filter: mapped-to-gene AND expr>=10% (within celltype) AND q<=cutoff"),
        ("ExprFilter_ALLcells",         allow_all,    "filter: mapped-to-gene AND expr>=10% (ALL cells) AND q<=cutoff"),
    ]

    for mode in PROX_MODES:
        # Windows for the current mode
        if WINDOW_LIST is None:
            windows = scan_windows_for_mode(HOMER_BASE, mode)
        else:
            windows = list(WINDOW_LIST)

        if len(windows) == 0:
            print(f"[WARN] mode={mode}: no windows found under {HOMER_BASE}/mode_{mode}")
            continue

        print("\n" + "#" * 110)
        print(f"[MODE] {mode} | windows={windows}")
        print("#" * 110)

        for ver_name, allow_src, filt_txt in VERSIONS:
            OUT_DIR = os.path.join(OUT_DIR_BASE, f"mode_{mode}", ver_name)
            os.makedirs(OUT_DIR, exist_ok=True)

            print("\n" + "#" * 110)
            print(f"[VERSION] mode={mode} | {ver_name} -> {OUT_DIR}")
            print("#" * 110)

            for window in windows:
                celltypes = scan_celltypes_for_mode_window(HOMER_BASE, mode, window)
                if len(celltypes) == 0:
                    print(f"[WARN] mode={mode} window={window}: no celltypes found")
                    continue

                for TAG in TAGS:
                    print("\n" + "=" * 100)
                    print(f"[MODE={mode}] [WINDOW={window}] [TAG={TAG}] [{ver_name}]")
                    print("=" * 100)

                    motif_to_qALL_by_ct = {}
                    used_cts = []
                    for ct in celltypes:
                        fp = knownresults_path(HOMER_BASE, mode, window, ct, TAG)
                        if not os.path.exists(fp):
                            continue
                        try:
                            q_all = load_knownResults_motif_to_q_all(fp)
                        except Exception as e:
                            print(f"[WARN] Failed parsing {fp}: {type(e).__name__}: {e}")
                            continue
                        motif_to_qALL_by_ct[ct] = q_all
                        used_cts.append(ct)

                    if len(used_cts) == 0:
                        print(f"[WARN] mode={mode} window={window} tag={TAG}: no celltype parsed")
                        continue

                    col_order = sorted(used_cts)

                    # Assign each motif to the first passing cell type in sorted column order.
                    row_defs = []
                    seen_global_motifs = set()

                    for ct in col_order:
                        allow = allow_src.get((str(mode), int(window), str(TAG), str(ct)), set())
                        q_all = motif_to_qALL_by_ct.get(ct, pd.Series(dtype=float))
                        q_keep = get_sig_and_allowed(q_all, allow, Q_CUTOFF)

                        if q_keep.empty:
                            continue

                        for m in q_keep.index.tolist():
                            if m in seen_global_motifs:
                                continue
                            row_defs.append((ct, m))
                            seen_global_motifs.add(m)

                    if len(row_defs) == 0:
                        print(f"[WARN] mode={mode} window={window} tag={TAG} ver={ver_name}: no rows pass criteria")
                        continue

                    # Fill each selected row with all q-values, including nonsignificant ones.
                    row_index = [f"{m}({pretty_celltype(ct)})" for ct, m in row_defs]
                    Qmat = pd.DataFrame(index=row_index, columns=col_order, dtype=float)

                    for ct_col in col_order:
                        q_all_col = motif_to_qALL_by_ct.get(ct_col, pd.Series(dtype=float))
                        q_all_col = pd.to_numeric(q_all_col, errors="coerce")

                        for (ct_row, m) in row_defs:
                            qv = q_all_col.get(m, 1.0)
                            Qmat.loc[f"{m}({pretty_celltype(ct_row)})", ct_col] = float(qv) if np.isfinite(qv) else 1.0
                    Qmat.columns = [pretty_celltype(c) for c in Qmat.columns]

                    out_qmat = os.path.join(
                        OUT_DIR,
                        f"motif_qmatrix.{TAG}.{ver_name}.sigOnly_qLe{Q_CUTOFF}.GLOBALdedup.mode_{mode}.window_{window}.tsv"
                    )
                    reference_root = getattr(args, 'reference_qmat_root', None)
                    if reference_root is not None:
                        reference_path = reference_root / Path(out_qmat).relative_to(output)
                        reference = pd.read_csv(reference_path, sep='\t', index_col=0,
                                                float_precision='round_trip')
                        if set(Qmat.index) != set(reference.index) or set(Qmat.columns) != set(reference.columns):
                            raise ValueError(f'Recomputed motif labels differ from archived {reference_path}')
                        # Match the archived row and column order for the exact q-value check.
                        Qmat = Qmat.reindex(index=reference.index, columns=reference.columns)
                        pd.testing.assert_frame_equal(Qmat, reference, check_exact=True)
                    Qmat.to_csv(out_qmat, sep="\t", index=True)
                    print(f"[OK] Saved q-matrix: {out_qmat} (rows={Qmat.shape[0]}, cols={Qmat.shape[1]})")

                    M = q_to_score(Qmat)
                    if MASK_NONSIG_IN_PLOT:
                        M = M.mask(Qmat > Q_CUTOFF, other=0.0)

                    out_smat = os.path.join(
                        OUT_DIR,
                        f"motif_scorematrix.{TAG}.{ver_name}.sigOnly_qLe{Q_CUTOFF}.GLOBALdedup.mode_{mode}.window_{window}.tsv"
                    )
                    M.to_csv(out_smat, sep="\t", index=True)
                    print(f"[OK] Saved score-matrix: {out_smat}")

                    if PLOT_NO_CLUSTER:
                        out_pdf = os.path.join(
                            OUT_DIR,
                            f"motif_heatmap.{TAG}.noCluster.{ver_name}.sigOnly_qLe{Q_CUTOFF}.GLOBALdedup.mode_{mode}.window_{window}.pdf"
                        )
                        plot_heatmap_no_cluster(
                            M,
                            title=f"TF motif enrichment ({TAG}) | mode={mode} | {ver_name}\n{filt_txt}\nwindow={window} | rows=TF(first_ct) | GLOBAL dedup | vmax={VMAX}",
                            out_pdf=out_pdf,
                            vmax=VMAX
                        )
                        print(f"[OK] Saved heatmap: {out_pdf}")

                    if PLOT_CLUSTER:
                        out_pdf = os.path.join(
                            OUT_DIR,
                            f"motif_heatmap.{TAG}.clustered.{ver_name}.sigOnly_qLe{Q_CUTOFF}.GLOBALdedup.mode_{mode}.window_{window}.pdf"
                        )
                        plot_clustermap(
                            M,
                            title=f"TF motif enrichment ({TAG}) | mode={mode} | {ver_name}\n{filt_txt}\nwindow={window} | GLOBAL dedup | vmax={VMAX}",
                            out_pdf=out_pdf,
                            vmax=VMAX
                        )

    print("\n[DONE] Finished: modes × (NoExpr + Expr(in_ct) + Expr(ALLcells)).")


AUTHOR_BASE = '__FIGURE_6G_WORKING_DIR__'

# BED intervals for the TOP25 and BOTTOM25 pairs
BED_SOURCE = r'''# 6.把每个 celltype 的 TOP25 / BOTTOM25 gene–stripe pairs，转成给 HOMER 用的 BED 区间文件，并且分别导出 anchor、distal_end、anchor+distal_end 三套前景/背景 BED。
# bed.tsv  anchor rule: [pos1 pos2] (anchor region) -> 200bp slices  (3 mode new)
# shared coords removed from both

import os
import re
import glob
import numpy as np
import pandas as pd

# =========================
# EDIT THESE
# =========================
OUT_BASE = "__FIGURE_6G_WORKING_DIR__"

WINDOW_LIST = [50_000]
PROX_MODES  = ["one_side"] 

FG_TSV_TMPL = "gene_stripe_pairs.TOP25.{ct}.tsv"
BG_TSV_TMPL = "background_pairs.BOTTOM25.{ct}.tsv"

BED_DIRNAME = "beds_for_homer_per_ct_200bp_anchorall_distalenddirection"

# BED format
WRITE_6COL_BED = False
STRAND = "."
SCORE = 0

# anchor: now uses [pos1,pos2] directly (no flank)
ANCHOR_FLANK = 10_000  # kept for compatibility (NOT used for anchor anymore)
# distal_end: one-sided 20kb (implemented as 2*DISTAL_FLANK)
DISTAL_FLANK = 10_000
# slice size (bp)
SLICE_BP = 200


# ============================================================
# helpers
# ============================================================
def safe_ct_name(ct: str) -> str:
    ct = str(ct).strip()
    ct = re.sub(r"\s+", "_", ct)
    ct = re.sub(r"[^\w\-\.\+]", "_", ct)
    return ct

def must_have_cols(df, cols, fp):
    miss = [c for c in cols if c not in df.columns]
    if miss:
        raise ValueError(f"Missing columns {miss} in {fp}. Columns={list(df.columns)}")

def write_bed(bed3: pd.DataFrame, out_bed: str, name_prefix: str):
    os.makedirs(os.path.dirname(out_bed), exist_ok=True)

    if bed3.empty:
        open(out_bed, "w").close()
        print("[WARN] empty bed:", out_bed)
        return

    if not WRITE_6COL_BED:
        bed3.to_csv(out_bed, sep="\t", header=False, index=False)
        print("[OK] write 3col bed:", out_bed, "n=", bed3.shape[0])
        return

    bed = bed3.copy().reset_index(drop=True)
    bed["name"] = [f"{name_prefix}_{i}" for i in range(bed.shape[0])]
    bed["score"] = SCORE
    bed["strand"] = STRAND
    bed = bed[["chr", "start", "end", "name", "score", "strand"]]
    bed.to_csv(out_bed, sep="\t", header=False, index=False)
    print("[OK] write 6col bed:", out_bed, "n=", bed.shape[0])

def concat_beds(a: pd.DataFrame, b: pd.DataFrame) -> pd.DataFrame:
    if a.empty and b.empty:
        return pd.DataFrame(columns=["chr", "start", "end"])
    df = pd.concat([a, b], axis=0, ignore_index=True)
    return df[["chr","start","end"]]

def extract_ct_from_filename(fname: str, template: str):
    patt = re.escape(template).replace(r"\{ct\}", r"(.+)")
    m = re.fullmatch(patt, fname)
    return m.group(1) if m else None

def shift_pos1_pos3_inplace(df: pd.DataFrame) -> pd.DataFrame:
    """
    Apply: stripe_pos1 -= 1, stripe_pos3 -= 1
    Do NOT change stripe_pos2, stripe_pos4
    """
    out = df.copy()
    for c in ["stripe_pos1", "stripe_pos3"]:
        if c in out.columns:
            out[c] = pd.to_numeric(out[c], errors="coerce")
            out[c] = out[c] - 1
    return out

def slice_bed_into_bins(bed: pd.DataFrame, bin_size: int = 200) -> pd.DataFrame:
    """
    Input bed: chr,start,end (int). Treat as half-open [start,end).
    Output: many rows (chr, bin_start, bin_end).
    """
    if bed.empty:
        return pd.DataFrame(columns=["chr","start","end"])

    bed2 = bed.copy()
    bed2["start"] = pd.to_numeric(bed2["start"], errors="coerce")
    bed2["end"]   = pd.to_numeric(bed2["end"], errors="coerce")
    bed2 = bed2.dropna(subset=["chr","start","end"]).copy()
    bed2["start"] = bed2["start"].astype(np.int64)
    bed2["end"]   = bed2["end"].astype(np.int64)

    bed2 = bed2[bed2["end"] > bed2["start"]].copy()
    if bed2.empty:
        return pd.DataFrame(columns=["chr","start","end"])

    rows = []
    bs = int(bin_size)
    for chr_, s, e in bed2[["chr","start","end"]].itertuples(index=False, name=None):
        s = int(s); e = int(e)
        for st in range(s, e, bs):
            en = st + bs
            if en > e:
                en = e
            if en > st:
                rows.append((chr_, st, en))

    return pd.DataFrame(rows, columns=["chr","start","end"])

def internal_dedup(bed: pd.DataFrame) -> pd.DataFrame:
    if bed.empty:
        return bed
    return bed.drop_duplicates(subset=["chr","start","end"]).reset_index(drop=True)

# ============================================================
# ✅ CHANGED: anchor uses whole region [pos1,pos2]
# ============================================================
def to_bed_df_anchor_region(df: pd.DataFrame, chr_col: str, p1_col: str, p2_col: str) -> pd.DataFrame:
    """
    anchor bed:
      region = [min(pos1,pos2), max(pos1,pos2)]
    NOTE: expects df already shifted (pos1-1 if needed).
    """
    out = df[[chr_col, p1_col, p2_col]].copy()
    out[p1_col] = pd.to_numeric(out[p1_col], errors="coerce")
    out[p2_col] = pd.to_numeric(out[p2_col], errors="coerce")
    out = out.dropna(subset=[chr_col, p1_col, p2_col]).copy()

    p1 = out[p1_col].astype(np.int64).to_numpy()
    p2 = out[p2_col].astype(np.int64).to_numpy()

    start = np.minimum(p1, p2).astype(np.int64)
    end   = np.maximum(p1, p2).astype(np.int64)

    # clip + sanity
    start = np.clip(start, 0, None).astype(np.int64)
    end   = np.clip(end, 0, None).astype(np.int64)

    bed = pd.DataFrame({
        "chr": out[chr_col].astype(str).to_numpy(),
        "start": start,
        "end": end
    })[["chr","start","end"]]

    bed = bed[bed["end"] > bed["start"]].copy()
    return bed

# ============================================================
# ✅ CHANGED: distal_end directional towards stripe interior (one-sided 20kb)
# Logic requested:
#   - if pos1 == pos3  => distal_end = pos4, interval = [distal_end-20kb, distal_end]
#   - if pos2 == pos4  => distal_end = pos3, interval = [distal_end, distal_end+20kb]
# Notes:
#   - Uses 20kb = 2*flank (with flank=10kb kept)
#   - Adds robust fallbacks for ambiguous rows (rare)
# ============================================================
def to_bed_df_distal_directional_interior(df: pd.DataFrame, flank: int = 10_000) -> pd.DataFrame:
    chr_col = "stripe_chr2"

    out = df[[chr_col, "stripe_pos1", "stripe_pos2", "stripe_pos3", "stripe_pos4"]].copy()
    p1 = out["stripe_pos1"].astype(np.int64).to_numpy()
    p2 = out["stripe_pos2"].astype(np.int64).to_numpy()
    p3 = out["stripe_pos3"].astype(np.int64).to_numpy()
    p4 = out["stripe_pos4"].astype(np.int64).to_numpy()

    L = int(2 * flank)

    # default
    distal = np.full_like(p1, fill_value=-1, dtype=np.int64)
    start  = np.full_like(p1, fill_value=-1, dtype=np.int64)
    end    = np.full_like(p1, fill_value=-1, dtype=np.int64)

    # primary requested cases
    case_left  = (p1 == p3)   # => distal_end = p4, [distal-L, distal]
    case_right = (p2 == p4)   # => distal_end = p3, [distal, distal+L]

    if np.any(case_left):
        distal[case_left] = p4[case_left]
        start[case_left]  = np.clip(distal[case_left] - L, 0, None)
        end[case_left]    = distal[case_left]

    if np.any(case_right):
        distal[case_right] = p3[case_right]
        start[case_right]  = distal[case_right]
        end[case_right]    = distal[case_right] + L

    # fallbacks for other shared-boundary patterns
    unset = (start < 0) | (end < 0) | (distal < 0)

    case_left2  = unset & (p1 == p4)  # share left boundary via p4 -> distal_end=p3 (left one-sided)
    if np.any(case_left2):
        distal[case_left2] = p3[case_left2]
        start[case_left2]  = np.clip(distal[case_left2] - L, 0, None)
        end[case_left2]    = distal[case_left2]

    unset = (start < 0) | (end < 0) | (distal < 0)

    case_right2 = unset & (p2 == p3)  # share right boundary via p3 -> distal_end=p4 (right one-sided)
    if np.any(case_right2):
        distal[case_right2] = p4[case_right2]
        start[case_right2]  = distal[case_right2]
        end[case_right2]    = distal[case_right2] + L

    # final fallback: choose farther from center, direction by relative position
    unset = (start < 0) | (end < 0) | (distal < 0)
    if np.any(unset):
        center = ((p1 + p2) // 2).astype(np.int64)
        d3 = np.abs(p3 - center)
        d4 = np.abs(p4 - center)
        choose_p3 = d3 >= d4
        distal_pick = np.where(choose_p3, p3, p4).astype(np.int64)

        distal[unset] = distal_pick[unset]
        go_left = distal[unset] < center[unset]
        start[unset] = np.where(go_left, np.clip(distal[unset] - L, 0, None), distal[unset]).astype(np.int64)
        end[unset]   = np.where(go_left, distal[unset], distal[unset] + L).astype(np.int64)

    bed = pd.DataFrame({
        "chr": out[chr_col].astype(str).to_numpy(),
        "start": start.astype(np.int64),
        "end": end.astype(np.int64),
    })[["chr","start","end"]]

    bed = bed[bed["end"] > bed["start"]].copy()
    return bed

def cross_dedup_fg_bg(fg: pd.DataFrame, bg: pd.DataFrame):
    """
    cross dedup between FG and BG, based on exact (chr,start,end) equality.
    Returns: (fg2, bg2, shared_n)
    """
    if fg.empty and bg.empty:
        return fg, bg, 0

    fg2 = fg.copy()
    bg2 = bg.copy()

    fg2["_key"] = list(zip(fg2["chr"], fg2["start"], fg2["end"])) if not fg2.empty else []
    bg2["_key"] = list(zip(bg2["chr"], bg2["start"], bg2["end"])) if not bg2.empty else []

    fg_set = set(fg2["_key"]) if not fg2.empty else set()
    bg_set = set(bg2["_key"]) if not bg2.empty else set()

    shared = fg_set & bg_set
    shared_n = len(shared)

    if shared_n == 0:
        return fg2.drop(columns=["_key"], errors="ignore"), bg2.drop(columns=["_key"], errors="ignore"), 0

    fg2 = fg2[~fg2["_key"].isin(shared)].copy()
    bg2 = bg2[~bg2["_key"].isin(shared)].copy()


    fg2 = fg2.drop(columns=["_key"], errors="ignore")
    bg2 = bg2.drop(columns=["_key"], errors="ignore")
    return fg2, bg2, shared_n

# ============================================================
# main
# ============================================================
need_cols_all = ["stripe_chr","stripe_pos1","stripe_pos2","stripe_pos3","stripe_pos4"]

for mode in PROX_MODES:
    for window in WINDOW_LIST:
        # ✅ new layout: OUT_BASE/mode/window
        wdir = os.path.join(OUT_BASE, mode, str(int(window)))
        if not os.path.isdir(wdir):
            print("[WARN] missing (mode,window) dir:", wdir)
            continue

        out_bed_root = os.path.join(wdir, BED_DIRNAME)
        os.makedirs(out_bed_root, exist_ok=True)

        fg_glob = os.path.join(wdir, FG_TSV_TMPL.format(ct="*"))
        bg_glob = os.path.join(wdir, BG_TSV_TMPL.format(ct="*"))

        fg_files = sorted(glob.glob(fg_glob))
        bg_files = sorted(glob.glob(bg_glob))

        fg_cts = {extract_ct_from_filename(os.path.basename(fp), FG_TSV_TMPL) for fp in fg_files}
        fg_cts = {x for x in fg_cts if x is not None}

        bg_cts = {extract_ct_from_filename(os.path.basename(fp), BG_TSV_TMPL) for fp in bg_files}
        bg_cts = {x for x in bg_cts if x is not None}

        cts = sorted((fg_cts | bg_cts) & set(selected_celltypes))

        print("\n" + "="*120)
        print(f"[MODE] {mode} | [WINDOW] {window} | ct_total={len(cts)} | fg_ct={len(fg_cts)} | bg_ct={len(bg_cts)}")
        print("="*120)
        print("[INFO] SHIFT: stripe_pos1 -=1, stripe_pos3 -=1 (pos2/pos4 unchanged)")
        print(f"[INFO] SLICE: interval -> {SLICE_BP}bp bins BEFORE dedup")
        print("[INFO] ANCHOR: use full [pos1,pos2] region (no center±10kb)")
        print("[INFO] DISTAL: directional one-sided 20kb towards stripe interior")
        print("       if pos1==pos3 => distal=pos4, [distal-20kb, distal]")
        print("       if pos2==pos4 => distal=pos3, [distal, distal+20kb]")

        for ct in cts:
            ct_safe = safe_ct_name(ct)
            fg_fp = os.path.join(wdir, FG_TSV_TMPL.format(ct=ct))
            bg_fp = os.path.join(wdir, BG_TSV_TMPL.format(ct=ct))

            if not os.path.exists(fg_fp):
                print(f"[SKIP] ct={ct_safe} missing FG: {fg_fp}")
                continue
            if not os.path.exists(bg_fp):
                print(f"[SKIP] ct={ct_safe} missing BG: {bg_fp}")
                continue

            out_ct_dir = os.path.join(out_bed_root, ct_safe)
            os.makedirs(out_ct_dir, exist_ok=True)

            fg_raw = pd.read_csv(fg_fp, sep="\t", dtype=str)
            bg_raw = pd.read_csv(bg_fp, sep="\t", dtype=str)

            must_have_cols(fg_raw, need_cols_all, fg_fp)
            must_have_cols(bg_raw, need_cols_all, bg_fp)

            # ✅ Step 1: shift pos1/pos3 by -1
            fg = shift_pos1_pos3_inplace(fg_raw)
            bg = shift_pos1_pos3_inplace(bg_raw)

            # =====================================================
            # A) anchor:
            #   region [pos1,pos2] -> slice 200bp -> internal dedup -> cross dedup
            # =====================================================
            fg_anchor_region = to_bed_df_anchor_region(
                fg, "stripe_chr", "stripe_pos1", "stripe_pos2"
            )
            bg_anchor_region = to_bed_df_anchor_region(
                bg, "stripe_chr", "stripe_pos1", "stripe_pos2"
            )

            fg_anchor = internal_dedup(slice_bed_into_bins(fg_anchor_region, bin_size=SLICE_BP))
            bg_anchor = internal_dedup(slice_bed_into_bins(bg_anchor_region, bin_size=SLICE_BP))

            fg_anchor2, bg_anchor2, shared_anchor = cross_dedup_fg_bg(
                fg_anchor, bg_anchor
            )

            write_bed(
                fg_anchor2,
                os.path.join(out_ct_dir, "stripe_anchor.bed"),
                f"FG_{ct_safe}_anchor_{mode}_w{int(window)}"
            )
            write_bed(
                bg_anchor2,
                os.path.join(out_ct_dir, "background_stripe_anchor.bed"),
                f"BG_{ct_safe}_anchor_{mode}_w{int(window)}"
            )

            # =====================================================
            # B) distal_end (directional):
            #   one-sided 20kb -> slice 200bp -> internal dedup -> cross dedup
            # =====================================================
            fg_distal_1side = to_bed_df_distal_directional_interior(fg, flank=DISTAL_FLANK)
            bg_distal_1side = to_bed_df_distal_directional_interior(bg, flank=DISTAL_FLANK)

            fg_distal = internal_dedup(slice_bed_into_bins(fg_distal_1side, bin_size=SLICE_BP))
            bg_distal = internal_dedup(slice_bed_into_bins(bg_distal_1side, bin_size=SLICE_BP))

            fg_distal2, bg_distal2, shared_distal = cross_dedup_fg_bg(
                fg_distal, bg_distal
            )

            write_bed(
                fg_distal2,
                os.path.join(out_ct_dir, "stripe_distal_end.bed"),
                f"FG_{ct_safe}_distal_{mode}_w{int(window)}"
            )
            write_bed(
                bg_distal2,
                os.path.join(out_ct_dir, "background_stripe_distal_end.bed"),
                f"BG_{ct_safe}_distal_{mode}_w{int(window)}"
            )

            print(
                f"[OK] mode={mode} window={window} ct={ct_safe} -> {out_ct_dir} | "
                f"shared(anchor)={shared_anchor} shared(distal)={shared_distal} | "
                f"anchor_n(FG/BG)={len(fg_anchor2)}/{len(bg_anchor2)} distal_n(FG/BG)={len(fg_distal2)}/{len(bg_distal2)}"
            )

print("\n[DONE] Exported per-(mode,window) per-celltype BED files.")'''


# Map significant motifs to mouse genes in R
MAPPING_R = r'''suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(JASPAR2022)
  library(TFBSTools)
  library(org.Mm.eg.db) # mouse annotation
  library(AnnotationDbi)
})

# ============================================================
# PATHS (路径设置)
# ============================================================
HOMER_BASE <- "__FIGURE_6G_WORKING_DIR__/homer_from_pairs_per_ct_3beds_200bp_anchorall_distalenddirection"
OUT_DIR    <- "__FIGURE_6G_WORKING_DIR__/motif_to_mouse_genes_by_200bp_anchorall_distalenddirection"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

GENE_LIST_PATH <- "__RNA_GENES__"

# ============================================================
# PARAMETERS
# ============================================================
Q_CUTOFF <- 0.05
PVAL_COL_PREFERRED <- "q-value (Benjamini)"

# ✅ 3 modes (必须和 bash 输出的目录一致：mode_<mode>)
PROX_MODES <- c("one_side")

# ✅ tags (必须和你跑 HOMER 的输出目录一致)
TAGS <- c("anchor", "distal_end")

# ============================================================
# Helpers
# ============================================================
normalize_celltype <- function(s) {
  s <- gsub(" ", "_", trimws(as.character(s)))
  gsub("_+", "_", s)
}

norm_tf <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("\\s+", "", x)
  x <- gsub("[-._/]", "", x)
  x
}

to_mouse_symbol_case <- function(x) {
  x <- as.character(x)
  if (is.na(x) || x == "") return(NA_character_)
  paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))
}

is_family_like <- function(x) {
  x0 <- toupper(trimws(as.character(x)))
  grepl("^(AP1|NFKB|ETS|HOX|EBOX|BHLH|ATF|CREB|FORKHEAD|HOMEODOMAIN|SOX)$", x0)
}

# ------------------------------------------------------------
# ✅ NEW: scan modes/windows/celltypes for NEW layout
# Layout:
#   HOMER_BASE/mode_<mode>/window_<W>/<celltype>/<tag>.TOP25_vs_BG/knownResults.txt
# ------------------------------------------------------------
scan_modes <- function(base) {
  mdirs <- list.dirs(base, full.names = TRUE, recursive = FALSE)
  bns <- basename(mdirs)
  m <- str_match(bns, "^mode_(.+)$")
  modes <- m[,2]
  modes <- modes[!is.na(modes)]
  modes <- vapply(modes, normalize_celltype, character(1))
  sort(unique(modes))
}

scan_windows_for_mode <- function(base, mode) {
  mdir <- file.path(base, sprintf("mode_%s", mode))
  if (!dir.exists(mdir)) return(integer())
  wdirs <- list.dirs(mdir, full.names = TRUE, recursive = FALSE)
  bns <- basename(wdirs)
  m <- str_match(bns, "^window_(\\d+)$")
  ws <- suppressWarnings(as.integer(m[,2]))
  ws <- ws[!is.na(ws)]
  sort(unique(ws))
}

scan_celltypes_for_mode_window <- function(base, mode, window) {
  wdir <- file.path(base, sprintf("mode_%s", mode), sprintf("window_%d", as.integer(window)))
  if (!dir.exists(wdir)) return(character())
  ctdirs <- list.dirs(wdir, full.names = TRUE, recursive = FALSE)
  cts <- basename(ctdirs)
  cts <- vapply(cts, normalize_celltype, character(1))
  sort(unique(cts))
}

knownresults_path <- function(base, mode, window, celltype, tag) {
  file.path(base,
            sprintf("mode_%s", mode),
            sprintf("window_%d", as.integer(window)),
            celltype,
            sprintf("%s.TOP25_vs_BG", tag),
            "knownResults.txt")
}

find_pval_col <- function(dt) {
  cn <- names(dt)
  if (PVAL_COL_PREFERRED %in% cn) return(PVAL_COL_PREFERRED)
  cn_low <- tolower(cn)
  hit <- which(grepl("q-value", cn_low) | grepl("p-value", cn_low) | cn_low %in% c("q", "p"))
  if (length(hit) >= 1) return(cn[hit[1]])
  stop(sprintf("Cannot find p/q-value column. Columns=%s", paste(cn, collapse=",")))
}

extract_tf_token_from_homer_name <- function(motif_name) {
  x <- trimws(as.character(motif_name))
  x <- str_split_fixed(x, "/", 2)[,1]
  x <- str_split_fixed(x, "\\(", 2)[,1]
  x <- str_split_fixed(x, ",", 2)[,1]
  trimws(x)
}

# ============================================================
# 0) Load Gene List (Validation Dictionary)
# ============================================================
message("[INFO] Loading COMPLETE gene list from: ", GENE_LIST_PATH)
gt <- fread(GENE_LIST_PATH, header = FALSE)
if (ncol(gt) >= 2) {
  gene_symbols <- unique(as.character(gt[[2]]))
} else {
  gene_symbols <- unique(as.character(gt[[1]]))
}
gene_symbols <- gene_symbols[!is.na(gene_symbols) & gene_symbols != ""]
gene_set <- unique(gene_symbols)
gene_set_norm <- unique(norm_tf(gene_set))
message(sprintf("[INFO] Valid gene symbols loaded: %d (used for validation only)", length(gene_set)))

gene_exists <- function(g) {
  if (is.na(g) || g == "") return(FALSE)
  g %in% gene_set
}
gene_exists_norm <- function(g) {
  if (is.na(g) || g == "") return(FALSE)
  norm_tf(g) %in% gene_set_norm
}

# ============================================================
# 1) Load JASPAR (mouse CORE)
# ============================================================
message("[INFO] Loading JASPAR2022 mouse CORE matrices ...")
pfms <- getMatrixSet(JASPAR2022, opts = list(species = 10090, collection = "CORE"))
jaspar_map <- rbindlist(lapply(pfms, function(p) {
  data.table(
    jaspar_matrix_id = ID(p),
    jaspar_tf_name   = name(p)
  )
}))
jaspar_map <- unique(jaspar_map)
jaspar_map[, tf_norm := norm_tf(jaspar_tf_name)]

# ============================================================
# 2) Manual Alias Map (HIGH-CONFIDENCE ONLY)
# ============================================================
alias_map <- data.table(
  alias = c(
    "PU.1",
    "GATA-1", "GATA1",
    "GATA-2", "GATA2",
    "OCT4",
    "NANOG",
    "SOX2",
    "NFkB-p65", "p65",
    "NFkB-p50", "p50",
    "EKLF",
    "BORIS",
    "Chop",
    "Nur77",
    "Srebp2",
    "REST-NRSF",
    "Fra2",
    "RORg", "RORgt",
    "FXR",
    "Pit1+1bp",
    "TR4",
    "GFY-Staf"
  ),
  gene = c(
    "Spi1",
    "Gata1", "Gata1",
    "Gata2", "Gata2",
    "Pou5f1",
    "Nanog",
    "Sox2",
    "Rela", "Rela",
    "Nfkb1","Nfkb1",
    "Klf1",
    "Ctcfl",
    "Ddit3",
    "Nr4a1",
    "Srebf2",
    "Rest",
    "Fosl2",
    "Rorc", "Rorc",
    "Nr1h4",
    "Pou1f1",
    "Nr2c2",
    "Zfp143"
  )
)
alias_map[, alias_norm := norm_tf(alias)]
alias_map[, gene_mouse := gene]

# ============================================================
# 3) Mapper: Dictionary-Validated Mapping
# ============================================================
map_one_tf_token <- function(tf_token_raw) {
  if (is.na(tf_token_raw) || tf_token_raw == "") {
    return(list(gene = NA_character_, source = "empty", jaspar_matrix_id = NA_character_))
  }
  tf_token <- trimws(tf_token_raw)
  key <- norm_tf(tf_token)

  # A) Direct match in gene list
  if (gene_exists(tf_token)) {
    return(list(gene = tf_token, source = "exact_match", jaspar_matrix_id = NA_character_))
  }

  # B) Normalized match
  if (gene_exists_norm(tf_token)) {
    cand <- gene_set[norm_tf(gene_set) == norm_tf(tf_token)]
    gene_pick <- if (length(cand) >= 1) cand[1] else to_mouse_symbol_case(tf_token)
    return(list(gene = gene_pick, source = "norm_match", jaspar_matrix_id = NA_character_))
  }

  # C) Mouse-case match
  tf_mouse <- to_mouse_symbol_case(tf_token)
  if (!is.na(tf_mouse) && gene_exists(tf_mouse)) {
    return(list(gene = tf_mouse, source = "mouse_case_match", jaspar_matrix_id = NA_character_))
  }

  # D) Manual alias map
  hit_a <- alias_map[alias_norm == key]
  if (nrow(hit_a) >= 1) {
    g <- hit_a$gene_mouse[1]
    if (gene_exists(g) || gene_exists_norm(g)) {
      cand <- gene_set[norm_tf(gene_set) == norm_tf(g)]
      gene_pick <- if (length(cand) >= 1) cand[1] else g
      return(list(gene = gene_pick, source = "manual_alias", jaspar_matrix_id = NA_character_))
    }
  }

  # D-2) org.Mm.eg.db ALIAS -> SYMBOL
  queries <- c(tf_token)
  if (grepl("^NFkB-", tf_token, ignore.case = TRUE)) {
    queries <- c(queries, sub("^NFkB-", "", tf_token, ignore.case = TRUE))
  }

  for (q in queries) {
    hit_sym <- tryCatch(
      AnnotationDbi::mapIds(org.Mm.eg.db, keys = q, column = "SYMBOL",
                            keytype = "ALIAS", multiVals = "first"),
      error = function(e) NA_character_
    )

    if (!is.na(hit_sym)) {
      if (gene_exists(hit_sym)) {
        return(list(gene = hit_sym, source = paste0("OrgDb(", q, ")"), jaspar_matrix_id = NA_character_))
      }
      hit_mouse_case <- to_mouse_symbol_case(hit_sym)
      if (!is.na(hit_mouse_case) && gene_exists(hit_mouse_case)) {
        return(list(gene = hit_mouse_case, source = paste0("OrgDb_Case(", q, ")"), jaspar_matrix_id = NA_character_))
      }
    }
  }

  # E) JASPAR match
  hit_j <- jaspar_map[tf_norm == key]
  if (nrow(hit_j) >= 1) {
    g0 <- hit_j$jaspar_tf_name[1]
    g1 <- g0
    g2 <- to_mouse_symbol_case(g0)

    if (gene_exists(g1) || gene_exists_norm(g1)) {
      cand <- gene_set[norm_tf(gene_set) == norm_tf(g1)]
      gene_pick <- if (length(cand) >= 1) cand[1] else g1
      return(list(gene = gene_pick, source = "JASPAR_match", jaspar_matrix_id = hit_j$jaspar_matrix_id[1]))
    }
    if (!is.na(g2) && (gene_exists(g2) || gene_exists_norm(g2))) {
      cand <- gene_set[norm_tf(gene_set) == norm_tf(g2)]
      gene_pick <- if (length(cand) >= 1) cand[1] else g2
      return(list(gene = gene_pick, source = "JASPAR_match_case", jaspar_matrix_id = hit_j$jaspar_matrix_id[1]))
    }
  }

  # F) family-like skip
  if (is_family_like(tf_token)) {
    return(list(gene = NA_character_, source = "family_skip", jaspar_matrix_id = NA_character_))
  }

  list(gene = NA_character_, source = "unmapped", jaspar_matrix_id = NA_character_)
}

# ============================================================
# Read + Filter knownResults
# ============================================================
read_sig_from_knownresults <- function(fp, q_cutoff) {
  dt <- fread(fp, sep = "\t", header = TRUE, data.table = TRUE, showProgress = FALSE)
  if (!("Motif Name" %in% names(dt))) stop(sprintf("[%s] Missing 'Motif Name'", fp))

  qcol <- find_pval_col(dt)
  dt[, qval := suppressWarnings(as.numeric(get(qcol)))]
  dt <- dt[!is.na(qval)]
  dt[, tf_token_raw := extract_tf_token_from_homer_name(`Motif Name`)]

  setorder(dt, qval)
  dt <- dt[!duplicated(tf_token_raw), .(`Motif Name`, tf_token_raw, qval)]
  dt <- dt[qval <= q_cutoff]
  dt
}

# ============================================================
# Main Scan Loop (mode x window x tag x celltype)
# ============================================================
modes_found <- scan_modes(HOMER_BASE)
message(sprintf("[INFO] Modes found under HOMER_BASE: %s",
                ifelse(length(modes_found)>0, paste(modes_found, collapse=", "), "(none)")))

modes_use <- intersect(PROX_MODES, modes_found)
if (length(modes_use) == 0) {
  stop(sprintf("[FATAL] None of PROX_MODES found. PROX_MODES=%s | found=%s",
               paste(PROX_MODES, collapse=","), paste(modes_found, collapse=",")))
}
message(sprintf("[INFO] Modes used: %s", paste(modes_use, collapse = ", ")))
message(sprintf("[INFO] TAGS: %s | q<=%.3g", paste(TAGS, collapse = ", "), Q_CUTOFF))

all_rows <- list()

for (mode in modes_use) {
  windows <- scan_windows_for_mode(HOMER_BASE, mode)
  if (length(windows) == 0) next
  message(sprintf("[INFO] mode=%s windows: %s", mode, paste(windows, collapse=", ")))

  for (window in windows) {
    celltypes <- scan_celltypes_for_mode_window(HOMER_BASE, mode, window)
    if (length(celltypes) == 0) next

    for (tag in TAGS) {
      for (ct in celltypes) {
        fp <- knownresults_path(HOMER_BASE, mode, window, ct, tag)
        if (!file.exists(fp)) next

        sig_dt <- tryCatch(
          read_sig_from_knownresults(fp, Q_CUTOFF),
          error = function(e) {
            message(sprintf("[WARN] parse failed: %s | %s", fp, e$message))
            NULL
          }
        )
        if (is.null(sig_dt) || nrow(sig_dt) == 0) next

        # add meta columns
        sig_dt[, `:=`(mode = mode, window = window, tag = tag, celltype = ct)]

        # ============================================================
        # ✅ FIXED: row-wise split + unnest (NO length mismatch)
        # ============================================================
        base_dt <- sig_dt[, .(
          mode, window, tag, celltype,
          motif_name = `Motif Name`,
          tf_token_raw = tf_token_raw,
          qval = qval
        )]

        # guard NA
        base_dt[is.na(tf_token_raw), tf_token_raw := ""]

        # per-row split to list-column
        base_dt[, tf_token_list := strsplit(as.character(tf_token_raw), ":", fixed = TRUE)]

        # unnest
        exp_dt <- base_dt[, .(
          tf_token = trimws(unlist(tf_token_list))
        ), by = .(mode, window, tag, celltype, motif_name, tf_token_raw, qval)]

        exp_dt <- exp_dt[tf_token != "" & !is.na(tf_token)]

        if (nrow(exp_dt) == 0) next

        # mapping
        mapped_list <- lapply(exp_dt$tf_token, map_one_tf_token)
        exp_dt[, mapped_gene_best := vapply(mapped_list, `[[`, character(1), "gene")]
        exp_dt[, map_source_best  := vapply(mapped_list, `[[`, character(1), "source")]
        exp_dt[, jaspar_matrix_id := vapply(mapped_list, `[[`, character(1), "jaspar_matrix_id")]

        all_rows[[length(all_rows) + 1]] <- exp_dt
      }
    }
  }
}

res <- rbindlist(all_rows, fill = TRUE)
if (nrow(res) == 0) stop("[DONE] No significant motifs found across all combos.")

# ============================================================
# Output
# ============================================================
out_all <- file.path(OUT_DIR, sprintf("sigTF_mapped_fullListValidated.qLe%.3g.ALL_modes.tsv", Q_CUTOFF))
fwrite(res, out_all, sep = "\t")
message(sprintf("[OK] Wrote: %s (rows=%d)", out_all, nrow(res)))

unmapped <- unique(res[is.na(mapped_gene_best) | mapped_gene_best == "", .(tf_token, map_source_best)])
out_unmapped <- file.path(OUT_DIR, sprintf("UNMAPPED_tf_tokens.qLe%.3g.ALL_modes.tsv", Q_CUTOFF))
fwrite(unmapped, out_unmapped, sep = "\t")
message(sprintf("[OK] Wrote unmapped list: %s (n=%d)", out_unmapped, nrow(unmapped)))

message("[DONE] Mapping complete across modes/windows/tags/celltypes.")'''


# Expression fractions from raw counts, by cell type and across all cells
EXPRESSION_SOURCE = r'''# 9.判断gene是否有表达（raw counts，不做预处理）
# + 同时计算两套表达比例：in_ct 与 ALLcells
# + 统计每个 mode/window/tag 下：表达过滤后 rows/genes / HOMER显著motif 的比例（合计所有celltype）

import os
import re
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import scanpy as sc
from collections import defaultdict

# ============================================================
# INPUT / OUTPUT
# ============================================================
IN_TSV = "__FIGURE_6G_WORKING_DIR__/motif_to_mouse_genes_by_200bp_anchorall_distalenddirection/sigTF_mapped_fullListValidated.qLe0.05.ALL_modes.tsv"

OUT_TSV = IN_TSV.replace(".tsv", ".addExpr10pct.byCelltype_AND_ALLcells.rawCounts.tsv")

TENX_DIR = "__RNA_DIR__"
META_PATH = "__METADATA__"

# ============================================================
# HOMER knownResults base (for counting significant motifs)
# ============================================================
HOMER_BASE = "__FIGURE_6G_WORKING_DIR__/homer_from_pairs_per_ct_3beds_200bp_anchorall_distalenddirection"
Q_CUTOFF = 0.05
PVAL_COL_PREFERRED = "q-value (Benjamini)"

# expression criterion
MIN_EXPR_FRAC = 0.10   # 10%
EXPR_THRES = 0.0       # detected if >0 in raw counts

OUT_SUMMARY_TSV = OUT_TSV.replace(".tsv", ".HOMERratio.byModeWindowTag.tsv")

# ============================================================
# Helpers
# ============================================================
def normalize_celltype(s: str) -> str:
    return re.sub(r"_+", "_", str(s).strip().replace(" ", "_"))

def normalize_mode(s: str) -> str:
    # mode 名字你定义的是 both_ext / anchor_only / one_side
    return re.sub(r"_+", "_", str(s).strip())

def split_genes(x: str):
    if x is None:
        return []
    s = str(x).strip()
    if s == "" or s.lower() in {"na", "nan", "none"}:
        return []
    parts = re.split(r"[;,|]+", s)
    return [p.strip() for p in parts if p.strip()]

def fraction_expressed(X_col, thres=0.0):
    """
    X_col: (n_cells, 1) sparse/dense
    return fraction of cells with expr > thres
    raw counts (no normalization/log1p)
    """
    n = X_col.shape[0]
    if n == 0:
        return np.nan
    if sp.issparse(X_col):
        if thres <= 0:
            return X_col.getnnz() / n
        else:
            return int(np.sum(X_col.data > thres)) / n
    else:
        arr = np.asarray(X_col).reshape(-1)
        return float(np.mean(arr > thres))

# ---------- HOMER helpers ----------
def shorten_motif_name(x: str) -> str:
    s = str(x).strip()
    s = s.split("/", 1)[0].strip()
    s = s.split("(", 1)[0].strip()
    s = s.split(",", 1)[0].strip()
    return s

def find_pval_col(df: pd.DataFrame) -> str:
    if PVAL_COL_PREFERRED in df.columns:
        return PVAL_COL_PREFERRED
    cols_low = {c.lower(): c for c in df.columns}
    for k, orig in cols_low.items():
        kk = k.strip()
        if ("q-value" in kk) or ("p-value" in kk) or (kk in ["q", "p"]):
            return orig
    raise ValueError(f"Cannot find p/q-value column. Columns={list(df.columns)}")

def knownresults_path(base: str, mode: str, window: int, celltype: str, tag: str) -> str:
    """
    NEW layout:
      HOMER_BASE/mode_<mode>/window_<W>/<ct>/<tag>.TOP25_vs_BG/knownResults.txt
    """
    return os.path.join(
        base,
        f"mode_{normalize_mode(mode)}",
        f"window_{int(window)}",
        str(celltype),
        f"{tag}.TOP25_vs_BG",
        "knownResults.txt"
    )

def load_knownResults_motif_to_q_all(fp: str) -> pd.Series:
    df = pd.read_csv(fp, sep="\t", dtype=str)
    if "Motif Name" not in df.columns:
        raise ValueError(f"[{fp}] Missing 'Motif Name'. Columns={list(df.columns)}")
    qcol = find_pval_col(df)
    df = df.rename(columns={qcol: "qval_raw"}).copy()
    df["qval_raw"] = pd.to_numeric(df["qval_raw"], errors="coerce")
    df = df.dropna(subset=["qval_raw"]).copy()
    df["motif_short"] = df["Motif Name"].map(shorten_motif_name)
    df = df.sort_values("qval_raw", ascending=True)
    df = df.drop_duplicates(subset="motif_short", keep="first")
    return pd.Series(df["qval_raw"].astype(float).values, index=df["motif_short"].astype(str))

# ============================================================
# Step 1. Load TF->gene table
# ============================================================
df = pd.read_csv(IN_TSV, sep="\t", dtype=str)
print(f"[INFO] Loaded mapping table: {IN_TSV} (rows={df.shape[0]}, cols={df.shape[1]})")

# ---- must have mode/window/tag ----
for must in ["mode", "window", "tag"]:
    if must not in df.columns:
        raise ValueError(f"IN_TSV must contain column '{must}'. Columns={list(df.columns)}")

ct_col = None
for c in ["celltype", "Celltype", "cell_type", "Cell type"]:
    if c in df.columns:
        ct_col = c
        break
if ct_col is None:
    raise ValueError(f"Cannot find celltype column in mapping table. Columns={list(df.columns)}")

gene_col = None
for c in ["mapped_gene_best", "mapped_gene", "mapped_gene_best2", "gene", "Gene"]:
    if c in df.columns:
        gene_col = c
        break
if gene_col is None:
    raise ValueError(f"Cannot find mapped gene column in mapping table. Columns={list(df.columns)}")

df["mode_norm"] = df["mode"].map(normalize_mode)
df["celltype_norm"] = df[ct_col].map(normalize_celltype)
df["_gene_list"] = df[gene_col].map(split_genes)

all_genes_needed = sorted(set(g for genes in df["_gene_list"] for g in genes))
print(f"[INFO] Unique genes needed from table: {len(all_genes_needed)}")

# ============================================================
# Step 2. Load 10x raw counts + metadata filter
# ============================================================
print("[INFO] Loading 10x matrix (raw counts)...")
X = scipy.io.mmread(os.path.join(TENX_DIR, "matrix.mtx")).tocsr()

genes = pd.read_csv(os.path.join(TENX_DIR, "genes.tsv"), sep="\t", header=None, dtype=str)
barcodes = pd.read_csv(os.path.join(TENX_DIR, "barcodes.tsv"), header=None, dtype=str)[0].tolist()
gene_names = genes.iloc[:, 1].astype(str).tolist() if genes.shape[1] >= 2 else genes.iloc[:, 0].astype(str).tolist()

adata_all = sc.AnnData(X.T)  # cells x genes
adata_all.var_names = pd.Index(gene_names, dtype=str)
adata_all.obs_names = pd.Index(barcodes, dtype=str)

print("[INFO] Attaching metadata celltype and filtering valid cells...")
meta = pd.read_csv(META_PATH, sep="\t", dtype=str)
if "Cellname" not in meta.columns:
    raise ValueError("META missing Cellname")

meta_ct_col = None
for k in ["Cell type", "cell type", "celltype", "Celltype", "cell_type"]:
    if k in meta.columns:
        meta_ct_col = k
        break
if meta_ct_col is None:
    raise ValueError(f"META missing cell type column. Columns={list(meta.columns)}")

meta["celltype_norm"] = meta[meta_ct_col].map(normalize_celltype)
meta = meta.set_index("Cellname")

adata_all.obs["celltype_norm"] = meta.reindex(adata_all.obs_names)["celltype_norm"]
adata_all = adata_all[~adata_all.obs["celltype_norm"].isna()].copy()
adata_all.obs["celltype_norm"] = adata_all.obs["celltype_norm"].astype("category")

print(f"[INFO] Cells after filtering by metadata: {adata_all.n_obs}, genes: {adata_all.n_vars}")
print("[INFO] NOTE: No preprocessing applied. Using raw counts.")

# ============================================================
# Step 3. Build caches:
#   A) frac_cache_inct: (ct,gene) -> frac within that ct
#   B) frac_cache_all: gene -> frac across ALL cells
# ============================================================
genes_in_adata = set(adata_all.var_names)
genes_query = [g for g in all_genes_needed if g in genes_in_adata]
missing_genes = [g for g in all_genes_needed if g not in genes_in_adata]
print(f"[INFO] Genes in adata: {len(genes_query)} | missing in adata: {len(missing_genes)}")

if len(missing_genes) > 0:
    miss_path = OUT_TSV.replace(".tsv", ".missingGenes.tsv")
    pd.DataFrame({"missing_gene": missing_genes}).to_csv(miss_path, sep="\t", index=False)
    print(f"[OK] Wrote missing genes list: {miss_path}")

gene_to_idx = {g: i for i, g in enumerate(adata_all.var_names)}

# 3A) ALLcells cache (gene -> frac)
print("[INFO] Building ALLcells fraction cache...")
frac_cache_all = {}
for g in genes_query:
    idx = gene_to_idx[g]
    frac_cache_all[g] = fraction_expressed(adata_all.X[:, idx], thres=EXPR_THRES)
print(f"[INFO] Cached ALLcells fractions: {len(frac_cache_all)}")

# 3B) in-ct cache only for needed pairs
pairs_needed = set()
for ct, genes_list in zip(df["celltype_norm"].values, df["_gene_list"].values):
    for g in genes_list:
        if g in gene_to_idx:
            pairs_needed.add((ct, g))
print(f"[INFO] Pairs needed (ct,gene): {len(pairs_needed)}")

ct_to_genes = defaultdict(set)
for ct, g in pairs_needed:
    ct_to_genes[ct].add(g)

print("[INFO] Building in-ct fraction cache...")
frac_cache_inct = {}
for ct in sorted(ct_to_genes.keys()):
    mask = (adata_all.obs["celltype_norm"] == ct).values
    n_ct = int(mask.sum())
    if n_ct == 0:
        continue
    genes_ct = sorted(ct_to_genes[ct])
    var_idx = [gene_to_idx[g] for g in genes_ct]
    X_sub = adata_all.X[mask, :][:, var_idx]  # slice once
    for j, g in enumerate(genes_ct):
        frac_cache_inct[(ct, g)] = fraction_expressed(X_sub[:, j], thres=EXPR_THRES)
print(f"[INFO] Cached in-ct fractions: {len(frac_cache_inct)}")

# ============================================================
# Step 4. Add BOTH sets of columns:
#   - expr_frac_max_in_ct, expr_ge10pct_in_ct
#   - expr_frac_max_ALLcells, expr_ge10pct_ALLcells
# ============================================================
expr_frac_best_inct = []
expr_ge10pct_inct = []
expr_frac_best_all = []
expr_ge10pct_all = []

for ct, genes_list in zip(df["celltype_norm"].values, df["_gene_list"].values):
    if not genes_list:
        expr_frac_best_inct.append(np.nan)
        expr_ge10pct_inct.append(False)
        expr_frac_best_all.append(np.nan)
        expr_ge10pct_all.append(False)
        continue

    # in_ct
    fr_inct = [frac_cache_inct.get((ct, g), np.nan) for g in genes_list]
    fr_inct_num = [x for x in fr_inct if np.isfinite(x)]
    max_inct = max(fr_inct_num) if len(fr_inct_num) else np.nan
    ok_inct = bool(np.isfinite(max_inct) and max_inct >= MIN_EXPR_FRAC)

    # ALLcells
    fr_all = [frac_cache_all.get(g, np.nan) for g in genes_list]
    fr_all_num = [x for x in fr_all if np.isfinite(x)]
    max_all = max(fr_all_num) if len(fr_all_num) else np.nan
    ok_all = bool(np.isfinite(max_all) and max_all >= MIN_EXPR_FRAC)

    expr_frac_best_inct.append(max_inct)
    expr_ge10pct_inct.append(ok_inct)
    expr_frac_best_all.append(max_all)
    expr_ge10pct_all.append(ok_all)

df["expr_frac_max_in_ct"] = expr_frac_best_inct
df["expr_ge10pct_in_ct"] = expr_ge10pct_inct
df["expr_frac_max_ALLcells"] = expr_frac_best_all
df["expr_ge10pct_ALLcells"] = expr_ge10pct_all

df = df.drop(columns=["_gene_list"], errors="ignore")
df.to_csv(OUT_TSV, sep="\t", index=False)
print(f"[OK] Wrote: {OUT_TSV}")

# ============================================================
# Step 5. Summary by (mode, window, tag):
#   denominator: HOMER sig motifs across all celltypes (sum & union)
# ============================================================
print("\n[INFO] Step 5: Counting HOMER significant motifs per mode/window/tag across all celltypes...")

df2 = df.copy()
df2["mode_norm"] = df2["mode"].map(normalize_mode)
df2["window"] = pd.to_numeric(df2["window"], errors="coerce")
df2 = df2.dropna(subset=["window"]).copy()
df2["window"] = df2["window"].astype(int)
df2["tag"] = df2["tag"].astype(str)
df2["celltype_norm"] = df2[ct_col].map(normalize_celltype)

combos = sorted(set(zip(df2["mode_norm"].values, df2["window"].values, df2["tag"].values, df2["celltype_norm"].values)))
print(f"[INFO] Unique combos from table: {len(combos)} (mode,window,tag,celltype)")

mwt_to_sum = defaultdict(int)
mwt_to_union = defaultdict(set)

for (m, w, tg, ct) in combos:
    fp = knownresults_path(HOMER_BASE, str(m), int(w), str(ct), str(tg))
    if not os.path.exists(fp):
        continue
    try:
        q_all = load_knownResults_motif_to_q_all(fp)
    except Exception as e:
        print(f"[WARN] parse fail: {fp} | {type(e).__name__}: {e}")
        continue
    q_all = pd.to_numeric(q_all, errors="coerce").dropna()
    q_sig = q_all[q_all <= Q_CUTOFF]
    key_mwt = (str(m), int(w), str(tg))
    mwt_to_sum[key_mwt] += int(q_sig.shape[0])                 # sum over celltypes
    mwt_to_union[key_mwt].update(q_sig.index.tolist())         # union over celltypes

# ---------- Numerators (two expr filters) ----------
def collect_pass_stats(df_pass: pd.DataFrame):
    mwt_rows = df_pass.groupby(["mode_norm", "window", "tag"]).size().to_dict()
    mwt_genes = defaultdict(set)
    for m, w, tg, mg in zip(df_pass["mode_norm"].values, df_pass["window"].values, df_pass["tag"].values, df_pass[gene_col].values):
        for g in split_genes(mg):
            mwt_genes[(str(m), int(w), str(tg))].add(g)
    return mwt_rows, mwt_genes

df_pass_inct = df2[df2["expr_ge10pct_in_ct"].astype(bool)].copy()
df_pass_all  = df2[df2["expr_ge10pct_ALLcells"].astype(bool)].copy()

mwt_rows_inct, mwt_genes_inct = collect_pass_stats(df_pass_inct)
mwt_rows_all,  mwt_genes_all  = collect_pass_stats(df_pass_all)

# ---------- Build summary ----------
summary_rows = []
all_mwt = sorted(set(list(mwt_to_sum.keys()) +
                     list(mwt_rows_inct.keys()) + list(mwt_genes_inct.keys()) +
                     list(mwt_rows_all.keys())  + list(mwt_genes_all.keys())))

for (m, w, tg) in all_mwt:
    sig_sum = int(mwt_to_sum.get((m, w, tg), 0))
    sig_union = int(len(mwt_to_union.get((m, w, tg), set())))

    pass_rows_inct = int(mwt_rows_inct.get((m, w, tg), 0))
    pass_genes_inct = int(len(mwt_genes_inct.get((m, w, tg), set())))

    pass_rows_all = int(mwt_rows_all.get((m, w, tg), 0))
    pass_genes_all = int(len(mwt_genes_all.get((m, w, tg), set())))

    summary_rows.append({
        "mode": str(m),
        "window": int(w),
        "tag": str(tg),

        "homer_sig_motifs_sum_allCT": sig_sum,
        "homer_sig_motifs_union_allCT": sig_union,

        # in-ct
        "exprPass_inCT_rows_sum_allCT": pass_rows_inct,
        "exprPass_inCT_uniqueGenes_sum_allCT": pass_genes_inct,
        "ratio_inCT_rows_over_homerSig_sumCT": (pass_rows_inct / sig_sum) if sig_sum > 0 else np.nan,
        "ratio_inCT_uniqueGenes_over_homerSig_sumCT": (pass_genes_inct / sig_sum) if sig_sum > 0 else np.nan,
        "ratio_inCT_rows_over_homerSig_unionCT": (pass_rows_inct / sig_union) if sig_union > 0 else np.nan,
        "ratio_inCT_uniqueGenes_over_homerSig_unionCT": (pass_genes_inct / sig_union) if sig_union > 0 else np.nan,

        # ALLcells
        "exprPass_ALLcells_rows_sum_allCT": pass_rows_all,
        "exprPass_ALLcells_uniqueGenes_sum_allCT": pass_genes_all,
        "ratio_ALLcells_rows_over_homerSig_sumCT": (pass_rows_all / sig_sum) if sig_sum > 0 else np.nan,
        "ratio_ALLcells_uniqueGenes_over_homerSig_sumCT": (pass_genes_all / sig_sum) if sig_sum > 0 else np.nan,
        "ratio_ALLcells_rows_over_homerSig_unionCT": (pass_rows_all / sig_union) if sig_union > 0 else np.nan,
        "ratio_ALLcells_uniqueGenes_over_homerSig_unionCT": (pass_genes_all / sig_union) if sig_union > 0 else np.nan,
    })

summary_df = pd.DataFrame(summary_rows).sort_values(["mode", "window", "tag"]).reset_index(drop=True)
summary_df.to_csv(OUT_SUMMARY_TSV, sep="\t", index=False)
print(f"\n[OK] Wrote summary: {OUT_SUMMARY_TSV}")
print("\n[PREVIEW] summary head:")
print(summary_df.head(30))'''


def eligible_celltypes(pairs_root):
    """Use every type with TOP25 pairs in the one-sided 50 kb analysis."""
    import pandas as pd

    summary = pd.read_csv(pairs_root / 'SUMMARY.by_celltype.wide.fcTop25Bottom25.tsv', sep='\t')
    selected = summary.loc[summary['n_top25_one_side_50000'] > 0, 'celltype']
    types = list(dict.fromkeys(selected.astype(str)))
    if not types:
        raise ValueError('No eligible cell types in the 6f summary')
    return types


# Prepare BED intervals from 6f, run HOMER and annotate the mapped genes.
def recompute_motifs(args, output):
    import subprocess, shutil, json, hashlib
    import pandas as pd
    homer = Path(args.homer).resolve()
    rscript = args.rscript
    env = dict(os.environ)
    env['PATH'] = str(homer.parent) + ':' + env.get('PATH', '')
    check = 'p<-c("JASPAR2022","TFBSTools","org.Mm.eg.db","AnnotationDbi","data.table","stringr");m<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)];if(length(m))stop(paste("Missing R packages:",paste(m,collapse=", ")))'
    subprocess.run([str(rscript), '--vanilla', '-e', check], check=True, env=env)
    types = eligible_celltypes(args.pairs_root)
    args.celltypes = tuple(types)
    print(f"6g: {len(types)} eligible types from 6f: {', '.join(types)}", flush=True)
    # Isolate this cohort from earlier runs that explicitly excluded cell types.
    working = output / 'upstream_from_6f'
    target = working / 'one_side/50000'
    target.mkdir(parents=True, exist_ok=True)
    provenance = []
    for ct in types:
        for prefix in ['gene_stripe_pairs.TOP25', 'background_pairs.BOTTOM25']:
            src = args.pairs_root / 'one_side/50000' / f'{prefix}.{ct}.tsv'
            dst = target / src.name
            shutil.copyfile(src, dst)
            provenance.append(dict(celltype=ct, path=str(src), sha256=hashlib.sha256(src.read_bytes()).hexdigest()))
    (output / 'pair_input_provenance.json').write_text(json.dumps(provenance, indent=2))
    # Restrict BED generation to cell types in the current summary.
    bed_code = BED_SOURCE.replace(AUTHOR_BASE, escaped_path(working))
    exec(compile(bed_code, 'author_BED', 'exec'),
         {'__name__': '__main__', 'selected_celltypes': types})
    hbase = working / 'homer_from_pairs_per_ct_3beds_200bp_anchorall_distalenddirection'

    # Use the matched BOTTOM25 intervals as background for each cell type.
    for ct in types:
        for tag in ['anchor', 'distal_end']:
            bed = target / 'beds_for_homer_per_ct_200bp_anchorall_distalenddirection' / ct
            fg = bed / f'stripe_{tag}.bed'
            bg = bed / f'background_stripe_{tag}.bed'
            if not fg.stat().st_size or not bg.stat().st_size:
                raise ValueError(f'Empty HOMER foreground/background: {ct} {tag}')
            dest = hbase / 'mode_one_side/window_50000' / ct / f'{tag}.TOP25_vs_BG'
            dest.mkdir(parents=True, exist_ok=True)
            with (dest / 'run.log').open('w') as log:
                subprocess.run(
                    [str(homer), str(fg), 'mm10', str(dest), '-bg', str(bg),
                     '-size', 'given', '-mask', '-len', '8,10,12', '-p', str(args.threads)],
                    check=True, env=env, stdout=log, stderr=subprocess.STDOUT,
                )

            known = dest / 'knownResults.txt'
            if not known.is_file() or not known.stat().st_size:
                raise RuntimeError(f"Missing HOMER results for {ct} {tag}. See {dest / 'run.log'}")

    rfile = output / 'author_motif_mapping.R'
    rfile.write_text(
        MAPPING_R.replace(AUTHOR_BASE, escaped_path(working))
                 .replace('__RNA_GENES__', escaped_path(args.rna_10x / 'genes.tsv')),
        encoding='utf-8',
    )
    subprocess.run([str(rscript), '--vanilla', str(rfile)], check=True, env=env)
    expression = (EXPRESSION_SOURCE.replace(AUTHOR_BASE, escaped_path(working))
                  .replace('__RNA_DIR__', escaped_path(args.rna_10x))
                  .replace('__METADATA__', escaped_path(args.metadata)))
    exec(compile(expression, 'author_expression_flags', 'exec'), {'__name__': '__main__'})
    args.homer_base = hbase
    args.expression_table = working / 'motif_to_mouse_genes_by_200bp_anchorall_distalenddirection/sigTF_mapped_fullListValidated.qLe0.05.ALL_modes.addExpr10pct.byCelltype_AND_ALLcells.rawCounts.tsv'


def escaped_path(path):
    import json
    return json.dumps(path.as_posix(), ensure_ascii=False)[1:-1]


def main():
    import shutil

    p = argparse.ArgumentParser(
        description="Reproduce the mouse mm10 Figure 6g distal-end motif heatmaps.",
        epilog="Full run requires HOMER with mm10 and R packages JASPAR2022, TFBSTools, "
               "org.Mm.eg.db, AnnotationDbi, data.table and stringr.",
    )
    p.add_argument("--output-dir", type=Path, default=Path("results/figure6g"))
    p.add_argument("--pairs-root", type=Path, default=Path("results/figure6f"))
    p.add_argument("--rna-10x", type=Path, help="Directory containing matrix.mtx, genes.tsv and barcodes.tsv")
    p.add_argument("--metadata", type=Path, help="HiRES cell annotation TSV")
    p.add_argument("--homer", default="findMotifsGenome.pl")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--homer-base", type=Path, help="Existing HOMER output root for plotting only")
    p.add_argument("--expression-table", type=Path, help="Existing motif expression flags for plotting only")
    p.add_argument("--reference-qmat-root", type=Path,
                   help="Verify against archived q matrices and use their display order")
    args = p.parse_args()
    args.windows = [50000]
    if args.threads < 1:
        p.error("--threads must be positive")
    plotting_only = args.homer_base is not None or args.expression_table is not None
    if plotting_only:
        if args.homer_base is None or args.expression_table is None:
            p.error("Provide both --homer-base and --expression-table")
        if not args.expression_table.is_file():
            p.error(f"Expression table not found: {args.expression_table}")
        window = args.homer_base / "mode_one_side" / "window_50000"
        if not window.is_dir():
            p.error(f"HOMER result directory not found: {window}")
        args.celltypes = tuple(sorted(
            path.name for path in window.iterdir()
            if (path / "distal_end.TOP25_vs_BG" / "knownResults.txt").is_file()
        ))
        if not args.celltypes:
            p.error(f"No HOMER results in {window}")
    else:
        if args.rna_10x is None or args.metadata is None:
            p.error("Full analysis requires --rna-10x and --metadata")
        args.rna_10x, args.metadata = args.rna_10x.resolve(), args.metadata.resolve()
        paths = [args.metadata, args.pairs_root / "SUMMARY.by_celltype.wide.fcTop25Bottom25.tsv"]
        paths.extend(args.rna_10x / item for item in ("matrix.mtx", "genes.tsv", "barcodes.tsv"))
        for path in paths:
            if not path.is_file():
                p.error(f"Input file not found: {path}")
        args.homer, args.rscript = shutil.which(args.homer), shutil.which(args.rscript)
        if not args.homer or not args.rscript:
            p.error("Install HOMER and Rscript or provide their executable paths")
    output = args.output_dir.resolve()
    cache = output / ".runtime"
    cache.mkdir(parents=True, exist_ok=True)
    for key in ("MPLCONFIGDIR", "XDG_CACHE_HOME", "NUMBA_CACHE_DIR", "TMPDIR"):
        os.environ[key] = str(cache)
    os.environ["MPLBACKEND"] = "Agg"
    if not plotting_only:
        recompute_motifs(args, output)
    author_motif_heatmaps(args, output)


if __name__ == "__main__":
    main()
