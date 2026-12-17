#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import os
import sys
from pathlib import Path
import argparse
sys.dont_write_bytecode = True
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
def author_motif_heatmaps(args, output):
    # 10.可视化（4 versions = NoExpr + Expr(in_ct) + Expr(ALLcells), GLOBAL dedup, no TopK）
    import os, re, glob
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    import seaborn as sns
    import matplotlib as mpl
    import matplotlib.font_manager as fm

    # =========================
    # 统一样式 / 字体 / 导出设置
    # =========================
    ARIAL_PATH = os.environ.get("SCSTRIPE_ARIAL", "")
    ARIAL_UNICODE_PATH = ""
    ARIAL_ITALIC_PATH = ""

    # 注册字体（存在才注册）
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
    # ============================================================
    # INPUTS
    # ============================================================
    HOMER_BASE = str(args.homer_base)

    # ✅ 建议用你“同时有 in_ct 和 ALLcells 两列”的新表（要包含 mode 列）
    EXPR_AWARE_TSV = str(args.expression_table)

    OUT_DIR_BASE = str(output)
    os.makedirs(OUT_DIR_BASE, exist_ok=True)

    # ============================================================
    # PARAMETERS
    # ============================================================
    PROX_MODES = ["one_side"]
    WINDOW_LIST = args.windows  # None scans author available windows
    TAGS = ["distal_end"]  # Fig6g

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

    # TF->gene mapped gene column candidates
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

    # ============================================================
    # Helpers
    # ============================================================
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

    # ============================================================
    # Step A: load mapping table (+ gene mapping + expr flags + mode)
    # ============================================================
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

    # ------------------------------------------------------------
    # allow maps now keyed by (mode, window, tag, celltype)
    # ------------------------------------------------------------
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

    # ============================================================
    # Selection per celltype: significant (q<=cutoff) AND in allow_set
    # ============================================================
    def get_sig_and_allowed(q_all: pd.Series, allow_set: set, q_cut: float) -> pd.Series:
        q_all = pd.to_numeric(q_all, errors="coerce").dropna()
        q_sig = q_all[q_all <= q_cut]
        if q_sig.empty or not allow_set:
            return pd.Series(dtype=float)
        q_keep = q_sig[q_sig.index.isin(list(allow_set))]
        return q_keep.sort_values(ascending=True)

    # ============================================================
    # Main: 3 distinct versions x mode x window x tag
    # ============================================================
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
        # resolve windows for this mode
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

                    # GLOBAL dedup rows: assign motif to first ct that passes filter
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

                    # Build Qmat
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
                        # Preserve the archived display order for motifs with tied q-values.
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
BED_SOURCE = '# 6.把每个 celltype 的 TOP25 / BOTTOM25 gene–stripe pairs，转成给 HOMER 用的 BED 区间文件，并且分别导出 anchor、distal_end、anchor+distal_end 三套前景/背景 BED。\n# bed.tsv  anchor rule: [pos1 pos2] (anchor region) -> 200bp slices  (3 mode new)\n# shared coords removed from both\n\nimport os\nimport re\nimport glob\nimport numpy as np\nimport pandas as pd\n\n# =========================\n# EDIT THESE\n# =========================\nOUT_BASE = "__FIGURE_6G_WORKING_DIR__"\n\nWINDOW_LIST = [50_000]\nPROX_MODES  = ["one_side"] \n\nFG_TSV_TMPL = "gene_stripe_pairs.TOP25.{ct}.tsv"\nBG_TSV_TMPL = "background_pairs.BOTTOM25.{ct}.tsv"\n\nBED_DIRNAME = "beds_for_homer_per_ct_200bp_anchorall_distalenddirection"\n\n# BED format\nWRITE_6COL_BED = False\nSTRAND = "."\nSCORE = 0\n\n# anchor: now uses [pos1,pos2] directly (no flank)\nANCHOR_FLANK = 10_000  # kept for compatibility (NOT used for anchor anymore)\n# distal_end: one-sided 20kb (implemented as 2*DISTAL_FLANK)\nDISTAL_FLANK = 10_000\n# slice size (bp)\nSLICE_BP = 200\n\n\n# ============================================================\n# helpers\n# ============================================================\ndef safe_ct_name(ct: str) -> str:\n    ct = str(ct).strip()\n    ct = re.sub(r"\\s+", "_", ct)\n    ct = re.sub(r"[^\\w\\-\\.\\+]", "_", ct)\n    return ct\n\ndef must_have_cols(df, cols, fp):\n    miss = [c for c in cols if c not in df.columns]\n    if miss:\n        raise ValueError(f"Missing columns {miss} in {fp}. Columns={list(df.columns)}")\n\ndef write_bed(bed3: pd.DataFrame, out_bed: str, name_prefix: str):\n    os.makedirs(os.path.dirname(out_bed), exist_ok=True)\n\n    if bed3.empty:\n        open(out_bed, "w").close()\n        print("[WARN] empty bed:", out_bed)\n        return\n\n    if not WRITE_6COL_BED:\n        bed3.to_csv(out_bed, sep="\\t", header=False, index=False)\n        print("[OK] write 3col bed:", out_bed, "n=", bed3.shape[0])\n        return\n\n    bed = bed3.copy().reset_index(drop=True)\n    bed["name"] = [f"{name_prefix}_{i}" for i in range(bed.shape[0])]\n    bed["score"] = SCORE\n    bed["strand"] = STRAND\n    bed = bed[["chr", "start", "end", "name", "score", "strand"]]\n    bed.to_csv(out_bed, sep="\\t", header=False, index=False)\n    print("[OK] write 6col bed:", out_bed, "n=", bed.shape[0])\n\ndef concat_beds(a: pd.DataFrame, b: pd.DataFrame) -> pd.DataFrame:\n    if a.empty and b.empty:\n        return pd.DataFrame(columns=["chr", "start", "end"])\n    df = pd.concat([a, b], axis=0, ignore_index=True)\n    return df[["chr","start","end"]]\n\ndef extract_ct_from_filename(fname: str, template: str):\n    patt = re.escape(template).replace(r"\\{ct\\}", r"(.+)")\n    m = re.fullmatch(patt, fname)\n    return m.group(1) if m else None\n\ndef shift_pos1_pos3_inplace(df: pd.DataFrame) -> pd.DataFrame:\n    """\n    Apply: stripe_pos1 -= 1, stripe_pos3 -= 1\n    Do NOT change stripe_pos2, stripe_pos4\n    """\n    out = df.copy()\n    for c in ["stripe_pos1", "stripe_pos3"]:\n        if c in out.columns:\n            out[c] = pd.to_numeric(out[c], errors="coerce")\n            out[c] = out[c] - 1\n    return out\n\ndef slice_bed_into_bins(bed: pd.DataFrame, bin_size: int = 200) -> pd.DataFrame:\n    """\n    Input bed: chr,start,end (int). Treat as half-open [start,end).\n    Output: many rows (chr, bin_start, bin_end).\n    """\n    if bed.empty:\n        return pd.DataFrame(columns=["chr","start","end"])\n\n    bed2 = bed.copy()\n    bed2["start"] = pd.to_numeric(bed2["start"], errors="coerce")\n    bed2["end"]   = pd.to_numeric(bed2["end"], errors="coerce")\n    bed2 = bed2.dropna(subset=["chr","start","end"]).copy()\n    bed2["start"] = bed2["start"].astype(np.int64)\n    bed2["end"]   = bed2["end"].astype(np.int64)\n\n    bed2 = bed2[bed2["end"] > bed2["start"]].copy()\n    if bed2.empty:\n        return pd.DataFrame(columns=["chr","start","end"])\n\n    rows = []\n    bs = int(bin_size)\n    for chr_, s, e in bed2[["chr","start","end"]].itertuples(index=False, name=None):\n        s = int(s); e = int(e)\n        for st in range(s, e, bs):\n            en = st + bs\n            if en > e:\n                en = e\n            if en > st:\n                rows.append((chr_, st, en))\n\n    return pd.DataFrame(rows, columns=["chr","start","end"])\n\ndef internal_dedup(bed: pd.DataFrame) -> pd.DataFrame:\n    if bed.empty:\n        return bed\n    return bed.drop_duplicates(subset=["chr","start","end"]).reset_index(drop=True)\n\n# ============================================================\n# ✅ CHANGED: anchor uses whole region [pos1,pos2]\n# ============================================================\ndef to_bed_df_anchor_region(df: pd.DataFrame, chr_col: str, p1_col: str, p2_col: str) -> pd.DataFrame:\n    """\n    anchor bed:\n      region = [min(pos1,pos2), max(pos1,pos2)]\n    NOTE: expects df already shifted (pos1-1 if needed).\n    """\n    out = df[[chr_col, p1_col, p2_col]].copy()\n    out[p1_col] = pd.to_numeric(out[p1_col], errors="coerce")\n    out[p2_col] = pd.to_numeric(out[p2_col], errors="coerce")\n    out = out.dropna(subset=[chr_col, p1_col, p2_col]).copy()\n\n    p1 = out[p1_col].astype(np.int64).to_numpy()\n    p2 = out[p2_col].astype(np.int64).to_numpy()\n\n    start = np.minimum(p1, p2).astype(np.int64)\n    end   = np.maximum(p1, p2).astype(np.int64)\n\n    # clip + sanity\n    start = np.clip(start, 0, None).astype(np.int64)\n    end   = np.clip(end, 0, None).astype(np.int64)\n\n    bed = pd.DataFrame({\n        "chr": out[chr_col].astype(str).to_numpy(),\n        "start": start,\n        "end": end\n    })[["chr","start","end"]]\n\n    bed = bed[bed["end"] > bed["start"]].copy()\n    return bed\n\n# ============================================================\n# ✅ CHANGED: distal_end directional towards stripe interior (one-sided 20kb)\n# Logic requested:\n#   - if pos1 == pos3  => distal_end = pos4, interval = [distal_end-20kb, distal_end]\n#   - if pos2 == pos4  => distal_end = pos3, interval = [distal_end, distal_end+20kb]\n# Notes:\n#   - Uses 20kb = 2*flank (with flank=10kb kept)\n#   - Adds robust fallbacks for ambiguous rows (rare)\n# ============================================================\ndef to_bed_df_distal_directional_interior(df: pd.DataFrame, flank: int = 10_000) -> pd.DataFrame:\n    chr_col = "stripe_chr2"\n\n    out = df[[chr_col, "stripe_pos1", "stripe_pos2", "stripe_pos3", "stripe_pos4"]].copy()\n    p1 = out["stripe_pos1"].astype(np.int64).to_numpy()\n    p2 = out["stripe_pos2"].astype(np.int64).to_numpy()\n    p3 = out["stripe_pos3"].astype(np.int64).to_numpy()\n    p4 = out["stripe_pos4"].astype(np.int64).to_numpy()\n\n    L = int(2 * flank)\n\n    # default\n    distal = np.full_like(p1, fill_value=-1, dtype=np.int64)\n    start  = np.full_like(p1, fill_value=-1, dtype=np.int64)\n    end    = np.full_like(p1, fill_value=-1, dtype=np.int64)\n\n    # primary requested cases\n    case_left  = (p1 == p3)   # => distal_end = p4, [distal-L, distal]\n    case_right = (p2 == p4)   # => distal_end = p3, [distal, distal+L]\n\n    if np.any(case_left):\n        distal[case_left] = p4[case_left]\n        start[case_left]  = np.clip(distal[case_left] - L, 0, None)\n        end[case_left]    = distal[case_left]\n\n    if np.any(case_right):\n        distal[case_right] = p3[case_right]\n        start[case_right]  = distal[case_right]\n        end[case_right]    = distal[case_right] + L\n\n    # fallbacks for other shared-boundary patterns\n    unset = (start < 0) | (end < 0) | (distal < 0)\n\n    case_left2  = unset & (p1 == p4)  # share left boundary via p4 -> distal_end=p3 (left one-sided)\n    if np.any(case_left2):\n        distal[case_left2] = p3[case_left2]\n        start[case_left2]  = np.clip(distal[case_left2] - L, 0, None)\n        end[case_left2]    = distal[case_left2]\n\n    unset = (start < 0) | (end < 0) | (distal < 0)\n\n    case_right2 = unset & (p2 == p3)  # share right boundary via p3 -> distal_end=p4 (right one-sided)\n    if np.any(case_right2):\n        distal[case_right2] = p4[case_right2]\n        start[case_right2]  = distal[case_right2]\n        end[case_right2]    = distal[case_right2] + L\n\n    # final fallback: choose farther from center, direction by relative position\n    unset = (start < 0) | (end < 0) | (distal < 0)\n    if np.any(unset):\n        center = ((p1 + p2) // 2).astype(np.int64)\n        d3 = np.abs(p3 - center)\n        d4 = np.abs(p4 - center)\n        choose_p3 = d3 >= d4\n        distal_pick = np.where(choose_p3, p3, p4).astype(np.int64)\n\n        distal[unset] = distal_pick[unset]\n        go_left = distal[unset] < center[unset]\n        start[unset] = np.where(go_left, np.clip(distal[unset] - L, 0, None), distal[unset]).astype(np.int64)\n        end[unset]   = np.where(go_left, distal[unset], distal[unset] + L).astype(np.int64)\n\n    bed = pd.DataFrame({\n        "chr": out[chr_col].astype(str).to_numpy(),\n        "start": start.astype(np.int64),\n        "end": end.astype(np.int64),\n    })[["chr","start","end"]]\n\n    bed = bed[bed["end"] > bed["start"]].copy()\n    return bed\n\ndef cross_dedup_fg_bg(fg: pd.DataFrame, bg: pd.DataFrame):\n    """\n    cross dedup between FG and BG, based on exact (chr,start,end) equality.\n    Returns: (fg2, bg2, shared_n)\n    """\n    if fg.empty and bg.empty:\n        return fg, bg, 0\n\n    fg2 = fg.copy()\n    bg2 = bg.copy()\n\n    fg2["_key"] = list(zip(fg2["chr"], fg2["start"], fg2["end"])) if not fg2.empty else []\n    bg2["_key"] = list(zip(bg2["chr"], bg2["start"], bg2["end"])) if not bg2.empty else []\n\n    fg_set = set(fg2["_key"]) if not fg2.empty else set()\n    bg_set = set(bg2["_key"]) if not bg2.empty else set()\n\n    shared = fg_set & bg_set\n    shared_n = len(shared)\n\n    if shared_n == 0:\n        return fg2.drop(columns=["_key"], errors="ignore"), bg2.drop(columns=["_key"], errors="ignore"), 0\n\n    fg2 = fg2[~fg2["_key"].isin(shared)].copy()\n    bg2 = bg2[~bg2["_key"].isin(shared)].copy()\n\n\n    fg2 = fg2.drop(columns=["_key"], errors="ignore")\n    bg2 = bg2.drop(columns=["_key"], errors="ignore")\n    return fg2, bg2, shared_n\n\n# ============================================================\n# main\n# ============================================================\nneed_cols_all = ["stripe_chr","stripe_pos1","stripe_pos2","stripe_pos3","stripe_pos4"]\n\nfor mode in PROX_MODES:\n    for window in WINDOW_LIST:\n        # ✅ new layout: OUT_BASE/mode/window\n        wdir = os.path.join(OUT_BASE, mode, str(int(window)))\n        if not os.path.isdir(wdir):\n            print("[WARN] missing (mode,window) dir:", wdir)\n            continue\n\n        out_bed_root = os.path.join(wdir, BED_DIRNAME)\n        os.makedirs(out_bed_root, exist_ok=True)\n\n        fg_glob = os.path.join(wdir, FG_TSV_TMPL.format(ct="*"))\n        bg_glob = os.path.join(wdir, BG_TSV_TMPL.format(ct="*"))\n\n        fg_files = sorted(glob.glob(fg_glob))\n        bg_files = sorted(glob.glob(bg_glob))\n\n        fg_cts = {extract_ct_from_filename(os.path.basename(fp), FG_TSV_TMPL) for fp in fg_files}\n        fg_cts = {x for x in fg_cts if x is not None}\n\n        bg_cts = {extract_ct_from_filename(os.path.basename(fp), BG_TSV_TMPL) for fp in bg_files}\n        bg_cts = {x for x in bg_cts if x is not None}\n\n        cts = sorted(fg_cts | bg_cts)\n\n        print("\\n" + "="*120)\n        print(f"[MODE] {mode} | [WINDOW] {window} | ct_total={len(cts)} | fg_ct={len(fg_cts)} | bg_ct={len(bg_cts)}")\n        print("="*120)\n        print("[INFO] SHIFT: stripe_pos1 -=1, stripe_pos3 -=1 (pos2/pos4 unchanged)")\n        print(f"[INFO] SLICE: interval -> {SLICE_BP}bp bins BEFORE dedup")\n        print(f"[INFO] CROSS_DEDUP_POLICY = {CROSS_DEDUP_POLICY}")\n        print("[INFO] ANCHOR: use full [pos1,pos2] region (no center±10kb)")\n        print("[INFO] DISTAL: directional one-sided 20kb towards stripe interior")\n        print("       if pos1==pos3 => distal=pos4, [distal-20kb, distal]")\n        print("       if pos2==pos4 => distal=pos3, [distal, distal+20kb]")\n\n        for ct in cts:\n            ct_safe = safe_ct_name(ct)\n            fg_fp = os.path.join(wdir, FG_TSV_TMPL.format(ct=ct))\n            bg_fp = os.path.join(wdir, BG_TSV_TMPL.format(ct=ct))\n\n            if not os.path.exists(fg_fp):\n                print(f"[SKIP] ct={ct_safe} missing FG: {fg_fp}")\n                continue\n            if not os.path.exists(bg_fp):\n                print(f"[SKIP] ct={ct_safe} missing BG: {bg_fp}")\n                continue\n\n            out_ct_dir = os.path.join(out_bed_root, ct_safe)\n            os.makedirs(out_ct_dir, exist_ok=True)\n\n            fg_raw = pd.read_csv(fg_fp, sep="\\t", dtype=str)\n            bg_raw = pd.read_csv(bg_fp, sep="\\t", dtype=str)\n\n            must_have_cols(fg_raw, need_cols_all, fg_fp)\n            must_have_cols(bg_raw, need_cols_all, bg_fp)\n\n            # ✅ Step 1: shift pos1/pos3 by -1\n            fg = shift_pos1_pos3_inplace(fg_raw)\n            bg = shift_pos1_pos3_inplace(bg_raw)\n\n            # =====================================================\n            # A) anchor:\n            #   region [pos1,pos2] -> slice 200bp -> internal dedup -> cross dedup\n            # =====================================================\n            fg_anchor_region = to_bed_df_anchor_region(\n                fg, "stripe_chr", "stripe_pos1", "stripe_pos2"\n            )\n            bg_anchor_region = to_bed_df_anchor_region(\n                bg, "stripe_chr", "stripe_pos1", "stripe_pos2"\n            )\n\n            fg_anchor = internal_dedup(slice_bed_into_bins(fg_anchor_region, bin_size=SLICE_BP))\n            bg_anchor = internal_dedup(slice_bed_into_bins(bg_anchor_region, bin_size=SLICE_BP))\n\n            fg_anchor2, bg_anchor2, shared_anchor = cross_dedup_fg_bg(\n                fg_anchor, bg_anchor\n            )\n\n            write_bed(\n                fg_anchor2,\n                os.path.join(out_ct_dir, "stripe_anchor.bed"),\n                f"FG_{ct_safe}_anchor_{mode}_w{int(window)}"\n            )\n            write_bed(\n                bg_anchor2,\n                os.path.join(out_ct_dir, "background_stripe_anchor.bed"),\n                f"BG_{ct_safe}_anchor_{mode}_w{int(window)}"\n            )\n\n            # =====================================================\n            # B) distal_end (directional):\n            #   one-sided 20kb -> slice 200bp -> internal dedup -> cross dedup\n            # =====================================================\n            fg_distal_1side = to_bed_df_distal_directional_interior(fg, flank=DISTAL_FLANK)\n            bg_distal_1side = to_bed_df_distal_directional_interior(bg, flank=DISTAL_FLANK)\n\n            fg_distal = internal_dedup(slice_bed_into_bins(fg_distal_1side, bin_size=SLICE_BP))\n            bg_distal = internal_dedup(slice_bed_into_bins(bg_distal_1side, bin_size=SLICE_BP))\n\n            fg_distal2, bg_distal2, shared_distal = cross_dedup_fg_bg(\n                fg_distal, bg_distal\n            )\n\n            write_bed(\n                fg_distal2,\n                os.path.join(out_ct_dir, "stripe_distal_end.bed"),\n                f"FG_{ct_safe}_distal_{mode}_w{int(window)}"\n            )\n            write_bed(\n                bg_distal2,\n                os.path.join(out_ct_dir, "background_stripe_distal_end.bed"),\n                f"BG_{ct_safe}_distal_{mode}_w{int(window)}"\n            )\n\n            print(\n                f"[OK] mode={mode} window={window} ct={ct_safe} -> {out_ct_dir} | "\n                f"shared(anchor)={shared_anchor} shared(distal)={shared_distal} | "\n                f"anchor_n(FG/BG)={len(fg_anchor2)}/{len(bg_anchor2)} distal_n(FG/BG)={len(fg_distal2)}/{len(bg_distal2)}"\n            )\n\nprint("\\n[DONE] Exported per-(mode,window) per-celltype BED files.")'
MAPPING_R = 'suppressPackageStartupMessages({\n  library(data.table)\n  library(stringr)\n  library(JASPAR2022)\n  library(TFBSTools)\n  library(org.Mm.eg.db) # mouse annotation\n  library(AnnotationDbi)\n})\n\n# ============================================================\n# PATHS (路径设置)\n# ============================================================\nHOMER_BASE <- "__FIGURE_6G_WORKING_DIR__/homer_from_pairs_per_ct_3beds_200bp_anchorall_distalenddirection"\nOUT_DIR    <- "__FIGURE_6G_WORKING_DIR__/motif_to_mouse_genes_by_200bp_anchorall_distalenddirection"\ndir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)\n\nGENE_LIST_PATH <- "__RNA_GENES__"\n\n# ============================================================\n# PARAMETERS\n# ============================================================\nQ_CUTOFF <- 0.05\nPVAL_COL_PREFERRED <- "q-value (Benjamini)"\n\n# ✅ 3 modes (必须和 bash 输出的目录一致：mode_<mode>)\nPROX_MODES <- c("one_side")\n\n# ✅ tags (必须和你跑 HOMER 的输出目录一致)\nTAGS <- c("anchor", "distal_end")\n\n# ============================================================\n# Helpers\n# ============================================================\nnormalize_celltype <- function(s) {\n  s <- gsub(" ", "_", trimws(as.character(s)))\n  gsub("_+", "_", s)\n}\n\nnorm_tf <- function(x) {\n  x <- toupper(trimws(as.character(x)))\n  x <- gsub("\\\\s+", "", x)\n  x <- gsub("[-._/]", "", x)\n  x\n}\n\nto_mouse_symbol_case <- function(x) {\n  x <- as.character(x)\n  if (is.na(x) || x == "") return(NA_character_)\n  paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))\n}\n\nis_family_like <- function(x) {\n  x0 <- toupper(trimws(as.character(x)))\n  grepl("^(AP1|NFKB|ETS|HOX|EBOX|BHLH|ATF|CREB|FORKHEAD|HOMEODOMAIN|SOX)$", x0)\n}\n\n# ------------------------------------------------------------\n# ✅ NEW: scan modes/windows/celltypes for NEW layout\n# Layout:\n#   HOMER_BASE/mode_<mode>/window_<W>/<celltype>/<tag>.TOP25_vs_BG/knownResults.txt\n# ------------------------------------------------------------\nscan_modes <- function(base) {\n  mdirs <- list.dirs(base, full.names = TRUE, recursive = FALSE)\n  bns <- basename(mdirs)\n  m <- str_match(bns, "^mode_(.+)$")\n  modes <- m[,2]\n  modes <- modes[!is.na(modes)]\n  modes <- vapply(modes, normalize_celltype, character(1))\n  sort(unique(modes))\n}\n\nscan_windows_for_mode <- function(base, mode) {\n  mdir <- file.path(base, sprintf("mode_%s", mode))\n  if (!dir.exists(mdir)) return(integer())\n  wdirs <- list.dirs(mdir, full.names = TRUE, recursive = FALSE)\n  bns <- basename(wdirs)\n  m <- str_match(bns, "^window_(\\\\d+)$")\n  ws <- suppressWarnings(as.integer(m[,2]))\n  ws <- ws[!is.na(ws)]\n  sort(unique(ws))\n}\n\nscan_celltypes_for_mode_window <- function(base, mode, window) {\n  wdir <- file.path(base, sprintf("mode_%s", mode), sprintf("window_%d", as.integer(window)))\n  if (!dir.exists(wdir)) return(character())\n  ctdirs <- list.dirs(wdir, full.names = TRUE, recursive = FALSE)\n  cts <- basename(ctdirs)\n  cts <- vapply(cts, normalize_celltype, character(1))\n  sort(unique(cts))\n}\n\nknownresults_path <- function(base, mode, window, celltype, tag) {\n  file.path(base,\n            sprintf("mode_%s", mode),\n            sprintf("window_%d", as.integer(window)),\n            celltype,\n            sprintf("%s.TOP25_vs_BG", tag),\n            "knownResults.txt")\n}\n\nfind_pval_col <- function(dt) {\n  cn <- names(dt)\n  if (PVAL_COL_PREFERRED %in% cn) return(PVAL_COL_PREFERRED)\n  cn_low <- tolower(cn)\n  hit <- which(grepl("q-value", cn_low) | grepl("p-value", cn_low) | cn_low %in% c("q", "p"))\n  if (length(hit) >= 1) return(cn[hit[1]])\n  stop(sprintf("Cannot find p/q-value column. Columns=%s", paste(cn, collapse=",")))\n}\n\nextract_tf_token_from_homer_name <- function(motif_name) {\n  x <- trimws(as.character(motif_name))\n  x <- str_split_fixed(x, "/", 2)[,1]\n  x <- str_split_fixed(x, "\\\\(", 2)[,1]\n  x <- str_split_fixed(x, ",", 2)[,1]\n  trimws(x)\n}\n\n# ============================================================\n# 0) Load Gene List (Validation Dictionary)\n# ============================================================\nmessage("[INFO] Loading COMPLETE gene list from: ", GENE_LIST_PATH)\ngt <- fread(GENE_LIST_PATH, header = FALSE)\nif (ncol(gt) >= 2) {\n  gene_symbols <- unique(as.character(gt[[2]]))\n} else {\n  gene_symbols <- unique(as.character(gt[[1]]))\n}\ngene_symbols <- gene_symbols[!is.na(gene_symbols) & gene_symbols != ""]\ngene_set <- unique(gene_symbols)\ngene_set_norm <- unique(norm_tf(gene_set))\nmessage(sprintf("[INFO] Valid gene symbols loaded: %d (used for validation only)", length(gene_set)))\n\ngene_exists <- function(g) {\n  if (is.na(g) || g == "") return(FALSE)\n  g %in% gene_set\n}\ngene_exists_norm <- function(g) {\n  if (is.na(g) || g == "") return(FALSE)\n  norm_tf(g) %in% gene_set_norm\n}\n\n# ============================================================\n# 1) Load JASPAR (mouse CORE)\n# ============================================================\nmessage("[INFO] Loading JASPAR2022 mouse CORE matrices ...")\npfms <- getMatrixSet(JASPAR2022, opts = list(species = 10090, collection = "CORE"))\njaspar_map <- rbindlist(lapply(pfms, function(p) {\n  data.table(\n    jaspar_matrix_id = ID(p),\n    jaspar_tf_name   = name(p)\n  )\n}))\njaspar_map <- unique(jaspar_map)\njaspar_map[, tf_norm := norm_tf(jaspar_tf_name)]\n\n# ============================================================\n# 2) Manual Alias Map (HIGH-CONFIDENCE ONLY)\n# ============================================================\nalias_map <- data.table(\n  alias = c(\n    "PU.1",\n    "GATA-1", "GATA1",\n    "GATA-2", "GATA2",\n    "OCT4",\n    "NANOG",\n    "SOX2",\n    "NFkB-p65", "p65",\n    "NFkB-p50", "p50",\n    "EKLF",\n    "BORIS",\n    "Chop",\n    "Nur77",\n    "Srebp2",\n    "REST-NRSF",\n    "Fra2",\n    "RORg", "RORgt",\n    "FXR",\n    "Pit1+1bp",\n    "TR4",\n    "GFY-Staf"\n  ),\n  gene = c(\n    "Spi1",\n    "Gata1", "Gata1",\n    "Gata2", "Gata2",\n    "Pou5f1",\n    "Nanog",\n    "Sox2",\n    "Rela", "Rela",\n    "Nfkb1","Nfkb1",\n    "Klf1",\n    "Ctcfl",\n    "Ddit3",\n    "Nr4a1",\n    "Srebf2",\n    "Rest",\n    "Fosl2",\n    "Rorc", "Rorc",\n    "Nr1h4",\n    "Pou1f1",\n    "Nr2c2",\n    "Zfp143"\n  )\n)\nalias_map[, alias_norm := norm_tf(alias)]\nalias_map[, gene_mouse := gene]\n\n# ============================================================\n# 3) Mapper: Dictionary-Validated Mapping\n# ============================================================\nmap_one_tf_token <- function(tf_token_raw) {\n  if (is.na(tf_token_raw) || tf_token_raw == "") {\n    return(list(gene = NA_character_, source = "empty", jaspar_matrix_id = NA_character_))\n  }\n  tf_token <- trimws(tf_token_raw)\n  key <- norm_tf(tf_token)\n\n  # A) Direct match in gene list\n  if (gene_exists(tf_token)) {\n    return(list(gene = tf_token, source = "exact_match", jaspar_matrix_id = NA_character_))\n  }\n\n  # B) Normalized match\n  if (gene_exists_norm(tf_token)) {\n    cand <- gene_set[norm_tf(gene_set) == norm_tf(tf_token)]\n    gene_pick <- if (length(cand) >= 1) cand[1] else to_mouse_symbol_case(tf_token)\n    return(list(gene = gene_pick, source = "norm_match", jaspar_matrix_id = NA_character_))\n  }\n\n  # C) Mouse-case match\n  tf_mouse <- to_mouse_symbol_case(tf_token)\n  if (!is.na(tf_mouse) && gene_exists(tf_mouse)) {\n    return(list(gene = tf_mouse, source = "mouse_case_match", jaspar_matrix_id = NA_character_))\n  }\n\n  # D) Manual alias map\n  hit_a <- alias_map[alias_norm == key]\n  if (nrow(hit_a) >= 1) {\n    g <- hit_a$gene_mouse[1]\n    if (gene_exists(g) || gene_exists_norm(g)) {\n      cand <- gene_set[norm_tf(gene_set) == norm_tf(g)]\n      gene_pick <- if (length(cand) >= 1) cand[1] else g\n      return(list(gene = gene_pick, source = "manual_alias", jaspar_matrix_id = NA_character_))\n    }\n  }\n\n  # D-2) org.Mm.eg.db ALIAS -> SYMBOL\n  queries <- c(tf_token)\n  if (grepl("^NFkB-", tf_token, ignore.case = TRUE)) {\n    queries <- c(queries, sub("^NFkB-", "", tf_token, ignore.case = TRUE))\n  }\n\n  for (q in queries) {\n    hit_sym <- tryCatch(\n      AnnotationDbi::mapIds(org.Mm.eg.db, keys = q, column = "SYMBOL",\n                            keytype = "ALIAS", multiVals = "first"),\n      error = function(e) NA_character_\n    )\n\n    if (!is.na(hit_sym)) {\n      if (gene_exists(hit_sym)) {\n        return(list(gene = hit_sym, source = paste0("OrgDb(", q, ")"), jaspar_matrix_id = NA_character_))\n      }\n      hit_mouse_case <- to_mouse_symbol_case(hit_sym)\n      if (!is.na(hit_mouse_case) && gene_exists(hit_mouse_case)) {\n        return(list(gene = hit_mouse_case, source = paste0("OrgDb_Case(", q, ")"), jaspar_matrix_id = NA_character_))\n      }\n    }\n  }\n\n  # E) JASPAR match\n  hit_j <- jaspar_map[tf_norm == key]\n  if (nrow(hit_j) >= 1) {\n    g0 <- hit_j$jaspar_tf_name[1]\n    g1 <- g0\n    g2 <- to_mouse_symbol_case(g0)\n\n    if (gene_exists(g1) || gene_exists_norm(g1)) {\n      cand <- gene_set[norm_tf(gene_set) == norm_tf(g1)]\n      gene_pick <- if (length(cand) >= 1) cand[1] else g1\n      return(list(gene = gene_pick, source = "JASPAR_match", jaspar_matrix_id = hit_j$jaspar_matrix_id[1]))\n    }\n    if (!is.na(g2) && (gene_exists(g2) || gene_exists_norm(g2))) {\n      cand <- gene_set[norm_tf(gene_set) == norm_tf(g2)]\n      gene_pick <- if (length(cand) >= 1) cand[1] else g2\n      return(list(gene = gene_pick, source = "JASPAR_match_case", jaspar_matrix_id = hit_j$jaspar_matrix_id[1]))\n    }\n  }\n\n  # F) family-like skip\n  if (is_family_like(tf_token)) {\n    return(list(gene = NA_character_, source = "family_skip", jaspar_matrix_id = NA_character_))\n  }\n\n  list(gene = NA_character_, source = "unmapped", jaspar_matrix_id = NA_character_)\n}\n\n# ============================================================\n# Read + Filter knownResults\n# ============================================================\nread_sig_from_knownresults <- function(fp, q_cutoff) {\n  dt <- fread(fp, sep = "\\t", header = TRUE, data.table = TRUE, showProgress = FALSE)\n  if (!("Motif Name" %in% names(dt))) stop(sprintf("[%s] Missing \'Motif Name\'", fp))\n\n  qcol <- find_pval_col(dt)\n  dt[, qval := suppressWarnings(as.numeric(get(qcol)))]\n  dt <- dt[!is.na(qval)]\n  dt[, tf_token_raw := extract_tf_token_from_homer_name(`Motif Name`)]\n\n  setorder(dt, qval)\n  dt <- dt[!duplicated(tf_token_raw), .(`Motif Name`, tf_token_raw, qval)]\n  dt <- dt[qval <= q_cutoff]\n  dt\n}\n\n# ============================================================\n# Main Scan Loop (mode x window x tag x celltype)\n# ============================================================\nmodes_found <- scan_modes(HOMER_BASE)\nmessage(sprintf("[INFO] Modes found under HOMER_BASE: %s",\n                ifelse(length(modes_found)>0, paste(modes_found, collapse=", "), "(none)")))\n\nmodes_use <- intersect(PROX_MODES, modes_found)\nif (length(modes_use) == 0) {\n  stop(sprintf("[FATAL] None of PROX_MODES found. PROX_MODES=%s | found=%s",\n               paste(PROX_MODES, collapse=","), paste(modes_found, collapse=",")))\n}\nmessage(sprintf("[INFO] Modes used: %s", paste(modes_use, collapse = ", ")))\nmessage(sprintf("[INFO] TAGS: %s | q<=%.3g", paste(TAGS, collapse = ", "), Q_CUTOFF))\n\nall_rows <- list()\n\nfor (mode in modes_use) {\n  windows <- scan_windows_for_mode(HOMER_BASE, mode)\n  if (length(windows) == 0) next\n  message(sprintf("[INFO] mode=%s windows: %s", mode, paste(windows, collapse=", ")))\n\n  for (window in windows) {\n    celltypes <- scan_celltypes_for_mode_window(HOMER_BASE, mode, window)\n    if (length(celltypes) == 0) next\n\n    for (tag in TAGS) {\n      for (ct in celltypes) {\n        fp <- knownresults_path(HOMER_BASE, mode, window, ct, tag)\n        if (!file.exists(fp)) next\n\n        sig_dt <- tryCatch(\n          read_sig_from_knownresults(fp, Q_CUTOFF),\n          error = function(e) {\n            message(sprintf("[WARN] parse failed: %s | %s", fp, e$message))\n            NULL\n          }\n        )\n        if (is.null(sig_dt) || nrow(sig_dt) == 0) next\n\n        # add meta columns\n        sig_dt[, `:=`(mode = mode, window = window, tag = tag, celltype = ct)]\n\n        # ============================================================\n        # ✅ FIXED: row-wise split + unnest (NO length mismatch)\n        # ============================================================\n        base_dt <- sig_dt[, .(\n          mode, window, tag, celltype,\n          motif_name = `Motif Name`,\n          tf_token_raw = tf_token_raw,\n          qval = qval\n        )]\n\n        # guard NA\n        base_dt[is.na(tf_token_raw), tf_token_raw := ""]\n\n        # per-row split to list-column\n        base_dt[, tf_token_list := strsplit(as.character(tf_token_raw), ":", fixed = TRUE)]\n\n        # unnest\n        exp_dt <- base_dt[, .(\n          tf_token = trimws(unlist(tf_token_list))\n        ), by = .(mode, window, tag, celltype, motif_name, tf_token_raw, qval)]\n\n        exp_dt <- exp_dt[tf_token != "" & !is.na(tf_token)]\n\n        if (nrow(exp_dt) == 0) next\n\n        # mapping\n        mapped_list <- lapply(exp_dt$tf_token, map_one_tf_token)\n        exp_dt[, mapped_gene_best := vapply(mapped_list, `[[`, character(1), "gene")]\n        exp_dt[, map_source_best  := vapply(mapped_list, `[[`, character(1), "source")]\n        exp_dt[, jaspar_matrix_id := vapply(mapped_list, `[[`, character(1), "jaspar_matrix_id")]\n\n        all_rows[[length(all_rows) + 1]] <- exp_dt\n      }\n    }\n  }\n}\n\nres <- rbindlist(all_rows, fill = TRUE)\nif (nrow(res) == 0) stop("[DONE] No significant motifs found across all combos.")\n\n# ============================================================\n# Output\n# ============================================================\nout_all <- file.path(OUT_DIR, sprintf("sigTF_mapped_fullListValidated.qLe%.3g.ALL_modes.tsv", Q_CUTOFF))\nfwrite(res, out_all, sep = "\\t")\nmessage(sprintf("[OK] Wrote: %s (rows=%d)", out_all, nrow(res)))\n\nunmapped <- unique(res[is.na(mapped_gene_best) | mapped_gene_best == "", .(tf_token, map_source_best)])\nout_unmapped <- file.path(OUT_DIR, sprintf("UNMAPPED_tf_tokens.qLe%.3g.ALL_modes.tsv", Q_CUTOFF))\nfwrite(unmapped, out_unmapped, sep = "\\t")\nmessage(sprintf("[OK] Wrote unmapped list: %s (n=%d)", out_unmapped, nrow(unmapped)))\n\nmessage("[DONE] Mapping complete across modes/windows/tags/celltypes.")'
EXPRESSION_SOURCE = '# 9.判断gene是否有表达（raw counts，不做预处理）\n# + 同时计算两套表达比例：in_ct 与 ALLcells\n# + 统计每个 mode/window/tag 下：表达过滤后 rows/genes / HOMER显著motif 的比例（合计所有celltype）\n\nimport os\nimport re\nimport numpy as np\nimport pandas as pd\nimport scipy.io\nimport scipy.sparse as sp\nimport scanpy as sc\nfrom collections import defaultdict\n\n# ============================================================\n# INPUT / OUTPUT\n# ============================================================\nIN_TSV = "__FIGURE_6G_WORKING_DIR__/motif_to_mouse_genes_by_200bp_anchorall_distalenddirection/sigTF_mapped_fullListValidated.qLe0.05.ALL_modes.tsv"\n\nOUT_TSV = IN_TSV.replace(".tsv", ".addExpr10pct.byCelltype_AND_ALLcells.rawCounts.tsv")\n\nTENX_DIR = "__RNA_DIR__"\nMETA_PATH = "__METADATA__"\n\n# ============================================================\n# HOMER knownResults base (for counting significant motifs)\n# ============================================================\nHOMER_BASE = "__FIGURE_6G_WORKING_DIR__/homer_from_pairs_per_ct_3beds_200bp_anchorall_distalenddirection"\nQ_CUTOFF = 0.05\nPVAL_COL_PREFERRED = "q-value (Benjamini)"\n\n# expression criterion\nMIN_EXPR_FRAC = 0.10   # 10%\nEXPR_THRES = 0.0       # detected if >0 in raw counts\n\nOUT_SUMMARY_TSV = OUT_TSV.replace(".tsv", ".HOMERratio.byModeWindowTag.tsv")\n\n# ============================================================\n# Helpers\n# ============================================================\ndef normalize_celltype(s: str) -> str:\n    return re.sub(r"_+", "_", str(s).strip().replace(" ", "_"))\n\ndef normalize_mode(s: str) -> str:\n    # mode 名字你定义的是 both_ext / anchor_only / one_side\n    return re.sub(r"_+", "_", str(s).strip())\n\ndef split_genes(x: str):\n    if x is None:\n        return []\n    s = str(x).strip()\n    if s == "" or s.lower() in {"na", "nan", "none"}:\n        return []\n    parts = re.split(r"[;,|]+", s)\n    return [p.strip() for p in parts if p.strip()]\n\ndef fraction_expressed(X_col, thres=0.0):\n    """\n    X_col: (n_cells, 1) sparse/dense\n    return fraction of cells with expr > thres\n    raw counts (no normalization/log1p)\n    """\n    n = X_col.shape[0]\n    if n == 0:\n        return np.nan\n    if sp.issparse(X_col):\n        if thres <= 0:\n            return X_col.getnnz() / n\n        else:\n            return int(np.sum(X_col.data > thres)) / n\n    else:\n        arr = np.asarray(X_col).reshape(-1)\n        return float(np.mean(arr > thres))\n\n# ---------- HOMER helpers ----------\ndef shorten_motif_name(x: str) -> str:\n    s = str(x).strip()\n    s = s.split("/", 1)[0].strip()\n    s = s.split("(", 1)[0].strip()\n    s = s.split(",", 1)[0].strip()\n    return s\n\ndef find_pval_col(df: pd.DataFrame) -> str:\n    if PVAL_COL_PREFERRED in df.columns:\n        return PVAL_COL_PREFERRED\n    cols_low = {c.lower(): c for c in df.columns}\n    for k, orig in cols_low.items():\n        kk = k.strip()\n        if ("q-value" in kk) or ("p-value" in kk) or (kk in ["q", "p"]):\n            return orig\n    raise ValueError(f"Cannot find p/q-value column. Columns={list(df.columns)}")\n\ndef knownresults_path(base: str, mode: str, window: int, celltype: str, tag: str) -> str:\n    """\n    NEW layout:\n      HOMER_BASE/mode_<mode>/window_<W>/<ct>/<tag>.TOP25_vs_BG/knownResults.txt\n    """\n    return os.path.join(\n        base,\n        f"mode_{normalize_mode(mode)}",\n        f"window_{int(window)}",\n        str(celltype),\n        f"{tag}.TOP25_vs_BG",\n        "knownResults.txt"\n    )\n\ndef load_knownResults_motif_to_q_all(fp: str) -> pd.Series:\n    df = pd.read_csv(fp, sep="\\t", dtype=str)\n    if "Motif Name" not in df.columns:\n        raise ValueError(f"[{fp}] Missing \'Motif Name\'. Columns={list(df.columns)}")\n    qcol = find_pval_col(df)\n    df = df.rename(columns={qcol: "qval_raw"}).copy()\n    df["qval_raw"] = pd.to_numeric(df["qval_raw"], errors="coerce")\n    df = df.dropna(subset=["qval_raw"]).copy()\n    df["motif_short"] = df["Motif Name"].map(shorten_motif_name)\n    df = df.sort_values("qval_raw", ascending=True)\n    df = df.drop_duplicates(subset="motif_short", keep="first")\n    return pd.Series(df["qval_raw"].astype(float).values, index=df["motif_short"].astype(str))\n\n# ============================================================\n# Step 1. Load TF->gene table\n# ============================================================\ndf = pd.read_csv(IN_TSV, sep="\\t", dtype=str)\nprint(f"[INFO] Loaded mapping table: {IN_TSV} (rows={df.shape[0]}, cols={df.shape[1]})")\n\n# ---- must have mode/window/tag ----\nfor must in ["mode", "window", "tag"]:\n    if must not in df.columns:\n        raise ValueError(f"IN_TSV must contain column \'{must}\'. Columns={list(df.columns)}")\n\nct_col = None\nfor c in ["celltype", "Celltype", "cell_type", "Cell type"]:\n    if c in df.columns:\n        ct_col = c\n        break\nif ct_col is None:\n    raise ValueError(f"Cannot find celltype column in mapping table. Columns={list(df.columns)}")\n\ngene_col = None\nfor c in ["mapped_gene_best", "mapped_gene", "mapped_gene_best2", "gene", "Gene"]:\n    if c in df.columns:\n        gene_col = c\n        break\nif gene_col is None:\n    raise ValueError(f"Cannot find mapped gene column in mapping table. Columns={list(df.columns)}")\n\ndf["mode_norm"] = df["mode"].map(normalize_mode)\ndf["celltype_norm"] = df[ct_col].map(normalize_celltype)\ndf["_gene_list"] = df[gene_col].map(split_genes)\n\nall_genes_needed = sorted(set(g for genes in df["_gene_list"] for g in genes))\nprint(f"[INFO] Unique genes needed from table: {len(all_genes_needed)}")\n\n# ============================================================\n# Step 2. Load 10x raw counts + metadata filter\n# ============================================================\nprint("[INFO] Loading 10x matrix (raw counts)...")\nX = scipy.io.mmread(os.path.join(TENX_DIR, "matrix.mtx")).tocsr()\n\ngenes = pd.read_csv(os.path.join(TENX_DIR, "genes.tsv"), sep="\\t", header=None, dtype=str)\nbarcodes = pd.read_csv(os.path.join(TENX_DIR, "barcodes.tsv"), header=None, dtype=str)[0].tolist()\ngene_names = genes.iloc[:, 1].astype(str).tolist() if genes.shape[1] >= 2 else genes.iloc[:, 0].astype(str).tolist()\n\nadata_all = sc.AnnData(X.T)  # cells x genes\nadata_all.var_names = pd.Index(gene_names, dtype=str)\nadata_all.obs_names = pd.Index(barcodes, dtype=str)\n\nprint("[INFO] Attaching metadata celltype and filtering valid cells...")\nmeta = pd.read_csv(META_PATH, sep="\\t", dtype=str)\nif "Cellname" not in meta.columns:\n    raise ValueError("META missing Cellname")\n\nmeta_ct_col = None\nfor k in ["Cell type", "cell type", "celltype", "Celltype", "cell_type"]:\n    if k in meta.columns:\n        meta_ct_col = k\n        break\nif meta_ct_col is None:\n    raise ValueError(f"META missing cell type column. Columns={list(meta.columns)}")\n\nmeta["celltype_norm"] = meta[meta_ct_col].map(normalize_celltype)\nmeta = meta.set_index("Cellname")\n\nadata_all.obs["celltype_norm"] = meta.reindex(adata_all.obs_names)["celltype_norm"]\nadata_all = adata_all[~adata_all.obs["celltype_norm"].isna()].copy()\nadata_all.obs["celltype_norm"] = adata_all.obs["celltype_norm"].astype("category")\n\nprint(f"[INFO] Cells after filtering by metadata: {adata_all.n_obs}, genes: {adata_all.n_vars}")\nprint("[INFO] NOTE: No preprocessing applied. Using raw counts.")\n\n# ============================================================\n# Step 3. Build caches:\n#   A) frac_cache_inct: (ct,gene) -> frac within that ct\n#   B) frac_cache_all: gene -> frac across ALL cells\n# ============================================================\ngenes_in_adata = set(adata_all.var_names)\ngenes_query = [g for g in all_genes_needed if g in genes_in_adata]\nmissing_genes = [g for g in all_genes_needed if g not in genes_in_adata]\nprint(f"[INFO] Genes in adata: {len(genes_query)} | missing in adata: {len(missing_genes)}")\n\nif len(missing_genes) > 0:\n    miss_path = OUT_TSV.replace(".tsv", ".missingGenes.tsv")\n    pd.DataFrame({"missing_gene": missing_genes}).to_csv(miss_path, sep="\\t", index=False)\n    print(f"[OK] Wrote missing genes list: {miss_path}")\n\ngene_to_idx = {g: i for i, g in enumerate(adata_all.var_names)}\n\n# 3A) ALLcells cache (gene -> frac)\nprint("[INFO] Building ALLcells fraction cache...")\nfrac_cache_all = {}\nfor g in genes_query:\n    idx = gene_to_idx[g]\n    frac_cache_all[g] = fraction_expressed(adata_all.X[:, idx], thres=EXPR_THRES)\nprint(f"[INFO] Cached ALLcells fractions: {len(frac_cache_all)}")\n\n# 3B) in-ct cache only for needed pairs\npairs_needed = set()\nfor ct, genes_list in zip(df["celltype_norm"].values, df["_gene_list"].values):\n    for g in genes_list:\n        if g in gene_to_idx:\n            pairs_needed.add((ct, g))\nprint(f"[INFO] Pairs needed (ct,gene): {len(pairs_needed)}")\n\nct_to_genes = defaultdict(set)\nfor ct, g in pairs_needed:\n    ct_to_genes[ct].add(g)\n\nprint("[INFO] Building in-ct fraction cache...")\nfrac_cache_inct = {}\nfor ct in sorted(ct_to_genes.keys()):\n    mask = (adata_all.obs["celltype_norm"] == ct).values\n    n_ct = int(mask.sum())\n    if n_ct == 0:\n        continue\n    genes_ct = sorted(ct_to_genes[ct])\n    var_idx = [gene_to_idx[g] for g in genes_ct]\n    X_sub = adata_all.X[mask, :][:, var_idx]  # slice once\n    for j, g in enumerate(genes_ct):\n        frac_cache_inct[(ct, g)] = fraction_expressed(X_sub[:, j], thres=EXPR_THRES)\nprint(f"[INFO] Cached in-ct fractions: {len(frac_cache_inct)}")\n\n# ============================================================\n# Step 4. Add BOTH sets of columns:\n#   - expr_frac_max_in_ct, expr_ge10pct_in_ct\n#   - expr_frac_max_ALLcells, expr_ge10pct_ALLcells\n# ============================================================\nexpr_frac_best_inct = []\nexpr_ge10pct_inct = []\nexpr_frac_best_all = []\nexpr_ge10pct_all = []\n\nfor ct, genes_list in zip(df["celltype_norm"].values, df["_gene_list"].values):\n    if not genes_list:\n        expr_frac_best_inct.append(np.nan)\n        expr_ge10pct_inct.append(False)\n        expr_frac_best_all.append(np.nan)\n        expr_ge10pct_all.append(False)\n        continue\n\n    # in_ct\n    fr_inct = [frac_cache_inct.get((ct, g), np.nan) for g in genes_list]\n    fr_inct_num = [x for x in fr_inct if np.isfinite(x)]\n    max_inct = max(fr_inct_num) if len(fr_inct_num) else np.nan\n    ok_inct = bool(np.isfinite(max_inct) and max_inct >= MIN_EXPR_FRAC)\n\n    # ALLcells\n    fr_all = [frac_cache_all.get(g, np.nan) for g in genes_list]\n    fr_all_num = [x for x in fr_all if np.isfinite(x)]\n    max_all = max(fr_all_num) if len(fr_all_num) else np.nan\n    ok_all = bool(np.isfinite(max_all) and max_all >= MIN_EXPR_FRAC)\n\n    expr_frac_best_inct.append(max_inct)\n    expr_ge10pct_inct.append(ok_inct)\n    expr_frac_best_all.append(max_all)\n    expr_ge10pct_all.append(ok_all)\n\ndf["expr_frac_max_in_ct"] = expr_frac_best_inct\ndf["expr_ge10pct_in_ct"] = expr_ge10pct_inct\ndf["expr_frac_max_ALLcells"] = expr_frac_best_all\ndf["expr_ge10pct_ALLcells"] = expr_ge10pct_all\n\ndf = df.drop(columns=["_gene_list"], errors="ignore")\ndf.to_csv(OUT_TSV, sep="\\t", index=False)\nprint(f"[OK] Wrote: {OUT_TSV}")\n\n# ============================================================\n# Step 5. Summary by (mode, window, tag):\n#   denominator: HOMER sig motifs across all celltypes (sum & union)\n# ============================================================\nprint("\\n[INFO] Step 5: Counting HOMER significant motifs per mode/window/tag across all celltypes...")\n\ndf2 = df.copy()\ndf2["mode_norm"] = df2["mode"].map(normalize_mode)\ndf2["window"] = pd.to_numeric(df2["window"], errors="coerce")\ndf2 = df2.dropna(subset=["window"]).copy()\ndf2["window"] = df2["window"].astype(int)\ndf2["tag"] = df2["tag"].astype(str)\ndf2["celltype_norm"] = df2[ct_col].map(normalize_celltype)\n\ncombos = sorted(set(zip(df2["mode_norm"].values, df2["window"].values, df2["tag"].values, df2["celltype_norm"].values)))\nprint(f"[INFO] Unique combos from table: {len(combos)} (mode,window,tag,celltype)")\n\nmwt_to_sum = defaultdict(int)\nmwt_to_union = defaultdict(set)\n\nfor (m, w, tg, ct) in combos:\n    fp = knownresults_path(HOMER_BASE, str(m), int(w), str(ct), str(tg))\n    if not os.path.exists(fp):\n        continue\n    try:\n        q_all = load_knownResults_motif_to_q_all(fp)\n    except Exception as e:\n        print(f"[WARN] parse fail: {fp} | {type(e).__name__}: {e}")\n        continue\n    q_all = pd.to_numeric(q_all, errors="coerce").dropna()\n    q_sig = q_all[q_all <= Q_CUTOFF]\n    key_mwt = (str(m), int(w), str(tg))\n    mwt_to_sum[key_mwt] += int(q_sig.shape[0])                 # sum over celltypes\n    mwt_to_union[key_mwt].update(q_sig.index.tolist())         # union over celltypes\n\n# ---------- Numerators (two expr filters) ----------\ndef collect_pass_stats(df_pass: pd.DataFrame):\n    mwt_rows = df_pass.groupby(["mode_norm", "window", "tag"]).size().to_dict()\n    mwt_genes = defaultdict(set)\n    for m, w, tg, mg in zip(df_pass["mode_norm"].values, df_pass["window"].values, df_pass["tag"].values, df_pass[gene_col].values):\n        for g in split_genes(mg):\n            mwt_genes[(str(m), int(w), str(tg))].add(g)\n    return mwt_rows, mwt_genes\n\ndf_pass_inct = df2[df2["expr_ge10pct_in_ct"].astype(bool)].copy()\ndf_pass_all  = df2[df2["expr_ge10pct_ALLcells"].astype(bool)].copy()\n\nmwt_rows_inct, mwt_genes_inct = collect_pass_stats(df_pass_inct)\nmwt_rows_all,  mwt_genes_all  = collect_pass_stats(df_pass_all)\n\n# ---------- Build summary ----------\nsummary_rows = []\nall_mwt = sorted(set(list(mwt_to_sum.keys()) +\n                     list(mwt_rows_inct.keys()) + list(mwt_genes_inct.keys()) +\n                     list(mwt_rows_all.keys())  + list(mwt_genes_all.keys())))\n\nfor (m, w, tg) in all_mwt:\n    sig_sum = int(mwt_to_sum.get((m, w, tg), 0))\n    sig_union = int(len(mwt_to_union.get((m, w, tg), set())))\n\n    pass_rows_inct = int(mwt_rows_inct.get((m, w, tg), 0))\n    pass_genes_inct = int(len(mwt_genes_inct.get((m, w, tg), set())))\n\n    pass_rows_all = int(mwt_rows_all.get((m, w, tg), 0))\n    pass_genes_all = int(len(mwt_genes_all.get((m, w, tg), set())))\n\n    summary_rows.append({\n        "mode": str(m),\n        "window": int(w),\n        "tag": str(tg),\n\n        "homer_sig_motifs_sum_allCT": sig_sum,\n        "homer_sig_motifs_union_allCT": sig_union,\n\n        # in-ct\n        "exprPass_inCT_rows_sum_allCT": pass_rows_inct,\n        "exprPass_inCT_uniqueGenes_sum_allCT": pass_genes_inct,\n        "ratio_inCT_rows_over_homerSig_sumCT": (pass_rows_inct / sig_sum) if sig_sum > 0 else np.nan,\n        "ratio_inCT_uniqueGenes_over_homerSig_sumCT": (pass_genes_inct / sig_sum) if sig_sum > 0 else np.nan,\n        "ratio_inCT_rows_over_homerSig_unionCT": (pass_rows_inct / sig_union) if sig_union > 0 else np.nan,\n        "ratio_inCT_uniqueGenes_over_homerSig_unionCT": (pass_genes_inct / sig_union) if sig_union > 0 else np.nan,\n\n        # ALLcells\n        "exprPass_ALLcells_rows_sum_allCT": pass_rows_all,\n        "exprPass_ALLcells_uniqueGenes_sum_allCT": pass_genes_all,\n        "ratio_ALLcells_rows_over_homerSig_sumCT": (pass_rows_all / sig_sum) if sig_sum > 0 else np.nan,\n        "ratio_ALLcells_uniqueGenes_over_homerSig_sumCT": (pass_genes_all / sig_sum) if sig_sum > 0 else np.nan,\n        "ratio_ALLcells_rows_over_homerSig_unionCT": (pass_rows_all / sig_union) if sig_union > 0 else np.nan,\n        "ratio_ALLcells_uniqueGenes_over_homerSig_unionCT": (pass_genes_all / sig_union) if sig_union > 0 else np.nan,\n    })\n\nsummary_df = pd.DataFrame(summary_rows).sort_values(["mode", "window", "tag"]).reset_index(drop=True)\nsummary_df.to_csv(OUT_SUMMARY_TSV, sep="\\t", index=False)\nprint(f"\\n[OK] Wrote summary: {OUT_SUMMARY_TSV}")\nprint("\\n[PREVIEW] summary head:")\nprint(summary_df.head(30))'

def recompute_motifs(args, output):
    import subprocess,shutil,json,hashlib
    import pandas as pd
    homer = Path(args.homer).resolve()
    rscript = args.rscript
    env=dict(os.environ)
    env['PATH']=str(homer.parent)+':'+env.get('PATH','')
    check='p<-c("JASPAR2022","TFBSTools","org.Mm.eg.db","AnnotationDbi","data.table","stringr");m<-p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)];if(length(m))stop(paste("Missing R packages:",paste(m,collapse=", ")))'
    subprocess.run([str(rscript),'--vanilla','-e',check],check=True,env=env)
    summary=pd.read_csv(args.pairs_root/'SUMMARY.by_celltype.wide.fcTop25Bottom25.tsv',sep='\t')
    count_col = 'n_top25_one_side_50000'
    types=list(dict.fromkeys(summary.loc[summary[count_col]>0,'celltype'].astype(str)))
    types=[ct for ct in types if ct.strip().replace(' ', '_').casefold() != 'epiblast_and_ps']
    if not types:
        raise ValueError('No eligible cell types in the 6f summary')
    args.celltypes=tuple(types)
    # A separate analysis tree prevents old 16-type HOMER outputs from entering
    # the mapping and heatmap scans when this 15-type version is rerun.
    working=output/'upstream_15types_no_epiblast';target=working/'one_side/50000';target.mkdir(parents=True,exist_ok=True)
    provenance=[]
    for ct in types:
        for prefix in ['gene_stripe_pairs.TOP25','background_pairs.BOTTOM25']:
            src=args.pairs_root/'one_side/50000'/f'{prefix}.{ct}.tsv'
            dst=target/src.name
            shutil.copyfile(src,dst)
            provenance.append(dict(celltype=ct,path=str(src),sha256=hashlib.sha256(src.read_bytes()).hexdigest()))
    (output/'pair_input_provenance.json').write_text(json.dumps(provenance,indent=2))
    # Only current summary types may enter analysis; stale copied inputs are excluded.
    bed_code=BED_SOURCE.replace(AUTHOR_BASE, escaped_path(working))
    bed_code=bed_code.replace('        print(f"[INFO] CROSS_DEDUP_POLICY = {CROSS_DEDUP_POLICY}")\n','')
    bed_code=bed_code.replace('cts = sorted(fg_cts | bg_cts)','cts = sorted(set(fg_cts | bg_cts) & '+repr(set(types))+')')
    exec(compile(bed_code,'author_BED','exec'),{'__name__':'__main__'})
    hbase=working/'homer_from_pairs_per_ct_3beds_200bp_anchorall_distalenddirection'
    for ct in types:
        for tag in ['anchor','distal_end']:
            bed=target/'beds_for_homer_per_ct_200bp_anchorall_distalenddirection'/ct
            fg=bed/f'stripe_{tag}.bed';bg=bed/f'background_stripe_{tag}.bed'
            if not fg.stat().st_size or not bg.stat().st_size:
                raise ValueError(f'Empty HOMER foreground/background: {ct} {tag}')
            dest=hbase/'mode_one_side/window_50000'/ct/f'{tag}.TOP25_vs_BG'
            dest.mkdir(parents=True,exist_ok=True)
            with (dest/'run.log').open('w') as log:
                subprocess.run([str(homer),str(fg),'mm10',str(dest),'-bg',str(bg),'-size','given','-mask','-len','8,10,12','-p',str(args.threads)],check=True,env=env,stdout=log,stderr=subprocess.STDOUT)
    rfile=output/'author_motif_mapping.R';rfile.write_text(
        MAPPING_R.replace(AUTHOR_BASE, escaped_path(working))
                 .replace('__RNA_GENES__', escaped_path(args.rna_10x / 'genes.tsv')),
        encoding='utf-8',
    )
    subprocess.run([str(rscript),'--vanilla',str(rfile)],check=True,env=env)
    expression = (EXPRESSION_SOURCE.replace(AUTHOR_BASE, escaped_path(working))
                  .replace('__RNA_DIR__', escaped_path(args.rna_10x))
                  .replace('__METADATA__', escaped_path(args.metadata)))
    exec(compile(expression, 'author_expression_flags', 'exec'), {'__name__': '__main__'})
    args.homer_base=hbase
    args.expression_table=working/'motif_to_mouse_genes_by_200bp_anchorall_distalenddirection/sigTF_mapped_fullListValidated.qLe0.05.ALL_modes.addExpr10pct.byCelltype_AND_ALLcells.rawCounts.tsv'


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
