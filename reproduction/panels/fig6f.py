#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import os
from pathlib import Path

# Pairing and UpSet adapt the original notebook-based reproduction.

def stripe_score_path(args, celltype):
    if args.catalog_manifest is not None:
        return args.score_files[celltype]
    score = args.score_dir / f'stripe_score_{celltype}.tsv'
    lowercase = args.score_dir / f'stripe_score_{celltype.lower()}.tsv'
    return str(lowercase if not score.is_file() and lowercase.is_file() else score)

def author_upset(args, output):
    # 4.把不同 celltype 的 gene_stripe_pairs.TOP25 结果转成基因组区间，
    # 然后按“基因 + 区间重叠”合并成元素，最后画跨 celltype 的 UpSet overlap 图。

    import os
    import re
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    from matplotlib import font_manager as fm
    import os

    # =========================
    # Font
    # =========================
    ARIAL_PATH = os.environ.get("SCSTRIPE_ARIAL", "")

    if os.path.exists(ARIAL_PATH):
        fm.fontManager.addfont(ARIAL_PATH)
        ARIAL_NAME = fm.FontProperties(fname=ARIAL_PATH).get_name()
    else:
        ARIAL_NAME = "DejaVu Sans"

    mpl.rcParams["font.family"] = ARIAL_NAME

    # =========================
    # Global style
    # =========================
    mpl.rcParams.update({
        "font.size": 8,
        "axes.titlesize": 10,
        "axes.labelsize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,

        "axes.linewidth": 1,
        "xtick.major.width": 1,
        "ytick.major.width": 1,

        "xtick.direction": "out",
        "ytick.direction": "out",

        "pdf.fonttype": 42,
        "ps.fonttype": 42
    })

    # -----------------------------
    # Params (EDIT THESE)
    # -----------------------------
    OUT_BASE = str(args.input_dir)
    WINDOW_LIST = [args.window]
    PROX_MODES = ["one_side"]   # ✅ NEW

    SUMMARY_WIDE = os.path.join(OUT_BASE, "SUMMARY.by_celltype.wide.fcTop25Bottom25.tsv")

    # stripe score tables (per celltype)
    # Plot controls
    MIN_SET_SIZE_TO_SHOW = 1
    MAX_SETS_IN_PLOT = 25
    TOP_INTERSECTIONS = 60
    MIN_INTERSECTION_SIZE = args.min_intersection

    # Overlap rule for merging intervals
    TOUCH_COUNTS_AS_OVERLAP = True  # True: s <= cur_end counts as overlap; False: strict s < cur_end

    # Output
    DPI = 200


    # -----------------------------
    # Helpers
    # -----------------------------
    def normalize_celltype(s: str) -> str:
        return re.sub(r"_+", "_", str(s).strip().replace(" ", "_"))

    def normalize_chr(s: str) -> str:
        s = str(s).strip()
        return s if s.lower().startswith("chr") else "chr" + s

    def sanitize_filename(s: str) -> str:
        s = str(s)
        s = re.sub(r"\s+", "_", s)
        s = re.sub(r"[^A-Za-z0-9_\-\.]", "_", s)
        s = re.sub(r"_+", "_", s)
        return s

    def ct_pair_file_for_window_mode(window_bp: int, ct_norm: str, mode: str) -> str:
        """
        New layout:
          OUT_BASE/mode/window/gene_stripe_pairs.TOP25.{ct}.tsv
        """
        return os.path.join(
            OUT_BASE, mode, str(int(window_bp)),
            f"gene_stripe_pairs.TOP25.{ct_norm}.tsv"
        )


    def pretty_celltype(ct: str) -> str:
        ct = str(ct).replace("_", " ")
        return ct[:1].upper() + ct[1:]


    def stripe_path_for_celltype(ct_norm: str) -> str:
        return stripe_score_path(args, ct_norm)

    def load_stripe_positions6(ct_norm: str) -> pd.DataFrame:
        """
        Need chr,pos1,pos2,chr2,pos3,pos4 (for one_side).
        We assume stripe meta is first 11 cols; the first 6 positional columns are these.
        """
        spath = stripe_path_for_celltype(ct_norm)
        if not os.path.exists(spath):
            raise FileNotFoundError(f"Missing stripe file for {ct_norm}: {spath}")

        stripe_df = pd.read_csv(spath, sep="\t", dtype=str)
        if stripe_df.shape[1] < 13:
            raise ValueError(f"Stripe file format unexpected (cols<13): {spath}")

        stripe_meta = stripe_df.iloc[:, :11].copy()
        cols = {c.lower(): c for c in stripe_meta.columns}

        # prefer explicit names, else fallback to first 6 cols
        def pick(cands, fallback_idx):
            for k in cands:
                if k in cols:
                    return cols[k]
            return stripe_meta.columns[fallback_idx] if fallback_idx < stripe_meta.shape[1] else None

        chr_col  = pick(["chr", "chrom", "chromosome"], 0)
        pos1_col = pick(["pos1", "start1", "anchor1", "x1", "i1"], 1)
        pos2_col = pick(["pos2", "start2", "anchor2", "x2", "i2"], 2)
        chr2_col = pick(["chr2"], 3)
        pos3_col = pick(["pos3"], 4)
        pos4_col = pick(["pos4"], 5)

        need = [chr_col, pos1_col, pos2_col, chr2_col, pos3_col, pos4_col]
        if any(x is None for x in need):
            raise ValueError(f"Cannot infer stripe 6 cols for {ct_norm}. Meta columns={list(stripe_meta.columns)}")

        pos = pd.DataFrame({
            "chr":  stripe_meta[chr_col].map(normalize_chr),
            "pos1": pd.to_numeric(stripe_meta[pos1_col], errors="coerce"),
            "pos2": pd.to_numeric(stripe_meta[pos2_col], errors="coerce"),
            "chr2": stripe_meta[chr2_col].map(normalize_chr),
            "pos3": pd.to_numeric(stripe_meta[pos3_col], errors="coerce"),
            "pos4": pd.to_numeric(stripe_meta[pos4_col], errors="coerce"),
        }, index=np.arange(stripe_meta.shape[0]))

        pos = pos.dropna(subset=["chr","pos1","pos2","chr2","pos3","pos4"]).copy()
        pos["pos1"] = pos["pos1"].astype(np.int64)
        pos["pos2"] = pos["pos2"].astype(np.int64)
        pos["pos3"] = pos["pos3"].astype(np.int64)
        pos["pos4"] = pos["pos4"].astype(np.int64)

        # ensure anchor order (pos1<=pos2) to make intervals consistent
        swap = pos["pos1"] > pos["pos2"]
        if swap.any():
            tmp = pos.loc[swap, "pos1"].copy()
            pos.loc[swap, "pos1"] = pos.loc[swap, "pos2"]
            pos.loc[swap, "pos2"] = tmp

        return pos

    def read_pairs_one_window_mode(ct_norm: str, window_bp: int, mode: str) -> pd.DataFrame:
        fp = ct_pair_file_for_window_mode(window_bp, ct_norm, mode)
        if not os.path.exists(fp):
            return pd.DataFrame(columns=["celltype", "window_bp", "mode", "gene", "stripe_row"])

        df = pd.read_csv(fp, sep="\t", dtype=str)
        if df.empty or ("stripe_row" not in df.columns) or ("gene" not in df.columns):
            return pd.DataFrame(columns=["celltype", "window_bp", "mode", "gene", "stripe_row"])

        out = df[["gene", "stripe_row"]].copy()
        out["celltype"] = ct_norm
        out["window_bp"] = int(window_bp)
        out["mode"] = mode

        out["stripe_row"] = pd.to_numeric(out["stripe_row"], errors="coerce")
        out = out.dropna(subset=["stripe_row"]).copy()
        out["stripe_row"] = out["stripe_row"].astype(int)

        out["gene"] = out["gene"].astype(str)
        out = out[out["gene"].notna() & (out["gene"].str.len() > 0)].copy()
        return out[["celltype", "window_bp", "mode", "gene", "stripe_row"]]

    def one_side_interval(pos1, pos2, pos3, pos4, window):
        """
        按你之前定义：
          - pos1 == pos3  -> (pos1, pos2+W)
          - pos2 == pos4  -> (pos1-W, pos2)
          - else fallback -> (pos1-W, pos2+W)
        """
        pos1 = int(pos1); pos2 = int(pos2); pos3 = int(pos3); pos4 = int(pos4)
        w = int(window)

        if pos1 == pos3:
            s, e = pos1, pos2 + w
        elif pos2 == pos4:
            s, e = pos1 - w, pos2
        else:
            s, e = pos1 - w, pos2 + w

        if s < 0:
            s = 0
        if e < s:
            s, e = e, s
        return int(s), int(e)

    def build_intervals(pairs_df: pd.DataFrame, stripe_pos6: pd.DataFrame, window_bp: int, mode: str) -> pd.DataFrame:
        """
        Convert (gene,stripe_row) to interval based on mode.
        """
        df = pairs_df.copy().reset_index(drop=True)
        if df.empty:
            return pd.DataFrame(columns=["celltype", "gene", "mode", "chr", "start", "end"])

        df = df[df["stripe_row"].between(0, stripe_pos6.shape[0] - 1)].copy()
        if df.empty:
            return pd.DataFrame(columns=["celltype", "gene", "mode", "chr", "start", "end"])

        pos = stripe_pos6.loc[df["stripe_row"]].reset_index(drop=True)

        df["chr"] = pos["chr"].astype(str)
        df["pos1"] = pos["pos1"].to_numpy(np.int64)
        df["pos2"] = pos["pos2"].to_numpy(np.int64)
        df["pos3"] = pos["pos3"].to_numpy(np.int64)
        df["pos4"] = pos["pos4"].to_numpy(np.int64)

        df = df.dropna(subset=["pos1","pos2","chr"]).copy()

        w = int(window_bp)

        if mode == "anchor_only":
            df["start"] = df["pos1"].astype(np.int64)
            df["end"]   = df["pos2"].astype(np.int64)

        elif mode == "both_ext":
            df["start"] = np.maximum(df["pos1"].astype(np.int64) - w, 0)
            df["end"]   = (df["pos2"].astype(np.int64) + w)

        elif mode == "one_side":
            starts = []
            ends = []
            for p1, p2, p3, p4 in zip(df["pos1"].tolist(), df["pos2"].tolist(), df["pos3"].tolist(), df["pos4"].tolist()):
                s, e = one_side_interval(p1, p2, p3, p4, w)
                starts.append(s)
                ends.append(e)
            df["start"] = np.array(starts, dtype=np.int64)
            df["end"]   = np.array(ends, dtype=np.int64)

        else:
            raise ValueError(f"Unknown mode={mode}")

        df["chr"] = df["chr"].map(normalize_chr)
        df = df.drop_duplicates(subset=["celltype", "gene", "mode", "chr", "start", "end"]).copy()
        return df[["celltype", "gene", "mode", "chr", "start", "end"]]

    def merge_intervals_to_gene_clusters(intervals: pd.DataFrame) -> pd.DataFrame:
        """
        Merge intervals within each (gene, chr) into clusters,
        cluster == one "element" in UpSet
        """
        clusters = []
        for gene, gsub in intervals.groupby("gene", sort=False):
            for chr_name, sub in gsub.groupby("chr", sort=False):
                sub = sub.sort_values(["start", "end"]).reset_index(drop=True)
                if sub.shape[0] == 0:
                    continue

                cur_start = int(sub.loc[0, "start"])
                cur_end   = int(sub.loc[0, "end"])

                for i in range(1, sub.shape[0]):
                    s = int(sub.loc[i, "start"])
                    e = int(sub.loc[i, "end"])
                    overlap = (s <= cur_end) if TOUCH_COUNTS_AS_OVERLAP else (s < cur_end)
                    if overlap:
                        cur_end = max(cur_end, e)
                    else:
                        clusters.append({"gene": gene, "chr": chr_name, "start": cur_start, "end": cur_end})
                        cur_start, cur_end = s, e

                clusters.append({"gene": gene, "chr": chr_name, "start": cur_start, "end": cur_end})

        cl = pd.DataFrame(clusters)
        if cl.empty:
            return pd.DataFrame(columns=["element_id", "gene", "chr", "start", "end"])

        cl["element_id"] = cl.apply(lambda r: f"{r['gene']}||{r['chr']}:{int(r['start'])}-{int(r['end'])}", axis=1)
        return cl[["element_id", "gene", "chr", "start", "end"]]

    def assign_intervals_to_gene_clusters(intervals: pd.DataFrame, clusters: pd.DataFrame) -> pd.DataFrame:
        """
        Assign each interval to a merged cluster element_id (within gene+chr).
        """
        if intervals.empty or clusters.empty:
            out = intervals.copy()
            out["element_id"] = None
            return out

        key_to_cl = {}
        for (gene, chr_name), sub in clusters.groupby(["gene", "chr"], sort=False):
            key_to_cl[(gene, chr_name)] = sub.sort_values(["start", "end"]).reset_index(drop=True)

        parts = []
        for (gene, chr_name), sub in intervals.groupby(["gene", "chr"], sort=False):
            cl = key_to_cl.get((gene, chr_name), None)
            sub = sub.sort_values(["start", "end"]).reset_index(drop=True)
            if cl is None or cl.empty:
                sub["element_id"] = None
                parts.append(sub)
                continue

            ci = 0
            elem_ids = []
            for i in range(sub.shape[0]):
                s = int(sub.loc[i, "start"])
                e = int(sub.loc[i, "end"])

                while ci < cl.shape[0] and int(cl.loc[ci, "end"]) < s:
                    ci += 1
                if ci >= cl.shape[0]:
                    elem_ids.append(None)
                    continue

                cstart = int(cl.loc[ci, "start"])
                cend   = int(cl.loc[ci, "end"])
                ok = (not (e < cstart or s > cend)) if TOUCH_COUNTS_AS_OVERLAP else ((s < cend) and (e > cstart))
                elem_ids.append(cl.loc[ci, "element_id"] if ok else None)

            sub["element_id"] = elem_ids
            parts.append(sub)

        out = pd.concat(parts, axis=0, ignore_index=True)
        out = out.dropna(subset=["element_id"]).copy()
        return out

    def upset_row_sum_table(upset_series: pd.Series, celltypes: list) -> pd.DataFrame:
        idx = upset_series.index
        names = list(idx.names) if hasattr(idx, "names") else [None] * len(celltypes)

        rows = []
        for i, ct in enumerate(celltypes):
            if ct in names:
                mask = idx.get_level_values(ct)
            else:
                mask = idx.get_level_values(i)
            rows.append({"celltype": ct, "upset_row_sum": int(upset_series[mask].sum())})
        return pd.DataFrame(rows)


    # -----------------------------
    # Load filtered celltypes (from SUMMARY_WIDE)
    # -----------------------------
    if not os.path.exists(SUMMARY_WIDE):
        raise FileNotFoundError(f"Missing SUMMARY_WIDE: {SUMMARY_WIDE}")

    summary = pd.read_csv(SUMMARY_WIDE, sep="\t", dtype=str)
    if "celltype" not in summary.columns:
        raise ValueError(f"SUMMARY_WIDE missing 'celltype'. Columns: {list(summary.columns)}")

    summary = summary[pd.to_numeric(summary[f"n_top25_one_side_{args.window}"],errors="coerce").fillna(0)>0]
    celltypes_all = sorted({normalize_celltype(x) for x in summary["celltype"].dropna().tolist()})
    print(f"[INFO] Filtered celltypes from SUMMARY_WIDE: {len(celltypes_all)}")

    # cache stripe meta per celltype (pos1,pos2,pos3,pos4) for one_side
    stripe_pos_cache = {}

    # -----------------------------
    # Main loop: mode x window
    # -----------------------------
    for mode in PROX_MODES:
        for window_bp in WINDOW_LIST:
            print("\n" + "=" * 100)
            print(f"[MODE] {mode} | [WINDOW] {int(window_bp)}")
            print("=" * 100)

            out_dir = os.path.join(str(output), "UPSET", mode, str(int(window_bp)))
            os.makedirs(out_dir, exist_ok=True)

            out_upset_pdf = os.path.join(out_dir, f"UPSET.gene_and_intervalOverlap.mode_{mode}.window_{int(window_bp)}.pdf")
            out_counts_tsv = os.path.join(out_dir, f"OVERLAP_COUNTS.gene_and_intervalOverlap.mode_{mode}.window_{int(window_bp)}.tsv")
            out_mem_tsv = os.path.join(out_dir, f"MEMBERSHIP_MATRIX.gene_and_intervalOverlap.mode_{mode}.window_{int(window_bp)}.tsv")
            out_clusters_tsv = os.path.join(out_dir, f"CLUSTERS.gene_and_intervalOverlap.mode_{mode}.window_{int(window_bp)}.tsv")
            out_rowsum_tsv = os.path.join(out_dir, f"UPSET_ROW_SUMMARY.gene_and_intervalOverlap.mode_{mode}.window_{int(window_bp)}.tsv")

            interval_parts = []
            raw_pairs_per_ct = {}

            # collect intervals from all celltypes
            for ct in celltypes_all:
                pairs = read_pairs_one_window_mode(ct, window_bp, mode)
                raw_pairs_per_ct[ct] = int(pairs.shape[0])
                if pairs.empty:
                    continue

                if ct not in stripe_pos_cache:
                    stripe_pos_cache[ct] = load_stripe_positions6(ct)

                iv = build_intervals(pairs, stripe_pos_cache[ct], window_bp=int(window_bp), mode=mode)
                if not iv.empty:
                    interval_parts.append(iv)

            if len(interval_parts) == 0:
                print("[WARN] No intervals found for this (mode,window). Skip.")
                continue

            intervals_all = pd.concat(interval_parts, axis=0, ignore_index=True)
            print(f"[INFO] Total intervals (mode={mode}, window={int(window_bp)}): {intervals_all.shape[0]}")

            clusters = merge_intervals_to_gene_clusters(
                intervals_all[["gene", "chr", "start", "end"]].drop_duplicates()
            )
            if clusters.empty:
                print("[WARN] No clusters built for this (mode,window). Skip.")
                continue

            clusters.to_csv(out_clusters_tsv, sep="\t", index=False)
            print(f"[INFO] Saved clusters: {out_clusters_tsv}")
            print(f"[INFO] Total elements (gene+interval clusters): {clusters.shape[0]}")

            intervals_all = assign_intervals_to_gene_clusters(intervals_all, clusters)
            print(f"[INFO] Intervals assigned to element_id: {intervals_all.shape[0]}")

            # build per-celltype element sets
            ct_to_set = {}
            for ct, sub in intervals_all.groupby("celltype", sort=False):
                ct_to_set[ct] = set(sub["element_id"].astype(str).tolist())

            ct_to_set = {ct: s for ct, s in ct_to_set.items() if len(s) >= MIN_SET_SIZE_TO_SHOW}
            if len(ct_to_set) == 0:
                print("[WARN] No celltypes left after filtering. Skip.")
                continue

            if len(ct_to_set) > MAX_SETS_IN_PLOT:
                ct_sorted = sorted(ct_to_set.keys(), key=lambda c: len(ct_to_set[c]), reverse=True)
                kept_ct = ct_sorted[:MAX_SETS_IN_PLOT]
                ct_to_set = {ct: ct_to_set[ct] for ct in kept_ct}
                print(f"[WARN] Too many celltypes, keep top {MAX_SETS_IN_PLOT} by set size.")

            celltypes_kept = list(ct_to_set.keys())
            pretty_celltypes_kept = [pretty_celltype(ct) for ct in celltypes_kept]
            pretty_to_raw = {pretty_celltype(ct): ct for ct in celltypes_kept}

            # pairwise overlap stats
            rows = []
            for i, a in enumerate(celltypes_kept):
                for j in range(i + 1, len(celltypes_kept)):
                    b = celltypes_kept[j]
                    inter = ct_to_set[a] & ct_to_set[b]
                    union = ct_to_set[a] | ct_to_set[b]
                    rows.append({
                        "mode": mode,
                        "window_bp": int(window_bp),
                        "celltype_A": a,
                        "celltype_B": b,
                        "n_elements_A": len(ct_to_set[a]),
                        "n_elements_B": len(ct_to_set[b]),
                        "n_overlap_elements": len(inter),
                        "jaccard": len(inter) / max(1, len(union)),
                    })
            pd.DataFrame(rows).sort_values(["n_overlap_elements", "jaccard"], ascending=False)\
                .to_csv(out_counts_tsv, sep="\t", index=False)
            print(f"[INFO] Saved pairwise overlap stats: {out_counts_tsv}")

            # membership matrix
            all_elem = sorted(set().union(*ct_to_set.values()))
            mem = pd.DataFrame({"element_id": all_elem})
            for ct, pretty_ct in zip(celltypes_kept, pretty_celltypes_kept):
                mem[pretty_ct] = mem["element_id"].isin(ct_to_set[ct])

            mem.to_csv(out_mem_tsv, sep="\t", index=False)
            print(f"[INFO] Saved membership matrix: {out_mem_tsv}")

            # # UpSet + row-sum
            from upsetplot import UpSet

            indicators = mem.set_index("element_id")[pretty_celltypes_kept].astype(bool)
            upset_series = indicators.value_counts(sort=False)

            upset_series = upset_series[upset_series >= MIN_INTERSECTION_SIZE]
            if len(upset_series) == 0:
                print(f"[WARN] No intersections >= {MIN_INTERSECTION_SIZE}. Skip.")
                continue

            if TOP_INTERSECTIONS is not None and len(upset_series) > TOP_INTERSECTIONS:
                upset_series = upset_series.sort_values(ascending=False).iloc[:TOP_INTERSECTIONS]

            tab = upset_row_sum_table(upset_series, celltypes_kept)
            tab["mode"] = mode
            tab["window_bp"] = int(window_bp)
            tab["raw_pairs"] = tab["celltype"].map(lambda ct: int(raw_pairs_per_ct.get(ct, 0))).astype(int)
            tab["element_set_size"] = tab["celltype"].map(lambda ct: int(len(ct_to_set.get(ct, set())))).astype(int)
            tab = tab[["mode", "window_bp", "celltype", "raw_pairs", "element_set_size", "upset_row_sum"]]
            tab.to_csv(out_rowsum_tsv, sep="\t", index=False)
            print(f"[INFO] Saved upset row-sum table: {out_rowsum_tsv}")

            up = UpSet(
                upset_series,
                show_counts=True,
                sort_by="cardinality",
                sort_categories_by="cardinality",
                intersection_plot_elements=15,   # 原来如果更大，就压缩它
                min_subset_size=MIN_INTERSECTION_SIZE,
                element_size=12
            )

            axes = up.plot()

            fig = plt.gcf()
            fig.set_size_inches(7, 6)

            # ==============================
            # ✅ Replace totals bars with RAW pair counts (same trick as your old code)
            # ==============================
            ax_totals = axes.get("totals", None)
            ax_matrix = axes.get("matrix", None)

            if ax_totals is not None and ax_matrix is not None:
                fig = plt.gcf()
                fig.canvas.draw()

                y_ticks = ax_matrix.get_yticks()
                y_labels = [t.get_text() for t in ax_matrix.get_yticklabels()]

                pairs = [(y, lab) for y, lab in zip(y_ticks, y_labels) if str(lab).strip() != ""]
                if len(pairs) == 0:
                    pairs = list(zip(np.arange(len(celltypes_kept)), celltypes_kept))

                y_ticks = np.array([p[0] for p in pairs], float)
                y_labels = [p[1] for p in pairs]

                raw_sizes = np.array(
                    [int(raw_pairs_per_ct.get(pretty_to_raw.get(ct, ct), 0)) for ct in y_labels],
                    dtype=int
                )
                ax_totals.cla()
                bars = ax_totals.barh(
                    y_ticks, raw_sizes,
                    height=0.8, align="center",
                    color="black", edgecolor="black", linewidth=0
                )

                ax_totals.invert_xaxis()
                ax_totals.yaxis.tick_right()
                ax_totals.yaxis.set_label_position("right")

                ax_totals.set_yticks(y_ticks)
                ax_totals.set_yticklabels(y_labels, fontsize=8)

                ax_totals.xaxis.set_ticks_position("bottom")
                ax_totals.xaxis.set_label_position("bottom")
                ax_totals.set_xlabel("RAW #pairs (rows)")

                ax_totals.set_axisbelow(True)
                ax_totals.grid(axis="x", which="major", linestyle="-", linewidth=0.6, color="0.7", alpha=0.8)

                x_max = int(raw_sizes.max()) if raw_sizes.size else 1
                left_margin = int(x_max * 0.25)
                ax_totals.set_xlim(x_max + left_margin, 0)

                pad = max(10, int(x_max * 0.01))
                for rect, val in zip(bars, raw_sizes):
                    y = rect.get_y() + rect.get_height() / 2
                    ax_totals.text(
                        val + pad, y, f"{val}",
                        va="center", ha="right",
                        fontsize=8, color="black",
                        clip_on=False
                    )

                ax_totals.set_ylim(ax_matrix.get_ylim())
            else:
                print("[WARN] Could not find totals/matrix axes. keys=", list(axes.keys()))

            plt.suptitle(
                f"Gene+Interval overlap across celltypes | mode={mode} | window={int(window_bp)} | "
                f"touch_overlap={TOUCH_COUNTS_AS_OVERLAP} | min_intersection>={MIN_INTERSECTION_SIZE}",
                y=1.02, fontsize=12
            )
            plt.tight_layout()
            plt.savefig(out_upset_pdf, dpi=DPI)
            plt.close()
            print(f"[INFO] Saved UpSet plot: {out_upset_pdf}")

    print("\n[DONE] All modes/windows processed.")

def recompute_pairs(args, output):
    # 3.对每个 celltype，找出“靠近 stripe 的基因–stripe 配对”，再按 stripe 高分组 vs 低分组比较基因表达 fold change，
    # 最后取 FC 最高的前 25% 作为目标集合、最低的后 25% 作为背景集合。
    # gene-stripe pair (Top25% FC vs Bottom25% FC) new one side

    import os
    import re
    import numpy as np
    import pandas as pd
    import scipy.io
    import scipy.sparse as sp
    import scanpy as sc

    # ============================================================
    # Step 0. Parameters
    # ============================================================
    WINDOW_LIST = [args.window]
    PROX_MODES = ["one_side"]  

    TENX_DIR = str(args.rna_10x)
    META_PATH = args.metadata
    GENE_POS_PATH = args.gene_positions

    OUT_BASE = str(output)
    os.makedirs(OUT_BASE, exist_ok=True)

    # -------- grouping rule params ----------
    STRIPE_THRESH = 2.0
    MIN_TOP_N = 10
    MAX_TOP_FRAC = 0.30

    MIN_CELLS_PER_CT = 1
    MIN_STRIPES_ROWS = args.min_catalog_rows

    # FC compute
    USE_EXPM1_FOR_FC = True
    EPS = 1e-8

    # quantile cutoffs
    TOP_Q = 0.75
    BOT_Q = 0.25

    # ============================================================
    # Step 1. Helpers
    # ============================================================
    def normalize_celltype(s):
        return re.sub(r"_+", "_", str(s).strip().replace(" ", "_"))

    def normalize_chr(s):
        s = str(s).strip()
        return s if s.lower().startswith("chr") else "chr" + s

    def to_dense(x):
        if sp.issparse(x):
            return np.asarray(x.toarray()).ravel()
        return np.asarray(x).ravel()

    def pairs_list_to_df(pairs: list) -> pd.DataFrame:
        if len(pairs) == 0:
            return pd.DataFrame()
        return pd.DataFrame(pairs)

    def infer_stripe_6cols(meta_df: pd.DataFrame) -> pd.DataFrame:
        """
        Try infer first 6 positional columns:
        chr,pos1,pos2,chr2,pos3,pos4
        """
        cols = {c.lower(): c for c in meta_df.columns}

        def pick(cands, fallback_idx):
            for k in cands:
                if k in cols:
                    return cols[k]
            if fallback_idx < meta_df.shape[1]:
                return meta_df.columns[fallback_idx]
            return None

        chr1_col = pick(["chr"], 0)
        pos1_col = pick(["pos1"], 1)
        pos2_col = pick(["pos2"], 2)
        chr2_col = pick(["chr2"], 3)
        pos3_col = pick(["pos3"], 4)
        pos4_col = pick(["pos4"], 5)

        need = [chr1_col, pos1_col, pos2_col, chr2_col, pos3_col, pos4_col]
        if any(x is None for x in need):
            raise ValueError(
                "Cannot infer 6 stripe position columns. "
                f"meta_df has {meta_df.shape[1]} cols: {list(meta_df.columns)}"
            )

        out = pd.DataFrame({
            "chr":  meta_df[chr1_col].map(normalize_chr),
            "pos1": pd.to_numeric(meta_df[pos1_col], errors="coerce"),
            "pos2": pd.to_numeric(meta_df[pos2_col], errors="coerce"),
            "chr2": meta_df[chr2_col].map(normalize_chr),
            "pos3": pd.to_numeric(meta_df[pos3_col], errors="coerce"),
            "pos4": pd.to_numeric(meta_df[pos4_col], errors="coerce"),
        })

        out = out.dropna(subset=["chr","pos1","pos2","chr2","pos3","pos4"]).copy()
        out["pos1"] = out["pos1"].astype(np.int64)
        out["pos2"] = out["pos2"].astype(np.int64)
        out["pos3"] = out["pos3"].astype(np.int64)
        out["pos4"] = out["pos4"].astype(np.int64)

        # ✅ ensure interval order for pos1/pos2 (but do NOT swap pos3/pos4)
        swap = out["pos1"] > out["pos2"]
        if swap.any():
            tmp = out.loc[swap, "pos1"].copy()
            out.loc[swap, "pos1"] = out.loc[swap, "pos2"]
            out.loc[swap, "pos2"] = tmp

        return out

    def tss_from_gene_pos(df):
        cols = {c.lower(): c for c in df.columns}
        gene_col = cols.get("gene", None) or ("Gene" if "Gene" in df.columns else None)
        chr_col = cols.get("seqname", None) or cols.get("seqnames", None) or cols.get("chr", None)
        if gene_col is None or chr_col is None:
            raise ValueError(f"Gene pos file columns unexpected: {list(df.columns)}")

        strand_col = cols.get("strand", None)
        start_col = cols.get("start", None)
        end_col = cols.get("end", None)

        out = df[[gene_col, chr_col, strand_col, start_col, end_col]].copy()
        out = out.rename(columns={gene_col: "gene", chr_col: "chr"})
        out["chr"] = out["chr"].map(normalize_chr)

        out["start"] = pd.to_numeric(out[start_col], errors="coerce")
        out["end"] = pd.to_numeric(out[end_col], errors="coerce")
        out["strand"] = out[strand_col].astype(str)
        out = out.dropna(subset=["gene","chr","start","end","strand"])

        out["tss"] = np.where(
            out["strand"].str.strip().eq("+"),
            out["start"].astype(np.int64),
            out["end"].astype(np.int64),
        ).astype(np.int64)

        return out[["gene","chr","tss"]].drop_duplicates("gene")

    def stripe_path_for_celltype(ct_norm: str) -> str:
        return stripe_score_path(args, ct_norm)

    def get_stripe_rows_fast(stripe_path: str) -> int:
        try:
            with open(stripe_path, "r") as f:
                _ = f.readline()
                n = 0
                for _ in f:
                    n += 1
            return n
        except Exception:
            return -1

    def split_groups_by_threshold_and_cap(stripe_vec: np.ndarray):
        s = np.asarray(stripe_vec, float)
        # The archive uses quicksort tie order, including at the bottom-group boundary.
        order = np.argsort(-s, kind='quicksort')
        s_sorted = s[order]
        n = int(s_sorted.size)
        if n == 0:
            return np.array([], int), np.array([], int), np.array([], int), order, 0, "empty"

        top_n = int(np.sum(s_sorted >= STRIPE_THRESH))
        rule_used = "threshold_ge2"

        if top_n < MIN_TOP_N:
            return np.array([], int), np.array([], int), np.array([], int), order, top_n, "fail_min_top_n"

        cap_n = int(np.floor(n * MAX_TOP_FRAC))
        cap_n = max(cap_n, MIN_TOP_N)

        if top_n > cap_n:
            top_n = cap_n
            rule_used = "cap_top30pct"

        if top_n * 2 > n:
            return np.array([], int), np.array([], int), np.array([], int), order, top_n, "fail_overlap_top_bottom"

        top_idx = order[:top_n]
        bot_idx = order[-top_n:]
        mid_idx = order[top_n:-top_n]
        return top_idx, mid_idx, bot_idx, order, top_n, rule_used

    def compute_fold_change(expr_vec: np.ndarray, top_idx: np.ndarray, bot_idx: np.ndarray):
        x = np.asarray(expr_vec, float)
        x_top = x[top_idx]
        x_bot = x[bot_idx]
        if x_top.size == 0 or x_bot.size == 0:
            return np.nan, np.nan, np.nan

        if USE_EXPM1_FOR_FC:
            x_top = np.expm1(x_top)
            x_bot = np.expm1(x_bot)

        mean_top = float(np.mean(x_top))
        mean_bot = float(np.mean(x_bot))
        fc = (mean_top + EPS) / (mean_bot + EPS)
        return fc, mean_top, mean_bot

    # ============================================================
    # Proximity rules (3 modes)
    # ============================================================
    def one_side_interval(pos1, pos2, pos3, pos4, window):
        """
        按你定义：
          - pos1 == pos3  -> (pos1, pos2+W)
          - pos2 == pos4  -> (pos1-W, pos2)
          - else fallback -> (pos1-W, pos2+W)
        """
        pos1 = int(pos1); pos2 = int(pos2); pos3 = int(pos3); pos4 = int(pos4)
        w = int(window)

        if pos1 == pos3:
            s, e = pos1, pos2 + w
        elif pos2 == pos4:
            s, e = pos1 - w, pos2
        else:
            s, e = pos1 - w, pos2 + w

        if s < 0:
            s = 0
        if e < s:
            s, e = e, s
        return s, e

    def compute_hit_mask_for_gene(sub_df: pd.DataFrame, tss_g: int, window: int, mode: str):
        """
        sub_df: stripe_pos6 subset of one chr
        Return:
          ok_mask (bool array), dist_bp (int array; distance proxy for reporting)
        """
        pos1 = sub_df["pos1"].to_numpy(np.int64)
        pos2 = sub_df["pos2"].to_numpy(np.int64)
        pos3 = sub_df["pos3"].to_numpy(np.int64)
        pos4 = sub_df["pos4"].to_numpy(np.int64)

        tss_g = int(tss_g)
        w = int(window)

        if mode == "both_ext":
            s = pos1 - w
            e = pos2 + w
            s = np.maximum(s, 0)
            ok = (tss_g >= s) & (tss_g <= e)
            # 用 d=min(|pos1-tss|,|pos2-tss|) 作为 dist_bp
            d = np.minimum(np.abs(pos1 - tss_g), np.abs(pos2 - tss_g)).astype(np.int64)
            return ok, d

        if mode == "anchor_only":
            s = pos1
            e = pos2
            ok = (tss_g >= s) & (tss_g <= e)
            # dist：如果在区间内，记 0；否则记到最近边界距离（只是备用，ok外不会用）
            d = np.zeros(pos1.shape[0], dtype=np.int64)
            return ok, d

        if mode == "one_side":
            ok = np.zeros(pos1.shape[0], dtype=bool)
            d = np.zeros(pos1.shape[0], dtype=np.int64)
            for i in range(pos1.shape[0]):
                ss, ee = one_side_interval(pos1[i], pos2[i], pos3[i], pos4[i], w)
                ok[i] = (tss_g >= ss) and (tss_g <= ee)
                # dist 仍用到 anchor 的 min distance 方便比较
                d[i] = int(min(abs(int(pos1[i]) - tss_g), abs(int(pos2[i]) - tss_g)))
            return ok, d

        raise ValueError(f"Unknown mode={mode}")

    # ============================================================
    # Step 2. Core: collect ALL valid pairs
    # ============================================================
    def collect_all_pairs_one_ct_one_window_one_mode(
        adata_ct: sc.AnnData,
        gene_tss: pd.DataFrame,
        ct_norm: str,
        stripe_path: str,
        window: int,
        mode: str,
    ):
        stripe_df = pd.read_csv(stripe_path, sep="\t", dtype=str)
        if stripe_df.shape[1] < 13:
            return pd.DataFrame(), {"status": "skip_bad_stripe_format", "n_all_pairs": 0}

        stripe_meta = stripe_df.iloc[:, :11].copy()
        if args.catalog_manifest is None:
            stripe_scores = stripe_df.iloc[:, 11:-1].apply(pd.to_numeric, errors="coerce")
        else:
            stripe_scores = stripe_df.loc[:, [c for c in stripe_df.columns if c in adata_ct.obs_names]].apply(pd.to_numeric, errors="raise")
        stripe_pos6 = infer_stripe_6cols(stripe_meta)
        if len(stripe_pos6)!=len(stripe_meta): raise ValueError("Invalid stripe coordinates; refusing shifted stripe_row indices")

        cell_barcodes = list(adata_ct.obs_names)
        cell_set = set(cell_barcodes)
        use_cols = [c for c in stripe_scores.columns if c in cell_set]
        if len(use_cols) == 0:
            return pd.DataFrame(), {"status": "skip_no_matching_barcodes", "n_all_pairs": 0}
        stripe_scores = stripe_scores[use_cols]

        # cache per-chr indices
        chr_to_subidx = {}
        for c in pd.unique(stripe_pos6["chr"].values):
            chr_to_subidx[c] = np.where(stripe_pos6["chr"].values == c)[0]

        genes = [g for g in adata_ct.var_names if g in gene_tss.index]
        if len(genes) == 0:
            return pd.DataFrame(), {"status": "skip_no_genes_with_tss", "n_all_pairs": 0}

        n_cells_total = int(adata_ct.n_obs)
        pairs = []

        for g in genes:
            chr_g = gene_tss.loc[g, "chr"]
            tss_g = int(gene_tss.loc[g, "tss"])

            sub_idx = chr_to_subidx.get(chr_g, None)
            if sub_idx is None or sub_idx.size == 0:
                continue

            sub_df = stripe_pos6.iloc[sub_idx].copy()

            ok, d = compute_hit_mask_for_gene(sub_df, tss_g=tss_g, window=window, mode=mode)
            if not np.any(ok):
                continue

            hit_sub = np.where(ok)[0]
            hit_rows = sub_idx[hit_sub]
            hit_dists = d[hit_sub]

            expr_vec = to_dense(adata_ct[:, g].X)

            for stripe_row, dist_bp in zip(hit_rows, hit_dists):
                stripe_row = int(stripe_row)
                dist_bp = int(dist_bp)

                stripe_vec = stripe_scores.iloc[stripe_row].reindex(cell_barcodes).to_numpy(dtype=float)
                if args.catalog_manifest is not None and not np.isfinite(stripe_vec).all():
                    raise ValueError("Missing/nonfinite score for RNA cell: " + ct_norm)
                if stripe_vec.size < (MIN_TOP_N * 2):
                    continue

                top_idx, mid_idx, bot_idx, order, top_n_raw, rule_used = split_groups_by_threshold_and_cap(stripe_vec)
                if rule_used.startswith("fail_") or top_idx.size == 0 or bot_idx.size == 0:
                    continue

                fc, mean_top, mean_bot = compute_fold_change(expr_vec, top_idx, bot_idx)
                if not np.isfinite(fc):
                    continue

                sp6 = stripe_pos6.iloc[stripe_row]

                pairs.append({
                    "celltype": ct_norm,
                    "mode": mode,                  
                    "window_bp": int(window),

                    "gene": g,
                    "chr": chr_g,
                    "tss": int(tss_g),

                    "stripe_row": stripe_row,
                    "dist_bp": int(dist_bp),

                    "stripe_chr":  str(sp6["chr"]),
                    "stripe_pos1": int(sp6["pos1"]),
                    "stripe_pos2": int(sp6["pos2"]),
                    "stripe_chr2": str(sp6["chr2"]),
                    "stripe_pos3": int(sp6["pos3"]),
                    "stripe_pos4": int(sp6["pos4"]),

                    "n_cells_total": n_cells_total,
                    "group_rule": rule_used,
                    "top_n_by_ge2_before_cap": int(top_n_raw),
                    "n_top": int(top_idx.size),
                    "n_mid": int(mid_idx.size),
                    "n_bottom": int(bot_idx.size),

                    "expr_mean_top": float(mean_top),
                    "expr_mean_bottom": float(mean_bot),
                    "fold_change_top_over_bottom": float(fc),
                })

        pair_df = pairs_list_to_df(pairs)
        if pair_df.empty:
            return pair_df, {"status": "ok_no_pairs", "n_all_pairs": 0}

        return pair_df, {"status": "ok", "n_all_pairs": int(pair_df.shape[0])}

    # ============================================================
    # Step 3. Split by FC quantiles (Top25% / Bottom25%)
    # ============================================================
    def split_top_bottom_by_quantile(pair_df: pd.DataFrame, top_q: float = 0.75, bot_q: float = 0.25):
        if pair_df.empty:
            return pd.DataFrame(), pd.DataFrame(), {"q25": np.nan, "q75": np.nan}

        fc = pd.to_numeric(pair_df["fold_change_top_over_bottom"], errors="coerce")
        fc = fc[np.isfinite(fc)]
        if fc.empty:
            return pd.DataFrame(), pd.DataFrame(), {"q25": np.nan, "q75": np.nan}

        q75 = float(fc.quantile(top_q))
        q25 = float(fc.quantile(bot_q))

        top_df = pair_df[pair_df["fold_change_top_over_bottom"] >= q75].copy()
        bot_df = pair_df[pair_df["fold_change_top_over_bottom"] <= q25].copy()

        info = {"q25": q25, "q75": q75, "n_top25": int(top_df.shape[0]), "n_bottom25": int(bot_df.shape[0])}
        return top_df, bot_df, info

    # ============================================================
    # Step 4. Main
    # ============================================================
    print("Step 4.1 Load 10x matrix ...")
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        X = scipy.io.mmread(os.path.join(TENX_DIR, "matrix.mtx")).tocsr()
    genes = pd.read_csv(os.path.join(TENX_DIR, "genes.tsv"), sep="\t", header=None, dtype=str)
    barcodes = pd.read_csv(os.path.join(TENX_DIR, "barcodes.tsv"), header=None, dtype=str)[0].tolist()
    gene_names = genes.iloc[:, 1].astype(str).tolist() if genes.shape[1] >= 2 else genes.iloc[:, 0].astype(str).tolist()

    adata_all = sc.AnnData(X.T)
    adata_all.var_names = pd.Index(gene_names, dtype=str)
    adata_all.obs_names = pd.Index(barcodes, dtype=str)

    print("Step 4.2 Attach metadata celltype ...")
    meta = pd.read_csv(META_PATH, sep="\t", dtype=str)
    if "Cellname" not in meta.columns:
        raise ValueError("META missing Cellname")

    ct_col = None
    for k in ["Cell type", "cell type", "celltype", "Celltype", "cell_type"]:
        if k in meta.columns:
            ct_col = k
            break
    if ct_col is None:
        raise ValueError(f"META missing cell type column. Columns={list(meta.columns)}")

    meta["celltype"] = meta[ct_col].map(normalize_celltype)
    meta = meta.set_index("Cellname")
    adata_all.obs["celltype"] = meta.reindex(adata_all.obs_names)["celltype"]
    adata_all = adata_all[~adata_all.obs["celltype"].isna()].copy()
    adata_all.obs["celltype"] = adata_all.obs["celltype"].astype("category")

    print("Step 4.3 Preprocess ALL cells (filter genes, normalize_total, log1p) ...")
    sc.pp.filter_genes(adata_all, min_cells=int(0.1 * adata_all.n_obs))
    sc.pp.normalize_total(adata_all, target_sum=1e4)
    sc.pp.log1p(adata_all)

    print("Step 4.4 Load gene TSS ...")
    gpos = pd.read_csv(GENE_POS_PATH, dtype=str)
    gene_tss = tss_from_gene_pos(gpos).set_index("gene")

    if args.catalog_manifest is None:
        celltypes_all = list(adata_all.obs["celltype"].cat.categories)
    else:
        manifest = pd.read_csv(args.catalog_manifest, sep="\t")
        names = manifest["celltype"].map(normalize_celltype)
        if names.duplicated().any():
            raise ValueError("Duplicate manifest types")
        args.score_files = {
            name: str((args.catalog_manifest.parent / path).resolve())
            for name, path in zip(names, manifest["score_file"])
        }
        celltypes_all = list(args.score_files)
    print(f"Total celltypes: {len(celltypes_all)}")

    runlog_rows_all = []

    for mode in PROX_MODES:
        for window in WINDOW_LIST:
            print("\n" + "=" * 100)
            print(f"[MODE={mode}] [WINDOW={window}]")
            print("=" * 100)

            out_dir_w = os.path.join(OUT_BASE, mode, str(window))
            os.makedirs(out_dir_w, exist_ok=True)

            window_runlog_rows = []

            for ct in celltypes_all:
                ct_norm = normalize_celltype(ct)
                adata_ct = adata_all[adata_all.obs["celltype"] == ct].copy()
                n_cells = int(adata_ct.n_obs)

                # outputs
                out_top = os.path.join(out_dir_w, f"gene_stripe_pairs.TOP25.{ct_norm}.tsv")
                out_bot = os.path.join(out_dir_w, f"background_pairs.BOTTOM25.{ct_norm}.tsv")
                out_all = os.path.join(out_dir_w, f"ALL_valid_pairs.{ct_norm}.tsv")

                if n_cells < MIN_CELLS_PER_CT:
                    window_runlog_rows.append({
                        "mode": mode, "window_bp": int(window), "celltype": ct_norm,
                        "n_cells": n_cells, "stripe_rows": np.nan,
                        "status": "skip_too_few_cells",
                        "n_all_pairs": 0, "n_top25": 0, "n_bottom25": 0,
                        "q25": np.nan, "q75": np.nan
                    })
                    continue

                stripe_path = stripe_path_for_celltype(ct_norm)
                print(f"[6f input] {ct_norm}: {stripe_path}", flush=True)
                if not os.path.exists(stripe_path):
                    window_runlog_rows.append({
                        "mode": mode, "window_bp": int(window), "celltype": ct_norm,
                        "n_cells": n_cells, "stripe_rows": np.nan,
                        "status": "skip_no_stripe_file",
                        "n_all_pairs": 0, "n_top25": 0, "n_bottom25": 0,
                        "q25": np.nan, "q75": np.nan
                    })
                    continue

                stripe_rows = get_stripe_rows_fast(stripe_path)
                if stripe_rows < MIN_STRIPES_ROWS:
                    window_runlog_rows.append({
                        "mode": mode, "window_bp": int(window), "celltype": ct_norm,
                        "n_cells": n_cells, "stripe_rows": int(stripe_rows),
                        "status": "skip_too_few_stripes",
                        "n_all_pairs": 0, "n_top25": 0, "n_bottom25": 0,
                        "q25": np.nan, "q75": np.nan
                    })
                    continue

                # ---- Step A: collect ALL valid pairs under (mode, window) ----
                all_pairs_df, infoA = collect_all_pairs_one_ct_one_window_one_mode(
                    adata_ct=adata_ct,
                    gene_tss=gene_tss,
                    ct_norm=ct_norm,
                    stripe_path=stripe_path,
                    window=window,
                    mode=mode,
                )
                status = infoA.get("status", "unknown")

                if all_pairs_df.empty:
                    window_runlog_rows.append({
                        "mode": mode, "window_bp": int(window), "celltype": ct_norm,
                        "n_cells": n_cells, "stripe_rows": int(stripe_rows),
                        "status": "ok_no_pairs",
                        "n_all_pairs": 0, "n_top25": 0, "n_bottom25": 0,
                        "q25": np.nan, "q75": np.nan
                    })
                    continue

                all_pairs_df.to_csv(out_all, sep="\t", index=False)

                # ---- Step B: split by FC quantiles ----
                top25_df, bottom25_df, infoB = split_top_bottom_by_quantile(
                    all_pairs_df, top_q=TOP_Q, bot_q=BOT_Q
                )

                # ---- Step C: write outputs ----
                top25_df.to_csv(out_top, sep="\t", index=False)
                bottom25_df.to_csv(out_bot, sep="\t", index=False)

                window_runlog_rows.append({
                    "mode": mode, "window_bp": int(window), "celltype": ct_norm,
                    "n_cells": n_cells, "stripe_rows": int(stripe_rows),
                    "status": "ok",
                    "n_all_pairs": int(all_pairs_df.shape[0]),
                    "n_top25": int(top25_df.shape[0]),
                    "n_bottom25": int(bottom25_df.shape[0]),
                    "q25": infoB.get("q25", np.nan),
                    "q75": infoB.get("q75", np.nan),
                    "out_all": out_all,
                    "out_top25": out_top,
                    "out_bottom25": out_bot
                })

                print(
                    f"[{mode} | {window} | {ct_norm}] "
                    f"all={all_pairs_df.shape[0]} top25={top25_df.shape[0]} bot25={bottom25_df.shape[0]} "
                    f"q25={infoB.get('q25'):.3f} q75={infoB.get('q75'):.3f}"
                )

            # save per-(mode,window) runlog
            runlog_df_w = pd.DataFrame(window_runlog_rows)
            runlog_path_w = os.path.join(out_dir_w, f"RUNLOG.fcTop25Bottom25.mode_{mode}.window_{window}.tsv")
            runlog_df_w.to_csv(runlog_path_w, sep="\t", index=False)
            print("Saved window runlog:", runlog_path_w)

            runlog_rows_all.extend(window_runlog_rows)

    # save ALL runlog
    runlog_df_all = pd.DataFrame(runlog_rows_all)
    runlog_path_all = os.path.join(OUT_BASE, "RUNLOG.ALL_modes_windows_all_celltypes.fcTop25Bottom25.tsv")
    runlog_df_all.to_csv(runlog_path_all, sep="\t", index=False)
    print("Saved ALL runlog:", runlog_path_all)

    # ============================================================
    # Step 5. SUMMARY (wide): by celltype, includes mode + window
    # ============================================================
    SUMMARY_WIDE = os.path.join(OUT_BASE, "SUMMARY.by_celltype.wide.fcTop25Bottom25.tsv")

    kept = runlog_df_all.copy()
    kept["stripe_rows_num"] = pd.to_numeric(kept["stripe_rows"], errors="coerce")
    kept = kept[kept["stripe_rows_num"] >= MIN_STRIPES_ROWS].copy()

    metrics = ["n_cells", "stripe_rows", "n_all_pairs", "n_top25", "n_bottom25"]

    wide_parts = []
    for metric in metrics:
        pv = kept.pivot_table(
            index="celltype",
            columns=["mode", "window_bp"],
            values=metric,
            aggfunc="first"
        )
        pv.columns = [f"{metric}_{mode}_{int(w)}" for (mode, w) in pv.columns]
        wide_parts.append(pv)

    summary_wide = pd.concat(wide_parts, axis=1).reset_index()

    # ensure all columns exist
    for mode in PROX_MODES:
        for w in WINDOW_LIST:
            for metric in metrics:
                col = f"{metric}_{mode}_{int(w)}"
                if col not in summary_wide.columns:
                    summary_wide[col] = np.nan

    # column order: metric -> mode -> window
    fixed_cols = ["celltype"]
    other_cols = []
    for metric in metrics:
        for mode in PROX_MODES:
            for w in sorted(WINDOW_LIST):
                other_cols.append(f"{metric}_{mode}_{int(w)}")
    summary_wide = summary_wide[fixed_cols + other_cols]

    summary_wide = summary_wide.sort_values("celltype")
    summary_wide.to_csv(SUMMARY_WIDE, sep="\t", index=False)

    print("Saved SUMMARY WIDE:", SUMMARY_WIDE)
    print("\nPreview SUMMARY WIDE:")
    print(summary_wide.head(30))
    print("\nDONE.")

def verify_author_pairs(output, reference_dir):
    """Compare the freshly generated 50 kb one-side tables with the archive."""
    import pandas as pd

    run_dir = output / 'one_side' / '50000'
    runlog = pd.read_csv(run_dir / 'RUNLOG.fcTop25Bottom25.mode_one_side.window_50000.tsv', sep='\t')
    actual_types = set(runlog.loc[runlog['n_all_pairs'] > 0, 'celltype'])
    expected_types = {p.name.removeprefix('ALL_valid_pairs.').removesuffix('.tsv')
                      for p in reference_dir.glob('ALL_valid_pairs.*.tsv')}
    if not expected_types:
        raise FileNotFoundError(f'No archived candidate tables in {reference_dir}')
    failures = []
    if actual_types != expected_types:
        failures.append(f'Cell types differ: only recomputed={sorted(actual_types - expected_types)}, '
                        f'only archived={sorted(expected_types - actual_types)}')
    expression_columns = ['expr_mean_top', 'expr_mean_bottom', 'fold_change_top_over_bottom']
    for ct in sorted(actual_types & expected_types):
        for prefix in ('ALL_valid_pairs', 'gene_stripe_pairs.TOP25', 'background_pairs.BOTTOM25'):
            name = f'{prefix}.{ct}.tsv'
            computed = pd.read_csv(run_dir / name, sep='\t')
            archived = pd.read_csv(reference_dir / name, sep='\t')
            keys = ['gene', 'stripe_row']
            computed = computed.sort_values(keys).reset_index(drop=True)
            archived = archived.sort_values(keys).reset_index(drop=True)
            try:
                pd.testing.assert_frame_equal(computed.drop(columns=expression_columns),
                                              archived.drop(columns=expression_columns),
                                              check_exact=True)
                pd.testing.assert_frame_equal(computed[expression_columns],
                                              archived[expression_columns],
                                              check_exact=False, rtol=1e-6, atol=1e-10)
            except AssertionError as exc:
                failures.append(f'{name}: {str(exc).splitlines()[0]} '
                                f'(recomputed={len(computed)}, archived={len(archived)})')
    if failures:
        raise ValueError('6f archive comparison failed:\n' + '\n'.join(failures))
    print(f'[VERIFY] Matched all three pair tables for {len(expected_types)} cell types', flush=True)


def run(args, output):
    output.mkdir(parents=True, exist_ok=True)
    args.input_dir = output
    recompute_pairs(args, output)
    if args.reference_pairs is not None:
        if args.window != 50000:
            raise ValueError('Stored author verification uses the 50 kb window')
        verify_author_pairs(output, args.reference_pairs)
    author_upset(args, output)
