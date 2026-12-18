#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 4. EBF1 stripe scores and retention across six segments."""
from pathlib import Path
import argparse, json, sys, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap

LABELS = ['R6', 'R5', 'R4', 'R3', 'R2', 'R1']


plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'],
    'font.size': 8, 'axes.labelsize': 8,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.titlesize': 8,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
    'axes.linewidth': 0.6, 'lines.linewidth': 0.8, 'savefig.dpi': 400,
})
COLORS = ['#8F70AD', '#607BBA', '#4F9AB5', '#5BB6B1', '#98B977', '#DBB65E']


def letter(ax, label):
    ax.annotate(label, (0, 1), xycoords='axes fraction', xytext=(-16, 9), textcoords='offset points',
                ha='left', va='bottom', fontweight='bold', fontsize=11)
    ax.set_gid(label)


def clean(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.tick_params(length=2.5, width=.6, pad=2)


def track_values(name, tracks, chromosome, lower, upper):
    df = pd.read_csv(tracks / f'{name}.bedGraph', sep='\t', header=None, names=['chr', 'start', 'end', 'value'])
    # Average each track over 1 kb for display.
    width = upper - lower
    values = np.zeros(width, dtype=np.float32)
    for row in df.loc[df['chr'] == chromosome].itertuples(index=False):
        a, b = max(0, row.start - lower), min(width, row.end - lower)
        if a < b:
            values[a:b] = row.value
    return values.reshape(-1, 1000).mean(axis=1)

# Counting order is distal to proximal (R1–R6). Plots reverse it.
CONDITIONS = ['0_20per', '20_40per', '40_50per', '50_60per', '60_70per', '70_80per']
FRACTIONS = (0., .2, .4, .5, .6, .7, .8)


def author_segment_bounds():
    """Return inclusive bp intervals from the distal end toward the anchor."""
    import math
    length = P4 - P3 + 1
    return [(P3 + math.floor(length * q1), P4 - math.floor(length * (1. - q2)))
            for q1, q2 in zip(FRACTIONS[:-1], FRACTIONS[1:])]


def recompute_scores_groups(contact_path, output, flank_width, cell_map, group_map):
    """Count contacts, cluster the six scores and apply the EBF1 group map."""
    from sklearn.preprocessing import StandardScaler
    from scipy.cluster.hierarchy import linkage, fcluster
    data = np.load(contact_path, allow_pickle=False)
    pairs, indptr, cells = data['local_contacts'], data['cell_indptr'], data['cells'].astype(str)
    if len(set(cells)) != len(cells) or len(indptr) != len(cells) + 1:
        raise ValueError('Invalid cell/contact cache')
    if cell_map is None:
        author_cells = cells.tolist()
    else:
        mapping = pd.read_csv(cell_map, sep='\t', dtype=str)
        if mapping['cache_cell'].duplicated().any():
            raise ValueError('Duplicate cache_cell in cell map')
        name_by_cell = mapping.set_index('cache_cell')['cell']
        author_cells = name_by_cell.loc[cells].tolist()
    if len(set(author_cells)) != len(author_cells):
        raise ValueError('Non-unique author cell names')
    if flank_width is None:
        flank_width = P2 - P1 + 1
    if flank_width <= 0:
        raise ValueError('Invalid flank width')
    bounds = author_segment_bounds()
    main = np.zeros((len(cells), 6), dtype=int)
    flank = np.zeros_like(main)
    for i in range(len(cells)):
        coordinates = pairs[indptr[i]:indptr[i + 1]].astype(np.int64)
        a, b = coordinates.T
        # Cis mates are ordered. The higher coordinate falls in the anchor or a flank.
        on_anchor = (b >= P1) & (b <= P2)
        on_flank = ((b >= P1 - flank_width) & (b < P1)) | ((b > P2) & (b <= P2 + flank_width))
        for j, (lo, hi) in enumerate(bounds):
            inside = (a >= lo) & (a <= hi)
            main[i, j] = np.count_nonzero(inside & on_anchor)
            flank[i, j] = np.count_nonzero(inside & on_flank)

    # Both flanks have the same width as the anchor by default. Average their counts.
    merged = pd.DataFrame((main + 1) / (flank / 2 + 1), index=author_cells, columns=CONDITIONS).sort_index()

    # Keep cell IDs in the same order as the score matrix.
    for name, values in [('main_counts', main), ('both_flank_counts', flank)]:
        pd.DataFrame(values, index=author_cells, columns=CONDITIONS).sort_index().to_csv(output / (name + '.tsv'), sep='\t')
    pd.DataFrame({'condition': CONDITIONS, 'start_inclusive': [b[0] for b in bounds],
                  'end_inclusive': [b[1] for b in bounds]}).to_csv(output / 'segment_boundaries.tsv', sep='\t', index=False)

    # Standardize each segment across cells before Ward clustering.
    standardized = StandardScaler().fit_transform(merged)
    tree = linkage(standardized, method='ward', metric='euclidean')
    raw = fcluster(tree, t=13, criterion='maxclust')
    # Renumber the observed labels in ascending order (0–12) before the lookup.
    labels = pd.Series(raw, index=merged.index).map({v: i for i, v in enumerate(sorted(set(raw)))})
    if labels.nunique() != 13:
        raise ValueError(f'Expected 13 author clusters, got {labels.nunique()}')

    # EBF1 default: hclust_labels.tsv and cell_to_group.tsv joined by cell ID.
    # The README lists the archived counts. Keys are zero-based Ward cluster IDs.
    # G1: 1,2    G2: 0,10    G3: 11,12    G4: 3,8    G5: 4,5    G6: 6,7    G7: 9
    # Apply the configured ward_to_group lookup before sorting for the heatmap.
    manual_map = group_map
    if labels.isna().any() or not set(labels).issubset(manual_map):
        raise ValueError('Incomplete author cluster mapping')
    groups = labels.map(manual_map).to_numpy(int)
    pd.DataFrame({'cell': merged.index, 'cluster': labels, 'group': groups}).to_csv(output / 'hclust_labels.tsv', sep='\t', index=False)
    merged.groupby(labels).mean().to_csv(output / 'cluster_raw_score_centers.tsv', sep='\t')
    np.savetxt(output / 'ward_linkage.tsv', tree, delimiter='\t')
    audit = {
        'input': str(contact_path),
        'raw_records': len(pairs),
        'cells': len(cells),
        'flank_width_bp': flank_width,
        'fractions': list(FRACTIONS),
        'score': '(main+1)/(both_flanks/2+1)',
        'source': 'author score-cells six q1/q2 intervals; saved Ward13 labels and 13-to-7 group map',
        'manual_group_map': manual_map,
        'reads_author_scores': False,
        'cell_name_source': str(cell_map) if cell_map else 'NPZ cells',
        'cache_mate_order': 'ascending cis genomic position',
    }
    (output / 'upstream_audit.json').write_text(json.dumps(audit, indent=2))
    frame = pd.DataFrame({'group': groups, 'mean': merged.mean(axis=1).to_numpy(), 'position': np.arange(len(merged))})
    order = frame.sort_values(['group', 'mean'], ascending=[True, False]).position.to_numpy()
    return merged, merged.to_numpy()[:, ::-1], groups, order


def run(cfg, out):
    global P1, P2, P3, P4
    P1, P2, P3, P4 = cfg['stripe']
    chromosome, locus = cfg['chromosome'], cfg['locus_name']
    lower, upper = cfg['display_bp']
    if not (0 <= lower <= P3 <= P1 <= P2 <= P4 <= upper):
        raise ValueError('Use the Figure 4 leftward stripe geometry and a display window that contains it')
    if upper <= lower or (upper - lower) % 1000:
        raise ValueError('Figure 4 display width must be a positive multiple of 1 kb')
    x0, x1 = lower / 1e6, upper / 1e6
    step = x1 - x0
    group_map = {int(k): v for k, v in cfg['ward_to_group'].items()}
    if set(group_map) != set(range(13)) or set(group_map.values()) != set(range(1, 8)):
        raise ValueError('ward_to_group must map labels 0–12 onto all groups 1–7')
    flank = cfg.get('flank_width') or P2 - P1 + 1
    if flank <= 0:
        raise ValueError('Invalid flank width')
    out.mkdir(parents=True, exist_ok=True)
    merged, scores, groups, order = recompute_scores_groups(
        cfg['contacts_npz'], out, flank, cfg.get('cell_map'), group_map)
    with np.load(cfg['matrix_npz'], allow_pickle=False) as pooled:
        data = {'matrix': pooled['matrix']}
    if not np.isfinite(scores).all() or (scores <= 0).any():
        raise ValueError('Invalid display scores')
    log_scores = np.log2(np.maximum(scores, 1e-6))
    retained = scores >= 1.5
    n = len(scores)
    geo = {}
    merged.to_csv(out / 'recomputed_raw_scores.tsv', sep='\t')
    pd.DataFrame({'cell': merged.index, 'group': groups}).to_csv(out / 'cell_to_group.tsv', sep='\t', index=False)
    fig = plt.figure(figsize=(7.2, 7.4), facecolor='white')
    fig.text(.075, .972, f'Figure 4a–f | {locus} stripe heterogeneity', fontsize=11, fontweight='bold')
    fig.text(.075, .947, f'Recomputed raw-pair scores / standardized Ward13 →7 · {n} cells', fontsize=8, color='#555555')

    # 4a. Pooled ICE map and 4DN tracks
    a = fig.add_axes([.095, .60, .29, .29 * 7.2 / 7.4])
    letter(a, 'a')
    red = LinearSegmentedColormap.from_list('contact_red', ['#FFFFFF', '#FF2020'])
    im = a.imshow(data['matrix'], cmap=red, vmin=0, vmax=.01, extent=[x0, x1, x1, x0], interpolation='nearest')
    a.add_patch(Rectangle(((P1 - 1) / 1e6, (P3 - 1) / 1e6), (P2 - P1 + 1) / 1e6, (P4 - P3 + 1) / 1e6, fill=False, lw=1, color='black'))
    # Use the same bp endpoints for the horizontal lines and the contact counts.
    segment_bounds = author_segment_bounds()
    boundaries = [segment_bounds[0][0] - 1] + [hi for _, hi in segment_bounds]
    for boundary in boundaries:
        a.plot([(P1 - 1) / 1e6, P2 / 1e6], [boundary / 1e6] * 2, color='#0071B3', lw=.65)
    for k, (lo, hi) in enumerate(zip(boundaries[:-1], boundaries[1:]), 1):
        a.text(P2 / 1e6 + .012, (lo + hi) / 2e6, f'R{k}', color='#00619A', fontsize=7, va='center')
    a.set_xticks(np.linspace(x0, x1, 3))
    a.set_yticks(np.linspace(x0, x1, 3))
    a.ticklabel_format(useOffset=False, style='plain')
    a.set_xlabel(f'{chromosome} position (Mb)')
    a.set_ylabel(f'{chromosome} position (Mb)')
    a.set_title(f'{locus} locus · {(upper-lower)/data["matrix"].shape[0]/1000:g} kb · pooled ICE', pad=14)
    a.annotate('', xy=(x0 + step / 6, x0 - step / 24), xytext=(x1 - step / 6, x0 - step / 24), arrowprops={'arrowstyle': '-|>', 'color': '#777777', 'lw': 2}, annotation_clip=False)
    cbax = fig.add_axes([.095, .532, .105, .010])
    cb = fig.colorbar(im, cax=cbax, orientation='horizontal', ticks=[0, .01])
    cb.ax.set_xticklabels(['0', '0.010'])
    cb.ax.tick_params(length=2, pad=2)
    cb.set_label('ICE contact intensity', fontsize=7, labelpad=2)
    enh = fig.add_axes([.402, .60, .028, .29 * 7.2 / 7.4])
    enh.set_ylim(x1, x0)
    enh.set_xlim(0, 1)
    enh.axis('off')
    for y in geo.get('enhancer_centers_approx_bp', []):
        enh.plot([.2, .8], [y / 1e6] * 2, color='#948B54', lw=1.5)
    enhancer_label = 'Enh. NA'
    enh.text(.5, -.025, enhancer_label, transform=enh.transAxes, rotation=90, rotation_mode='anchor', ha='right', va='center', fontsize=7)
    track_axes = []
    for j, (name, col) in enumerate([('H3K27ac', '#ED664E'), ('CTCF', '#51B9D0'), ('RAD21', '#00A98C')]):
        ax = fig.add_axes([.44 + j * .045, .60, .033, .29 * 7.2 / 7.4])
        track_axes.append(ax)
        vals = track_values(name, cfg['track_dir'], chromosome, lower, upper)
        ax.plot(vals, x0 + (np.arange(len(vals)) + .5) * .001, color=col, lw=.65)
        ax.set_ylim(x1, x0)
        ax.set_xlim(0, max(1, float(vals.max()) * 1.05))
        ax.set_yticks([])
        ax.set_xticks([round(float(vals.max()), 1)])
        ax.xaxis.tick_top()
        ax.tick_params(labelsize=7, pad=1, length=2)
        ax.text(.5, -.025, name, transform=ax.transAxes, rotation=90, rotation_mode='anchor', ha='right', va='center', fontsize=7)
        ax.spines[['left', 'right', 'bottom']].set_visible(False)

    # 4b. Score distributions, R6 to R1
    b = fig.add_axes([.635, .765, .32, .117])
    letter(b, 'b')
    clean(b)
    viol = b.violinplot(log_scores, positions=np.arange(6), widths=.75, showextrema=False)
    for body, color in zip(viol['bodies'], COLORS):
        body.set_facecolor(color)
        body.set_edgecolor('#333333')
        body.set_alpha(.65)
        body.set_linewidth(.5)
    b.boxplot(log_scores, positions=np.arange(6), widths=.16, showfliers=False, patch_artist=True,
              boxprops={'facecolor': 'white', 'linewidth': .5}, medianprops={'color': 'black', 'linewidth': .8},
              whiskerprops={'linewidth': .5}, capprops={'linewidth': .5})
    b.axhline(np.log2(1.5), color='#555555', ls='--', lw=.8)
    b.set_xticks(range(6), LABELS, rotation=35, ha='right', rotation_mode='anchor')
    b.set_ylabel('Stripe score (log2)')
    b.set_title('Six tiled stripe scores', pad=8)
    b.set_ylim(min(-3.5, float(log_scores.min()) - .2), max(4, float(log_scores.max()) + .2))

    # 4c. Fraction of cells with a raw score of at least 1.5
    c = fig.add_axes([.635, .59, .32, .09])
    letter(c, 'c')
    clean(c)
    fraction = retained.mean(axis=0)
    c.plot(range(6), fraction, color='#555555', lw=.8)
    c.scatter(range(6), fraction, c=COLORS, s=17, edgecolors='#333333', linewidth=.6, zorder=3)
    c.set_ylim(0, .6)
    c.set_yticks([0, .3, .6], ['0', '30', '60'])
    c.set_ylabel('Retained cells (%)')
    c.set_xticks(range(6), LABELS, rotation=35, ha='right', rotation_mode='anchor')
    c.set_title('Retention: stripe score ≥ 1.5', pad=8)

    # 4d. Number of retained segments per cell
    d = fig.add_axes([.095, .16, .22, .29])
    letter(d, 'd')
    clean(d)
    counts = np.bincount(retained.sum(axis=1), minlength=7)
    bars = d.bar(range(7), counts, color='#9CC6D8', edgecolor='#333333', linewidth=.6)
    for bar, count in zip(bars, counts):
        d.text(bar.get_x() + bar.get_width() / 2, count + 4, str(count), ha='center', va='bottom', fontsize=7)
    d.set_ylim(0, counts.max() * 1.18)
    d.set_xticks(range(7))
    d.set_xlabel('No. of retained subregions')
    d.set_ylabel('Number of cells')
    d.set_title('Retention per cell', pad=8)

    # 4e. Group cells by standardized scores and display log2 scores.
    e = fig.add_axes([.435, .16, .22, .29])
    letter(e, 'e')
    heat = e.imshow(log_scores[order], cmap='bwr', vmin=-2, vmax=2, aspect='auto', interpolation='nearest', rasterized=True)
    e.set_xticks(range(6), LABELS, rotation=45, ha='right', rotation_mode='anchor')
    e.set_yticks([])
    e.tick_params(length=2, pad=2)
    e.set_ylabel(f'Cells (n = {n})')
    e.set_title('Standardized Ward13 → 7 author groups', pad=8)
    cursor = 0
    label_rows = []
    for g in range(1, 8):
        k = int((groups == g).sum())
        if cursor:
            e.axhline(cursor - .5, color='#444444', lw=.6)
        label_rows.append((g, k, 1 - (cursor + k / 2) / n))
        cursor += k
    positions = np.array([x[2] for x in label_rows])
    gap = 9 / (.29 * 7.4 * 72)
    for j in range(1, 7):
        positions[j] = min(positions[j], positions[j - 1] - gap)
    if positions[-1] < .025:
        positions += .025 - positions[-1]
    for (g, k, actual), target in zip(label_rows, positions):
        e.plot([1, 1.035], [actual, target], transform=e.transAxes, color='#555555', lw=.45, clip_on=False)
        e.text(1.05, target, f'{g} ({k})', transform=e.transAxes, va='center', ha='left', fontsize=7)
    ecb = fig.add_axes([.46, .075, .17, .012])
    ebar = fig.colorbar(heat, cax=ecb, orientation='horizontal', ticks=[-2, 0, 2], extend='both')
    ebar.set_label('Stripe score (log2)', fontsize=7, labelpad=2)
    ebar.ax.tick_params(pad=2, length=2)

    # 4f. Segment retention within each group
    f_axes = []
    f_colors = COLORS + ['#888888']
    height = (.29 - .010 * 6) / 7
    for gi in range(7):
        y = .16 + (6 - gi) * (height + .010)
        ax = fig.add_axes([.805, y, .15, height])
        f_axes.append(ax)
        clean(ax)
        vals = retained[groups == gi + 1].mean(axis=0)
        ax.plot(range(6), vals, 'o-', color=f_colors[gi], ms=2, mec='#333333', mew=.4, lw=.7)
        ax.set_ylim(-.08, 1.08)
        ax.set_yticks([0, 1])
        ax.tick_params(labelsize=7, length=1.5, pad=1)
        ax.set_xticks(range(6))
        ax.set_xticklabels(LABELS if gi == 6 else [''] * 6, rotation=55, ha='right', rotation_mode='anchor')
        ax.text(1.03, .55, str(gi + 1), transform=ax.transAxes, ha='left', va='center', fontsize=7)
    letter(f_axes[0], 'f')
    f_axes[0].set_title('Group retention', pad=8)
    fig.text(.765, .305, 'Fraction of cells retaining subregion', rotation=90, rotation_mode='anchor', ha='center', va='center', fontsize=8)
    fig.text(.095, .024, f'Author fractions: 0–20–40–50–60–70–80%; exact bp cuts; {flank/1000:g} kb flanks. Recomputed scores; saved 13-cluster to 7-group mapping.', fontsize=6, color='#555555')
    fig.text(.095, .009, 'Contact background: user pooled ICE; ChIP: public 4DN substitutes. Author full contact matrix inaccessible.', fontsize=6, color='#555555')
    fig.canvas.draw()
    # Check the seven axes in 4f separately from the main panels.
    from panels.audit_panel_alignment import require_matplotlib_panel_alignment
    require_matplotlib_panel_alignment(fig, axes=[a, b, c, d, e], panel_ids=['a', 'b', 'c', 'd', 'e'],
        row_groups=[['d', 'e']], column_groups=[['b', 'c']], require_panel_labels=True,
        json_out=out / 'figure4af.alignment.json', overlay_svg=out / 'figure4af.alignment.svg', strict=True)
    require_matplotlib_panel_alignment(fig, axes=f_axes, panel_ids=[f'f{i+1}' for i in range(7)],
        row_groups=[], column_groups=[[f'f{i+1}' for i in range(7)]], require_panel_labels=False,
        json_out=out / 'figure4f.alignment.json', overlay_svg=out / 'figure4f.alignment.svg', strict=True)
    fig.savefig(out / 'figure4af.pdf', dpi=600)
    fig.savefig(out / 'figure4af.svg', dpi=600)
    fig.savefig(out / 'figure4af.png', dpi=600)
    fig.savefig(out / 'figure4af.preview.png', dpi=300)
    plt.close(fig)
    print('Saved', out / 'figure4af.pdf', flush=True)
