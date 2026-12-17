"""Create synthetic inputs to exercise all reproduction commands."""
import json
from pathlib import Path


def generate(directory: Path) -> Path:
    import numpy as np
    import pandas as pd
    from scipy.io import mmwrite
    from scipy.sparse import coo_matrix

    directory.mkdir(parents=True, exist_ok=True)
    for child in ("tracks", "stripe_scores", "contacts", "rna_10x"):
        (directory / child).mkdir(exist_ok=True)
    rng = np.random.default_rng(42)
    cells = [f"demo{i:03}" for i in range(96)]
    types = ["early neurons"] * 48 + ["blood"] * 48
    genes = ["Otx2", *[f"DemoGene{i:03}" for i in range(1, 150)]]
    pd.DataFrame({
        "Cellname": cells, "Cell type": types,
        "Stage": np.resize(["E70", "E75", "E80", "E85", "E95", "EX05", "EX15"], len(cells)),
        "Cellcycle phase": np.resize(["G0", "G1", "Early-S", "Mid-S", "Late-S", "G2", "M"], len(cells)),
    }).to_csv(directory / "metadata.tsv", sep="\t", index=False)
    counts = rng.poisson(0.7, size=(len(genes), len(cells)))
    counts[:55, :48] += rng.poisson(4, size=(55, 48))
    counts[55:115, 48:] += rng.poisson(4, size=(60, 48))
    mmwrite(directory / "rna_10x/matrix.mtx", coo_matrix(counts))
    (directory / "rna_10x/genes.tsv").write_text(
        "".join(f"demo_gene{i}\t{g}\n" for i, g in enumerate(genes)), encoding="utf-8")
    (directory / "rna_10x/barcodes.tsv").write_text("\n".join(cells) + "\n", encoding="utf-8")
    positions = pd.DataFrame({"gene": genes, "chr": "chr14", "strand": "+",
                              "start": 48_660_001 + np.arange(len(genes))*900})
    positions["end"] = positions["start"] + 400
    positions.to_csv(directory / "gene_positions.csv", index=False)

    rows = [["chr14", 48650001, 48730000, "chr14", 48650001, 49060000]]
    for i in range(1, 148):
        lo = 48_640_001 + i * 900
        rows.append(["chr14", lo, lo + 3900, "chr14", lo, lo + 40_000])
    stripe_ids = [f"stripe-{i+1}" for i in range(len(rows))]
    values = rng.uniform(0.2, 3.2, (len(rows), len(cells)))
    values[:45, :48] += rng.uniform(0, 2, (45, 48))
    values[45:90, 48:] += rng.uniform(0, 2, (45, 48))
    values[0, :48] = np.linspace(0.2, 4.5, 48)
    interval = pd.DataFrame(rows, columns=["chr", "pos1", "pos2", "chr2", "pos3", "pos4"])
    for name, value in {"length": 40000, "width": 4000, "split_mat_id": 0,
                        "pvalue": 0.01, "Stripiness": 0.8}.items():
        interval[name] = value
    wide = pd.concat([interval, pd.DataFrame(values, columns=cells)], axis=1)
    for celltype, selection in (("early_neurons", slice(0, 74)), ("blood", slice(74, 148))):
        wide.iloc[selection].assign(celltype_stripe=celltype).to_csv(
            directory / f"stripe_scores/stripe_score_{celltype}.tsv", sep="\t", index=False)
    wide.assign(stripe_id=stripe_ids).set_index("stripe_id").to_csv(
        directory / "all_stripe_scores.tsv", sep="\t")
    pd.DataFrame(np.vstack((values, counts)), columns=cells,
                 index=[f"stripe_{s}" for s in stripe_ids] + genes).to_csv(
        directory / "combined.tsv", sep="\t")
    for cell in cells[:48]:
        x = rng.integers(48_410_000, 49_290_000, 45)
        y = rng.integers(48_410_000, 49_290_000, 45)
        pairs = "".join(f"demo{i}\tchr14\t{a}\tchr14\t{b}\n" for i, (a, b) in enumerate(zip(x, y)))
        (directory / "contacts" / f"{cell}.txt").write_text(pairs, encoding="utf-8")

    p1, p2, p3, p4 = 159080001, 159110000, 158680001, 159110000
    chunks, offsets = [], [0]
    for _ in cells:
        contacts = []
        for fraction in (0.05, 0.25, 0.45, 0.55, 0.65, 0.75):
            position = int(p3+(p4-p3)*fraction)
            contacts.extend([(position, p1+1000)] * int(rng.integers(1, 18)))
            contacts.extend([(position, p2+1000)] * int(rng.integers(0, 12)))
        chunks.extend(contacts)
        offsets.append(len(chunks))
    np.savez(directory / "contacts.npz", local_contacts=np.asarray(chunks, dtype=np.int64),
             cell_indptr=np.asarray(offsets), cells=np.asarray(cells))
    idx = np.arange(120)
    matrix = 0.01*np.exp(-abs(idx[:, None] - idx[None, :]) / 8.0)
    matrix[20:85, 96:102] = 0.007
    np.savez(directory / "pooled_matrix.npz", matrix=np.maximum(matrix, matrix.T))
    for name in ("H3K27ac", "CTCF", "RAD21"):
        lines = "".join(f"chr5\t{i}\t{i+1000}\t{v:.4f}\n"
                        for i, v in zip(range(158600000, 159200000, 1000), rng.gamma(2, 1, 600)))
        (directory / "tracks" / f"{name}.bedGraph").write_text(lines, encoding="utf-8")
    cfg = json.loads((Path(__file__).resolve().parent / "configs/hires.example.json").read_text(encoding="utf-8"))
    cfg["4"].update(contacts_npz="contacts.npz", matrix_npz="pooled_matrix.npz",
                    track_dir="tracks", cell_map=None)
    cfg["5a"].update(matrix="combined.tsv", metadata="metadata.tsv")
    cfg["5b"].update(scores="all_stripe_scores.tsv", metadata="metadata.tsv",
                     min_features=25, min_cells=5)
    cfg["5c"].update(matrix="combined.tsv", metadata="metadata.tsv", min_features=25,
                     min_cells=5, skip_first_column=False)
    cfg["6e"].update(rna_10x="rna_10x", metadata="metadata.tsv",
                     stripe_scores="stripe_scores/stripe_score_early_neurons.tsv", pairs_dir="contacts")
    cfg["6f"].update(rna_10x="rna_10x", metadata="metadata.tsv", gene_positions="gene_positions.csv",
                     score_dir="stripe_scores", min_catalog_rows=10, min_intersection=1)
    path = directory / "dataset.json"
    path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
    (directory / "README.txt").write_text(
        "Synthetic example only. No measurements or publication results.\n", encoding="utf-8")
    return path
