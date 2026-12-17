"""Build mm10 HiRES catalogs, score cells, and prepare the figure-specific inputs."""
import concurrent.futures
import csv
import gzip
import re
import shutil
import subprocess
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from download_data import METADATA, RNA, prepare_hires
from prepare_inputs import combine_tables

HERE = Path(__file__).resolve().parent
COORDS = ("chr", "pos1", "pos2", "chr2", "pos3", "pos4")
CATALOG_COLS = (*COORDS, "length", "width", "split_mat_id", "pvalue", "Stripiness")
AUTOSOMES = tuple(f"chr{i}" for i in range(1, 20))


def run(command):
    command = [str(arg) for arg in command]
    print("+", " ".join(command), flush=True)
    subprocess.run(command, check=True)


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def extract_pairs(archive, target, cells):
    """Extract only EMB barcodes in metadata, without trusting archive paths."""
    target.mkdir(parents=True, exist_ok=True)
    wanted = set(cells)
    pending = {cell for cell in wanted if not nonempty(target / f"{cell}.pairs.gz")}
    if not pending:
        return
    seen = set()
    with tarfile.open(archive, "r|") as source:
        for member in source:
            name = Path(member.name).name
            if not member.isfile() or not name.endswith(".pairs.gz"):
                continue
            cell = re.sub(r"^GSM\d+_", "", name[:-len(".pairs.gz")])
            if cell not in wanted:
                continue
            if cell in seen:
                raise ValueError(f"Repeated HiRES archive member for {cell}")
            seen.add(cell)
            if cell not in pending:
                continue
            if member.size <= 0:
                raise ValueError(f"Empty pairs member for {cell}")
            dest = target / f"{cell}.pairs.gz"
            part = dest.with_suffix(".part")
            with source.extractfile(member) as inp, part.open("wb") as out:
                shutil.copyfileobj(inp, out, length=1024 * 1024)
            if part.stat().st_size != member.size:
                raise OSError(f"Incomplete pairs file for {cell}")
            part.replace(dest)
            pending.remove(cell)
    if pending:
        raise FileNotFoundError(f"Archive lacks {len(pending)} embryo cells: {sorted(pending)[:8]}")


def pooled_cool(pairs, cells, chromsizes, output, upstream, jobs):
    # The pool is streamed into Cooler, avoiding an extra full copy of HiRES contacts.
    if nonempty(output):
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    cooler = [upstream, "-B", "-m", "cooler"]
    with TemporaryDirectory(dir=output.parent, prefix=".pool-") as folder:
        stage = Path(folder) / "unbalanced.cool"
        command = [*cooler, "cload", "pairs", "-c1", "2", "-p1", "3", "-c2", "4", "-p2", "5",
                   f"{chromsizes}:10000", "-", str(stage)]
        print("+", " ".join(map(str, command)), flush=True)
        with subprocess.Popen(command, stdin=subprocess.PIPE) as proc:
            first = True
            try:
                for cell in cells:
                    with gzip.open(pairs / f"{cell}.pairs.gz", "rb") as source:
                        if first:
                            shutil.copyfileobj(source, proc.stdin, length=1024 * 1024)
                            first = False
                        else:
                            # Cooler expects headers only at the beginning of the stream.
                            line = source.readline()
                            while line.startswith(b"#"):
                                line = source.readline()
                            proc.stdin.write(line)
                            shutil.copyfileobj(source, proc.stdin, length=1024 * 1024)
            finally:
                proc.stdin.close()
            if proc.wait():
                raise subprocess.CalledProcessError(proc.returncode, command)
        run([*cooler, "balance", "--nproc", jobs, stage])
        stage.replace(output)


def detect_catalog(cool, output, upstream, jobs):
    cli = [upstream, "-B", "-m", "scStripe.cli"]
    final = output / "scoring_catalog.tsv"
    if nonempty(final):
        return final
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output, prefix=".detect-") as folder:
        stage = Path(folder)

        detector = [upstream, "-B", "-c",
                    "import numpy as np; from scStripe.cli import main; np.random.seed(0); main()"]

        def detect(chrom):
            run([*detector, "detect", "--input", cool, "--chrom", chrom, "--norm", "weight",
                 "--output", stage, "--split-length", "200", "--step-size", "50",
                 "--max-width", "8", "--min-length", "20"])

        with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(detect, AUTOSOMES))
        run([*cli, "postprocess", "--results-dir", stage, "--resolution", "10000",
             "--split-length", "200", "--step-size", "50", "--n-jobs", jobs])
        annotated = stage / "with_stripiness.tsv"
        run([*cli, "add-stripiness", "--cool", cool, "--stripe-file",
             stage / "processed_results.tsv", "--output", annotated, "--cool-norm", "weight",
             "--numcores", jobs])
        table = pd.read_csv(annotated, sep="\t")
        if table.empty:
            raise ValueError(f"No scored stripes in {cool}")
        normalized = stage / final.name
        table.loc[:, list(CATALOG_COLS)].to_csv(normalized, sep="\t", index=False)
        normalized.replace(final)
    return final


def score_catalog(catalog, dest, label, pairs, metadata, upstream, jobs, celltype="ALL"):
    if nonempty(dest):
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent, prefix=".score-") as folder:
        stage = Path(folder)
        run([upstream, "-B", HERE / "upstream/score_gzip.py", pairs, metadata,
             catalog, stage, "--jobs", jobs, "--celltype", celltype])
        score = stage / f"stripe_score_{celltype}.tsv"
        with score.open() as handle:
            columns = next(csv.reader(handle, delimiter="\t"))
            first = handle.readline().rstrip("\n").split("\t")
        if columns[:len(CATALOG_COLS)] != list(CATALOG_COLS) or columns[-1] != "celltype_stripe" or not first[0]:
            raise ValueError(f"Unexpected or empty scStripe output: {score}")
        changed = stage / "labeled.tsv"
        with score.open("rb") as inp, changed.open("wb") as out:
            out.write(inp.readline())
            for row in inp:
                out.write(row.rstrip(b"\r\n").rsplit(b"\t", 1)[0] + b"\t" + label.encode() + b"\n")
        changed.replace(dest)


def merge_scores(scores, dest, cells):
    # Stream the wide TSVs. Every catalog was scored against the same ordered cohort.
    if nonempty(dest):
        return
    with TemporaryDirectory(dir=dest.parent, prefix=".merge-") as folder:
        stage = Path(folder) / dest.name
        with stage.open("wb") as out:
            row_number = 0
            expected = [*CATALOG_COLS, *cells, "celltype_stripe"]
            out.write(("stripe_id\t" + "\t".join(expected) + "\n").encode())
            for source in scores:
                with source.open("rb") as table:
                    columns = table.readline().decode().rstrip("\r\n").split("\t")
                    if columns != expected:
                        raise ValueError(f"Unexpected score columns or cell order in {source}")
                    for row in table:
                        row_number += 1
                        out.write(f"stripe-{row_number}\t".encode() + row)
        if row_number == 0:
            raise ValueError("No stripe rows to merge")
        stage.replace(dest)


def gencode_positions(source, target):
    if nonempty(target):
        return
    rows = []
    with gzip.open(source, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, _, feature, start, end, _, strand, _, attrs = line.rstrip("\n").split("\t")
            if feature != "gene" or chrom not in (*AUTOSOMES, "chrX", "chrY", "chrM"):
                continue
            match = re.search(r'(?:^|;\s*)gene_name\s+"([^"]+)"', attrs)
            if match:
                rows.append((match[1], chrom, strand, int(start), int(end)))
    if not rows:
        raise ValueError(f"No GENCODE gene rows: {source}")
    genes = pd.DataFrame(rows, columns=["gene", "chr", "strand", "start", "end"])
    genes["span"] = genes.end - genes.start
    genes = genes.sort_values(["gene", "span", "chr", "start"],
                             ascending=[True, False, True, True]).drop_duplicates("gene")
    part = target.with_suffix(".part")
    genes.drop(columns="span").to_csv(part, index=False)
    part.replace(target)


def prepare(root, config, upstream, jobs):
    data = root / "data"
    hires = data / "hires"
    prepare_hires(data, "all")
    meta = pd.read_csv(hires / f"{METADATA}.tsv", sep="\t", dtype=str)
    cells = meta["Cellname"].tolist()
    if len(cells) != len(set(cells)) or any(
        not isinstance(c, str) or not re.fullmatch(r"[A-Za-z0-9_.-]+", c) for c in cells
    ):
        raise ValueError("Missing, duplicated or unsafe HiRES barcode")
    if meta["Cell type"].isna().any():
        raise ValueError("Missing HiRES cell type")
    taxonomy = meta["Cell type"].str.strip().str.replace(r"\s+", "_", regex=True)
    if not taxonomy.str.fullmatch(r"[A-Za-z0-9_.-]+").all() or taxonomy.isin([".", ".."]).any():
        raise ValueError("Unsafe HiRES cell type label")
    meta["Celltype"] = taxonomy
    working = hires / "upstream"
    working.mkdir(exist_ok=True)
    score_meta = working / "scoring_metadata.tsv"
    meta.to_csv(score_meta, sep="\t", index=False)
    pairs = hires / "contacts"
    extract_pairs(hires / "raw/GSE223917_RAW.tar", pairs, cells)
    score_dir = hires / "stripe_scores"
    scores = []
    for label, group in meta.groupby("Celltype", sort=True):
        dest = score_dir / f"stripe_score_{label}.tsv"
        if not nonempty(dest):
            cool = working / "pseudobulk" / f"{label}.cool"
            pooled_cool(pairs, group.Cellname.tolist(), data / "reference/mm10.chrom.sizes",
                        cool, upstream, jobs)
            catalog = detect_catalog(cool, working / "catalogs" / label, upstream, jobs)
            score_catalog(catalog, dest, label, pairs, score_meta, upstream, jobs)
        scores.append(dest)
    merged = hires / "all_stripe_signal_ratios_all_celltypes_concatenated.tsv"
    merge_scores(scores, merged, cells)
    combined = hires / "hires_embryo_combined_stripe_gene_matrix_1102.tsv"
    if not nonempty(combined):
        with TemporaryDirectory(dir=hires, prefix=".combined-") as folder:
            stage = Path(folder) / combined.name
            combine_tables(merged, hires / RNA, stage, "stripe_id")
            stage.replace(combined)

    # Score the configured Otx2 example separately so a changed catalog cannot
    # silently switch the illustrated locus or fail an exact coordinate lookup.
    example = config["6e"]
    chrom, a, b, chrom2, start, end = example["stripe"]
    catalog = working / "figure6e_locus.tsv"
    pd.DataFrame([[chrom, a, b, chrom2, start, end, end-start+1, b-a+1, 0, 1.0, 0.0]],
                 columns=CATALOG_COLS).to_csv(catalog, sep="\t", index=False)
    label = example["celltype"]
    if label not in set(taxonomy):
        raise ValueError(f"Figure 6e cell type absent: {label}")
    score_catalog(catalog, Path(example["stripe_scores"]), label, pairs, score_meta,
                  upstream, jobs, celltype=label)
    gencode_positions(data / "reference/gencode.vM19.annotation.gtf.gz",
                      hires / "m19_RNA_gene_position.csv")
