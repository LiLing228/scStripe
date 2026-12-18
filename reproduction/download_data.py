#!/usr/bin/env python3
"""Download public inputs and convert them to the formats used by this repository."""
import argparse
import csv
import gzip
import http.client
import re
import time
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import urlparse
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
HIRES = f"{GEO}/series/GSE223nnn/GSE223917/suppl"
UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/mm10"
FOUR_DN = "https://4dn-open-data-public.s3.amazonaws.com/fourfront-webprod/wfoutput"
METADATA = "GSE223917_HiRES_emb_metadata"
RNA = "GSE223917_HiRES_emb.rna.umicount.tsv.gz"
TRACKS = {
    "H3K27ac": ("313b3518-7976-4d33-a3df-fd21b33e2ed2", "4DNFIQOVR1Q3"),
    "CTCF": ("3dad0c71-422b-467c-8d2d-a6c277b8a684", "4DNFIRPH78IF"),
    "RAD21": ("dd8c03cf-a17c-478c-aa63-829fffd608b6", "4DNFIC7WS3LO"),
}
REPRESENTATIVES = {
    "OrgbEX152218": "GSM7003122",
    "OrgeEX053254": "GSM7006163",
    "OrgaEX151337": "GSM7002478",
    "OrgaEX151073": "GSM7002099",
}
PROFILES = ("hires", "fig6e-contacts", "fig4-tracks", "fig4-pairs", "hires-all-contacts", "mm10-annotation")


def downloads(profile, root):
    if profile == "hires":
        return [(f"{HIRES}/{name}", root / "hires" / name)
                for name in (METADATA + ".xlsx", RNA)]
    if profile == "fig6e-contacts":
        return [(f"{GEO}/samples/{gsm[:-3]}nnn/{gsm}/suppl/{gsm}_{cell}.pairs.gz",
                 root / "hires/contacts" / f"{cell}.pairs.gz")
                for cell, gsm in REPRESENTATIVES.items()]
    if profile == "fig4-tracks":
        return [(f"{FOUR_DN}/{folder}/{accession}.bw", root / "figure4/bigwig" / f"{name}.bw")
                for name, (folder, accession) in TRACKS.items()]
    if profile == "fig4-pairs":
        with (HERE / "configs/fig4_geo_samples.tsv").open(encoding="utf-8") as handle:
            return [(row["url"], root / "figure4/raw_pairs" / Path(urlparse(row["url"]).path).name)
                    for row in csv.DictReader(handle, delimiter="\t")]
    if profile == "hires-all-contacts":
        return [(f"{HIRES}/GSE223917_RAW.tar", root / "hires/raw/GSE223917_RAW.tar")]
    if profile == "mm10-annotation":
        return [(f"{UCSC}/bigZips/mm10.chrom.sizes", root / "reference/mm10.chrom.sizes"),
                (f"{UCSC}/database/refGene.txt.gz", root / "reference/refGene.txt.gz")]
    raise ValueError(profile)


def download(url, target, *, validate=None):
    """Retry transient failures. Only publish a complete, validated file."""
    if target.is_file() and target.stat().st_size:
        if validate:
            validate(target)
        print(f"Existing: {target}")
        return
    for attempt in range(3):
        try:
            _transfer(url, target, validate)
            return
        except (OSError, EOFError, http.client.HTTPException) as exc:
            if attempt == 2 or getattr(exc, "errno", None) in (13, 28, 122):
                raise
            print(f"Retrying {target.name} after {exc}", flush=True)
            time.sleep(5 * (attempt + 1))


def _transfer(url, target, validate):
    target.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {url} -> {target}", flush=True)
    req = Request(url, headers={"User-Agent": "scStripe-figure-reproduction/1.0"})
    with TemporaryDirectory(prefix=".download-", dir=target.parent) as folder:
        part = Path(folder) / target.name
        with urlopen(req, timeout=120) as response, part.open("wb") as handle:
            if response.headers.get_content_type() == "text/html":
                raise OSError(f"Server returned an HTML page instead of a data file: {url}")
            size = response.headers.get("Content-Length")
            if size and int(size) > shutil.disk_usage(target.parent).free:
                raise OSError(f"Insufficient disk space for {target}")
            shutil.copyfileobj(response, handle, length=1024 * 1024)
        received = part.stat().st_size
        if received == 0 or (size and received != int(size)):
            raise OSError(f"Incomplete file: {target} ({received} bytes)")
        if validate:
            validate(part)
        part.replace(target)


def normalize_metadata(table):
    """GEO uses Celltype. The analysis and prepared TSVs use Cell type."""
    if "Celltype" in table:
        if "Cell type" in table:
            if not table["Cell type"].equals(table["Celltype"]):
                raise ValueError("Conflicting Celltype and Cell type columns")
            table = table.drop(columns="Celltype")
        else:
            table = table.rename(columns={"Celltype": "Cell type"})
    required = {"Cellname", "Cell type", "Stage", "Cellcycle phase"}
    missing = required.difference(table.columns)
    if missing:
        raise ValueError(f"Metadata lacks columns: {sorted(missing)}")
    cells = table["Cellname"]
    if table.empty or cells.duplicated().any() or not cells.str.fullmatch(
            r"[A-Za-z0-9_.-]+", na=False).all():
        raise ValueError("Missing, repeated or invalid HiRES barcodes")
    labels = table["Cell type"].str.strip().str.replace(r"\s+", "_", regex=True)
    if not labels.str.fullmatch(r"[A-Za-z0-9_.-]+", na=False).all() or labels.isin([".", ".."]).any():
        raise ValueError("Missing or invalid HiRES cell type")
    return table


def validate_hires(hires, celltype):
    """Check the two small GEO inputs before fetching the contact archive."""
    import pandas as pd

    table = pd.read_csv(hires / (METADATA + ".tsv"), sep="\t", dtype=str)
    if "Cell type" not in table:
        raise ValueError("Cached metadata needs 'Cell type'. Use a fresh work directory.")
    table = normalize_metadata(table)
    labels = table["Cell type"].str.strip().str.replace(r"\s+", "_", regex=True)
    if celltype not in set(labels):
        raise ValueError(f"Missing Figure 6e cell type: {celltype}")
    with gzip.open(hires / RNA, "rt") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, [])
        first = next(reader, [])
    barcodes = header[1:]
    if not barcodes or len(first) != len(header) or len(set(barcodes)) != len(barcodes):
        raise ValueError("Invalid HiRES RNA header or first row")
    diff = set(barcodes).symmetric_difference(table["Cellname"])
    if diff:
        raise ValueError(f"RNA and metadata barcodes differ ({len(diff)}): {sorted(diff)[:5]}")
    print(f"HiRES: {len(table)} matched barcodes, {labels.nunique()} types, "
          f"{(labels == celltype).sum()} {celltype} cells", flush=True)


def prepare_hires(root, section):
    import pandas as pd

    hires = root / "hires"
    hires.mkdir(parents=True, exist_ok=True)
    if section in ("all", "metadata"):
        dest = hires / (METADATA + ".tsv")
        if dest.exists():
            print(f"Existing: {dest}")
        else:
            annotations = pd.read_excel(hires / (METADATA + ".xlsx"), dtype={"Cellname": str})
            annotations = normalize_metadata(annotations)
            with TemporaryDirectory(prefix=".metadata-", dir=hires) as folder:
                temp = Path(folder) / dest.name
                annotations.to_csv(temp, sep="\t", index=False)
                temp.replace(dest)
            print(f"Prepared {dest}")
    if section in ("all", "rna"):
        prepare_10x(hires / RNA, hires / "embryo_RNA_10x")


def prepare_10x(source, target):
    import numpy as np
    import pandas as pd
    from scipy import sparse
    from scipy.io import mmwrite
    from threadpoolctl import threadpool_limits

    names = ("matrix.mtx", "genes.tsv", "barcodes.tsv")
    if target.exists():
        if all((target / file).is_file() and (target / file).stat().st_size for file in names):
            print(f"Existing: {target}")
            return
        raise FileExistsError(f"Incomplete directory {target}. Move it aside before retrying.")
    matrices, genes, cells = [], [], None
    with pd.read_csv(source, sep="\t", index_col=0, chunksize=512) as chunks:
        for chunk in chunks:
            cells = [str(cell) for cell in chunk.columns]
            genes.extend(str(gene) for gene in chunk.index)
            values = chunk.to_numpy(dtype=np.float64)
            if not np.isfinite(values).all() or (values < 0).any():
                raise ValueError("RNA values must be finite and nonnegative")
            matrices.append(sparse.csr_matrix(values))
    if not genes or not cells:
        raise ValueError(f"Empty RNA matrix: {source}")
    with TemporaryDirectory(prefix=".rna-", dir=target.parent) as folder:
        temp = Path(folder) / target.name
        temp.mkdir()
        with threadpool_limits(limits=1):
            mmwrite(temp / "matrix.mtx", sparse.vstack(matrices, format="coo"),
                    field="real", precision=17, symmetry="general")
        (temp / "genes.tsv").write_text("".join(f"{g}\t{g}\n" for g in genes), encoding="utf-8")
        (temp / "barcodes.tsv").write_text("\n".join(cells) + "\n", encoding="utf-8")
        temp.replace(target)
    print(f"Prepared {target}: {len(genes)} genes × {len(cells)} cells")


def prepare_tracks(root, converter):
    tool = shutil.which(converter)
    if tool is None:
        raise FileNotFoundError("Install UCSC bigWigToBedGraph or pass its path with --converter")
    tracks = root / "figure4/tracks"
    tracks.mkdir(parents=True, exist_ok=True)
    for name in TRACKS:
        dest = tracks / f"{name}.bedGraph"
        if dest.is_file() and dest.stat().st_size:
            print(f"Existing: {dest}")
            continue
        src = root / "figure4/bigwig" / f"{name}.bw"
        if not src.is_file():
            raise FileNotFoundError(f"Download fig4-tracks first: {src}")
        with TemporaryDirectory(prefix=".track-", dir=tracks) as folder:
            temp = Path(folder) / dest.name
            subprocess.run([tool, "-chrom=chr5", "-start=158600000", "-end=159200000",
                            str(src), str(temp)], check=True)
            if not temp.stat().st_size:
                raise ValueError(f"No track values for {src}")
            temp.replace(dest)
        print(f"Prepared {dest}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", type=Path, default=Path("data"))
    sub = p.add_subparsers(dest="action", required=True)
    fetch = sub.add_parser("download")
    fetch.add_argument("profile", choices=PROFILES)
    fetch.add_argument("--list", action="store_true", help="Print URLs and output paths without downloading")
    hires = sub.add_parser("prepare-hires")
    hires.add_argument("--section", choices=("all", "metadata", "rna"), default="all")
    tracks = sub.add_parser("prepare-tracks")
    tracks.add_argument("--converter", default="bigWigToBedGraph")
    args = p.parse_args()
    if args.action == "download":
        for url, target in downloads(args.profile, args.data_dir):
            if args.list:
                print(f"{target}\t{url}")
            else:
                download(url, target)
    elif args.action == "prepare-hires":
        prepare_hires(args.data_dir, args.section)
    else:
        prepare_tracks(args.data_dir, args.converter)


if __name__ == "__main__":
    main()
