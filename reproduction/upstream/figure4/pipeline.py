"""Reproduce the selected EBF1 Figure 4a-f workflow on a Linux server.

Layout: <project>/code/figure4_blue (this directory),
        <project>/data/raw/figure4 (source pairs),
        <project>/data/processed/figure4 (audits and generated cache),
        <project>/results/figure4_blue (scores and figures).
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path


CODE = Path(__file__).resolve().parent
PROJECT = Path(os.environ.get("SCSTRIPE_BASE", CODE.parent.parent)).resolve()
RAW = PROJECT / "data/raw/figure4"
DATA = PROJECT / "data/processed/figure4"
RESULTS = PROJECT / "results/figure4_blue"
STAGE = DATA / "stage1"
LOGS = PROJECT / "logs/figure4_blue"
sys.path.insert(0, str(CODE / "ebf1_stage1"))
sys.path.insert(0, str(CODE))


def execute(name: str, command: list[str]) -> None:
    LOGS.mkdir(parents=True, exist_ok=True)
    with (LOGS / f"{name}.log").open("w", encoding="utf-8") as log:
        print("RUN", name, " ".join(command), flush=True)
        completed = subprocess.run(command, cwd=CODE, stdout=log, stderr=subprocess.STDOUT,
                                   env={**os.environ, "SCSTRIPE_BASE": str(PROJECT),
                                        "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
                                        "MKL_NUM_THREADS": "1"})
    if completed.returncode:
        raise RuntimeError(f"{name} failed; inspect {LOGS / (name + '.log')}")
    print("DONE", name, flush=True)


def check_download() -> None:
    files = sorted((DATA / "cell_qc").glob("*.json"))
    expected = json.loads((CODE / "samples.json").read_text(encoding="utf-8"))
    if len(files) != len(expected):
        raise RuntimeError(f"Need {len(expected)} audited source samples; found {len(files)}")
    rows = []
    for source in expected:
        accession = source["accession"]
        audit_path = DATA / "cell_qc" / f"{accession}.json"
        if not audit_path.is_file():
            raise RuntimeError(f"Missing audit for {accession}")
        audit = json.loads(audit_path.read_text(encoding="utf-8"))
        raw = RAW / "raw_pairs" / f"{accession}.pairs.gz"
        if (audit.get("status") != "complete" or not raw.is_file() or
                raw.stat().st_size != audit.get("stored_pair_bytes")):
            raise RuntimeError(f"Missing or invalid source pairs for {accession}")
        rows.append(audit)
    retained = [r for r in rows if int(r["total_contacts"]) >= 200000]
    if len(retained) != 758:
        raise RuntimeError(f"Expected 758 retained cells under >=200000 contacts; found {len(retained)}")
    print("Download audit: 810 source samples, 758 retained", flush=True)


def prepare() -> None:
    import pandas as pd
    from ebf1_stage1 import prepare_pixels
    check_download()
    DATA.mkdir(parents=True, exist_ok=True)
    qc = [json.loads(p.read_text(encoding="utf-8")) for p in sorted((DATA / "cell_qc").glob("*.json"))]
    retained = pd.DataFrame(qc).query("total_contacts >= 200000").copy()
    retained.to_csv(DATA / "retained_cells.csv", index=False)
    prepare_pixels.main(STAGE, save_local=True, cells_file=DATA / "retained_cells.csv")


def balance() -> None:
    from ebf1_stage1 import balance_maps
    balance_maps.main(STAGE, scopes=("genome",), labels=((2, "raw"),))


def detect() -> None:
    from ebf1_stage1 import detect_chr5
    jobs = int(os.environ.get("SCSTRIPE_DETECT_JOBS", "8"))
    detect_chr5.run("genome_raw", jobs, STAGE)


def extract() -> None:
    """Build the server-local raw-contact cache and pooled genome-wide ICE map."""
    import numpy as np
    import pandas as pd
    cells = pd.read_csv(DATA / "retained_cells.csv")["accession"].astype(str).to_numpy(dtype="U32")
    candidate = pd.read_csv(STAGE / "genome_raw/EBF1_candidates.tsv", sep="\t")
    selected = candidate.loc[candidate["final"]]
    if len(selected) != 1:
        raise RuntimeError(f"Expected exactly one independently detected EBF1 stripe; got {len(selected)}")
    row = selected.iloc[0]
    coords = tuple(int(row[k]) for k in ("anchor_left", "anchor_right", "distal"))
    if coords != (159075000, 159115000, 158670000):
        raise RuntimeError(f"Detected call differs from recorded selected version: {coords}; inspect before scoring")
    local = [np.fromfile(STAGE / "local_contacts" / f"{cell}.u32", dtype="<u4").reshape(-1, 2)
             for cell in cells]
    contacts = np.concatenate(local)
    indptr = np.r_[0, np.cumsum([len(a) for a in local])]
    idx = np.arange(158600000 // 5000, 159200000 // 5000)
    band = np.load(STAGE / "chr5_band_raw.npy", mmap_mode="r")
    raw = band[np.minimum.outer(idx, idx), np.abs(idx[:, None] - idx)]
    weights = np.load(STAGE / "genome_raw_weights.npy")[idx]
    pooled = raw * np.outer(weights, weights)
    np.savez_compressed(DATA / "ebf1_data.npz", matrix=pooled, raw=raw,
                        local_contacts=contacts, cell_indptr=indptr, cells=cells)
    print(json.dumps({"selected_cells": len(cells), "raw_contacts_extracted": len(contacts),
                      "stripe_0based": coords, "cache": str(DATA / "ebf1_data.npz")}, indent=2))


def make_inputs(output: Path, jobs: int) -> None:
    """Create portable Figure 4 contact and pooled ICE inputs."""
    import numpy as np

    os.environ["SCSTRIPE_JOBS"] = str(jobs)
    cache = STAGE.parent / "ebf1_data.npz"
    if not cache.is_file():
        check_download()
        if not (STAGE / "ice_summary.json").is_file():
            prepare()
            balance()
        if not (STAGE / "genome_raw/complete").is_file():
            from ebf1_stage1 import detect_chr5

            detect_chr5.run("genome_raw", jobs, STAGE)
            (STAGE / "genome_raw/complete").touch()
        extract()
    output.mkdir(parents=True, exist_ok=True)
    with np.load(cache, allow_pickle=False) as data:
        np.savez_compressed(output / "ebf1_contacts.npz",
                            local_contacts=data["local_contacts"],
                            cell_indptr=data["cell_indptr"], cells=data["cells"])
        np.savez_compressed(output / "ebf1_pooled_ice.npz", matrix=data["matrix"])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["download", "prepare", "balance", "detect", "extract",
                                          "annotations", "tracks", "score", "plot", "blue", "all", "make-inputs"])
    parser.add_argument("output", nargs="?", type=Path, help="Output directory for make-inputs")
    parser.add_argument("--core-python", default=sys.executable,
                        help="Python for stripe detection; defaults to current interpreter")
    parser.add_argument("--jobs", type=int, default=4, help="Parallel source downloads")
    args = parser.parse_args()
    if args.stage == "make-inputs":
        if args.output is None:
            parser.error("make-inputs requires an output directory")
        make_inputs(args.output, args.jobs)
        return
    if args.output is not None:
        parser.error("an output directory is only accepted by make-inputs")
    DATA.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    if args.stage == "all":
        stages = ["prepare", "balance", "detect", "extract", "annotations", "score", "tracks", "plot"]
    elif args.stage == "blue":
        stages = ["extract", "annotations", "score", "tracks", "plot"]
    else:
        stages = [args.stage]
    for stage in stages:
        if stage == "download":
            execute(stage, [sys.executable, str(CODE / "download_samples.py"), "--jobs", str(args.jobs)])
        elif stage == "prepare":
            prepare()
        elif stage == "balance":
            balance()
        elif stage == "detect":
            execute(stage, [args.core_python, str(CODE / "ebf1_stage1/detect_chr5.py"),
                            "--jobs", os.environ.get("SCSTRIPE_DETECT_JOBS", "8"), "genome_raw"])
        elif stage == "extract":
            extract()
        elif stage == "annotations":
            execute(stage, [sys.executable, str(CODE / "recover_abc_annotations.py"), "--download"])
        elif stage == "tracks":
            execute(stage, [sys.executable, str(CODE / "extract_tracks.py")])
        elif stage == "score":
            execute(stage, [sys.executable, str(CODE / "score_blue.py")])
        elif stage == "plot":
            execute("plot_af", [sys.executable, str(CODE / "plot_blue.py"),
                                "--recomputed", "--analysis-dir", str(RESULTS),
                                "--grouping-dir", str(RESULTS)])
            execute("plot_ef", [sys.executable, str(CODE / "plot_ef.py"),
                                "--analysis-dir", str(RESULTS)])
        print("Completed", stage, flush=True)


if __name__ == "__main__":
    main()
