"""Stage GM12878 pooled ICE and local contacts for the portable Figure 4."""
import argparse
import os
from pathlib import Path

from pipeline import STAGE, check_download, prepare, balance, extract
from ebf1_stage1 import detect_chr5


def main():
    import numpy as np

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, required=True)
    args = parser.parse_args()
    os.environ["SCSTRIPE_JOBS"] = str(args.jobs)
    cache = STAGE.parent / "ebf1_data.npz"
    if not cache.is_file():
        check_download()
        if not (STAGE / "ice_summary.json").is_file():
            prepare()
            balance()
        if not (STAGE / "genome_raw/complete").is_file():
            detect_chr5.run("genome_raw", args.jobs, STAGE)
            (STAGE / "genome_raw/complete").touch()
        extract()
    args.output.mkdir(parents=True, exist_ok=True)
    with np.load(cache, allow_pickle=False) as data:
        np.savez_compressed(args.output / "ebf1_contacts.npz",
                            local_contacts=data["local_contacts"],
                            cell_indptr=data["cell_indptr"], cells=data["cells"])
        np.savez_compressed(args.output / "ebf1_pooled_ice.npz", matrix=data["matrix"])


if __name__ == "__main__":
    main()
