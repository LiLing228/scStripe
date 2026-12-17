"""Call the public scStripe scorer directly on compressed GEO pairs."""
import argparse
from pathlib import Path

from scStripe.stripe_score import run_stripe_scores


class CompressedPairs:
    def __init__(self, directory):
        self.directory = directory

    def __truediv__(self, filename):
        # scStripe opens <barcode>.txt with pandas; .gz enables decompression.
        return self.directory / Path(filename).with_suffix(".pairs.gz")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("pairs", "metadata", "catalog", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--celltype", default="ALL")
    args = parser.parse_args()
    run_stripe_scores(
        pairs_dir=CompressedPairs(args.pairs), meta_file=args.metadata,
        stripe_file=args.catalog, output_dir=args.output, celltype=args.celltype,
        chr1_col=1, pos1_col=2, chr2_col=3, pos2_col=4,
        q1=0.0, q2=0.50, flanking="both", n_jobs=args.jobs,
    )


if __name__ == "__main__":
    main()
