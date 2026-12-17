"""Compatibility entry point for generating portable Figure 4 inputs."""
import argparse
from pathlib import Path

from pipeline import make_inputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, required=True)
    args = parser.parse_args()
    make_inputs(args.output, args.jobs)


if __name__ == "__main__":
    main()
