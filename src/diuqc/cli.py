"""
cli.py

Command line of diuQC.

Usage: diuqc SET_DIR OUT_DIR --reads short|long [--contrast A,B]
    [--bootstraps DIR] [--thresholds TSV] [--references TSV]

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import argparse
from pathlib import Path

from diuqc import __version__
from diuqc.flags import load_references, load_thresholds
from diuqc.io import read_dataset
from diuqc.pipeline import run_qc
from diuqc.report import write_outputs


def parse_contrast(text: str | None) -> tuple[str, str] | None:
    """Two conditions given as ``A,B``.

    Args:
        text: Value of --contrast, or None.

    Returns:
        The two conditions, or None.

    Raises:
        argparse.ArgumentTypeError: If there are not two conditions.
    """
    contrast = None
    if text is not None:
        parts = [p.strip() for p in text.split(",")]
        if len(parts) != 2 or not all(parts) or parts[0] == parts[1]:
            raise argparse.ArgumentTypeError(
                "--contrast needs two different conditions: A,B")
        contrast = (parts[0], parts[1])
    result = contrast

    return result


def build_parser() -> argparse.ArgumentParser:
    """Argument parser of diuQC.

    Returns:
        The parser.
    """
    parser = argparse.ArgumentParser(
        prog="diuqc", description="diuQC (Differential Isoform Usage "
        "Quality Control): quality control of isoform counts before a "
        "differential isoform usage analysis.")
    parser.add_argument("set_dir", type=Path,
                        help="folder with counts.tsv.gz, design.tsv and "
                        "meta.tsv.gz")
    parser.add_argument("out_dir", type=Path, help="output folder")
    parser.add_argument("--reads", required=True,
                        choices=["short", "long"],
                        help="sequencing technology (selects the cuts)")
    parser.add_argument("--contrast", default=None,
                        help="the two conditions compared, A,B "
                        "(needed with more than two conditions)")
    parser.add_argument("--bootstraps", type=Path, default=None,
                        help="folder with one <sample>.tsv.gz of "
                        "bootstrap or Gibbs replicates per sample")
    parser.add_argument("--thresholds", type=Path, default=None,
                        help="thresholds.tsv instead of the packaged one")
    parser.add_argument("--references", type=Path, default=None,
                        help="reference_features.tsv(.gz) instead of the "
                        "packaged one")
    # Developer option, left out of the help: drops the family of a
    # benchmark dataset from the references when that dataset is the
    # one analysed, so that it is not compared with itself.
    parser.add_argument("--exclude-family", default=None,
                        help=argparse.SUPPRESS)
    parser.add_argument("--version", action="version",
                        version=f"diuQC {__version__}")
    result = parser

    return result


def main() -> None:
    """Run diuQC on one dataset."""
    parser = build_parser()
    args = parser.parse_args()
    try:
        contrast = parse_contrast(args.contrast)
    except argparse.ArgumentTypeError as error:
        parser.error(str(error))
    dataset = read_dataset(args.set_dir, args.bootstraps)
    try:
        references = load_references(args.references,
                                     args.exclude_family)
    except ValueError as error:
        parser.error(str(error))
    result = run_qc(dataset, args.reads, contrast,
                    load_thresholds(args.thresholds), references)
    write_outputs(result, args.out_dir, args.set_dir.name, references)
    flags = result.features["flag"].value_counts()
    print(f"diuQC: {flags.get('red', 0)} red, {flags.get('amber', 0)} "
          f"amber; report in {args.out_dir / 'qc_report.html'}")


if __name__ == "__main__":
    main()
