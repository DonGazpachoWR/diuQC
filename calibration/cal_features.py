"""
cal_features.py

Metrics of diuqc on the reference sets of the calibration, one SLURM
array task per chunk of the manifest. A set whose output exists is
skipped, so the array can be relaunched after a failure.

Usage: python cal_features.py MANIFEST OUT_DIR [--task I] [--tasks N]

The manifest has one row per set: ``set_id``, ``set_dir``, ``family``,
``reads``, ``kind``, ``failed``, ``holdout``.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import argparse
import os
import time
from pathlib import Path

import pandas as pd

from diuqc.io import read_dataset
from diuqc.pipeline import run_qc


def run_set(row: pd.Series, out_dir: Path) -> str:
    """Metrics of one set, written to OUT_DIR/<set_id>.tsv.gz.

    Args:
        row: Manifest row.
        out_dir: Output folder.

    Returns:
        A one-line log message.
    """
    target = out_dir / f"{row['set_id']}.tsv.gz"
    if target.is_file():
        message = f"{row['set_id']}: exists"
    else:
        start = time.time()
        dataset = read_dataset(Path(row["set_dir"]))
        result = run_qc(dataset, row["reads"])
        partial = out_dir / f".{row['set_id']}.tmp.tsv.gz"
        result.features.assign(set_id=row["set_id"]).to_csv(
            partial, sep="\t", index=False)
        partial.rename(target)
        message = f"{row['set_id']}: {time.time() - start:.1f} s"
    result_message = message

    return result_message


def main() -> None:
    """Run the chunk of the manifest of this array task."""
    parser = argparse.ArgumentParser(
        description="Metrics of the reference sets.")
    parser.add_argument("manifest", type=Path)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--task", type=int, default=int(os.environ.get(
        "SLURM_ARRAY_TASK_ID", 0)))
    parser.add_argument("--tasks", type=int, default=int(os.environ.get(
        "SLURM_ARRAY_TASK_COUNT", 1)))
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(args.manifest, sep="\t")
    chunk = manifest.iloc[args.task::args.tasks]
    for _, row in chunk.iterrows():
        print(run_set(row, args.out_dir), flush=True)


if __name__ == "__main__":
    main()
