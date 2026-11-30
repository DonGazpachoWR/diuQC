"""
cal_cuts.py

Cuts of the flags from the metrics of the reference sets: fits the
cuts (``diuqc.cuts.calibrate``), scores every set leave one family out
and the held-out families with the final cuts (``evaluate``), and
writes the reference panel of the package. In v0.1 the calibrated
cuts do not go into the package: no metric predicted the failing null
partitions (README), so only ``reference_features.tsv.gz`` is copied
to ``src/diuqc/data``.

Usage: python cal_cuts.py MANIFEST FEATURES_DIR OUT_DIR

Outputs in OUT_DIR: ``thresholds.tsv`` (fixed cuts of the package
plus the calibrated ones), ``reference_features.tsv.gz``,
``evaluation.tsv`` (one row per set) and ``summary.tsv`` (sensitivity
and specificity).

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import argparse
from pathlib import Path

import pandas as pd

from diuqc import cuts
from diuqc.flags import load_thresholds


def read_features(features_dir: Path, set_ids: pd.Series
                  ) -> pd.DataFrame:
    """Metrics of every set of the manifest.

    Args:
        features_dir: Output folder of cal_features.py.
        set_ids: Sets of the manifest.

    Returns:
        All the rows.

    Raises:
        FileNotFoundError: If a set has no metrics.
    """
    missing = [s for s in set_ids
               if not (features_dir / f"{s}.tsv.gz").is_file()]
    if missing:
        raise FileNotFoundError(f"{len(missing)} sets without metrics, "
                                f"e.g. {missing[:3]}")
    result = pd.concat([pd.read_csv(features_dir / f"{s}.tsv.gz",
                                    sep="\t") for s in set_ids])

    return result


def reference_table(features: pd.DataFrame, sets: pd.DataFrame
                    ) -> pd.DataFrame:
    """Values of every metric in every reference set.

    Args:
        features: Rows of all the sets.
        sets: Manifest.

    Returns:
        Rows of reference_features.tsv.gz: one per set, metric and
        scope, without the scopes that leave an outlier sample out.
    """
    rows = features[~features["scope"].str.contains("without")]
    rows = rows.dropna(subset=["value"]).merge(
        sets[["set_id", "family", "reads", "kind", "failed"]],
        on="set_id")
    result = pd.DataFrame({
        "dataset": rows["set_id"], "family": rows["family"],
        "reads": rows["reads"], "kind": rows["kind"],
        "fdp_controlled": ~rows["failed"].astype(bool),
        "metric": rows["metric"], "scope": rows["scope"],
        "value": rows["value"]})

    return result


def main() -> None:
    """Fit, evaluate and write the cuts."""
    parser = argparse.ArgumentParser(description="Calibrate the cuts.")
    parser.add_argument("manifest", type=Path)
    parser.add_argument("features_dir", type=Path)
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    sets = pd.read_csv(args.manifest, sep="\t")
    features = read_features(args.features_dir, sets["set_id"])
    calibrated = cuts.calibrate(features, sets)
    fixed = load_thresholds()
    fixed = fixed[fixed["metric"].isin(cuts.FIXED_METRICS)]
    pd.concat([fixed, calibrated]).to_csv(
        args.out_dir / "thresholds.tsv", sep="\t", index=False)
    reference_table(features, sets).to_csv(
        args.out_dir / "reference_features.tsv.gz", sep="\t",
        index=False)
    evaluation = cuts.evaluate(features, sets)
    evaluation.to_csv(args.out_dir / "evaluation.tsv", sep="\t",
                      index=False)
    summary = cuts.summarize(evaluation)
    summary.to_csv(args.out_dir / "summary.tsv", sep="\t", index=False)
    print(calibrated.to_string(index=False))
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
