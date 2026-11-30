"""
build_manifest.py

Manifest of the calibration sets from the per-set calls of limma and
edgeR (filterByExpr) in the null partitions of the benchmark. A set
fails when limma-F, limma-Simes, edgeR-F or edgeR-Simes make at least
one call. Also writes ``materialize.tsv``: the sets whose partition
was drawn at run time, which need a folder with links to the counts
of the parent set and the design of the partition.

Sources of the calls (Garnatxa, /home/adrianbe/tappas_bench/wp18eb):
``resbench/results/p4/<set>/metrics.tsv`` (DLPFC, mbrain),
``out/p8_fbe/<set>/rule/score.tsv`` (Nagura, Jetzinger),
``out/grid/{gtex,naguraA}/<set>/comp/score.tsv`` (GTEx, Nagura A) and
``resbench/results/calcomp/<set>/metrics.tsv`` (calibrated
simulations).

Usage: python build_manifest.py P4 REAL GRID CAL OUT_DIR

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import argparse
import re
from pathlib import Path

import pandas as pd

# Root of the benchmark on Garnatxa.
BENCH = "/home/adrianbe/tappas_bench"
# Folder of the materialized partitions on Garnatxa.
SETS_OUT = "/home/adrianbe/diuqc/calibration/sets"
# Procedures of the failure rule (P14), all with filterByExpr.
PROCEDURES = ("limma-F", "limma-Simes", "edgeR-F", "edgeR-Simes")
# Smallest number of replicates per condition (domain of the methods).
MIN_N = 3
# Families that only score the final cuts (P16).
HOLDOUT = ("dlpfc", "mbrain")
# Reads of every family.
READS = {"dlpfc": "long", "mbrain": "long", "nagura": "long",
         "jetzinger": "long", "cal_liver": "long", "cal_plac": "long",
         "gtex_lung": "short", "gtex_muscleskeletal": "short",
         "cal_gtex": "short"}
# Simulated families.
SIMULATED = ("cal_gtex", "cal_liver", "cal_plac")


def read_calls(path: Path, columns: list[str]) -> pd.DataFrame:
    """Per-set calls of one table without header.

    Args:
        path: Table with one row per set and procedure.
        columns: Names of its columns.

    Returns:
        The rows of the procedures of the failure rule.
    """
    table = pd.read_csv(path, sep="\t", header=None, names=columns)
    result = table[table["procedure"].isin(PROCEDURES)]

    return result


def grid_sets(path: Path) -> pd.DataFrame:
    """GTEx and Nagura A partitions of the grid at full depth.

    Args:
        path: Calls of the grid (family, set, procedure, calls).

    Returns:
        Rows with ``source``, ``set``, ``n``, ``procedure``, ``calls``.
    """
    table = read_calls(path, ["source", "set", "procedure", "calls"])
    table = table[table["set"].str.endswith("_x1")
                  & table["source"].isin(["gtex_lung",
                                          "gtex_muscleskeletal",
                                          "naguraA"])]
    pattern = re.compile(r"(?:_n|_null_)(\d+)_r")
    table = table.assign(n=table["set"].map(
        lambda s: int(pattern.search(s).group(1))))
    result = table

    return result


def set_rows(calls: pd.DataFrame) -> pd.DataFrame:
    """One row per set with its family, folder and failure.

    Args:
        calls: Rows with ``source``, ``set``, ``n``, ``procedure`` and
            ``calls`` of all the tables.

    Returns:
        Manifest plus ``parent`` and ``design_src`` for the sets to
        materialize (empty otherwise).

    Raises:
        ValueError: If a set lacks one of the procedures.
    """
    calls = calls[calls["n"] >= MIN_N]
    complete = calls.groupby("set")["procedure"].nunique()
    partial = complete.index[complete < len(PROCEDURES)]
    if len(partial) > 0:
        raise ValueError(f"Sets without all the procedures: "
                         f"{partial[:3].to_list()}")
    sets = calls.groupby(["source", "set"], as_index=False)["calls"].max()
    family = sets["source"].str.replace("_null", "", regex=False)
    family = family.str.replace(r"^mbrain_.*", "mbrain", regex=True)
    family = family.str.replace(r"^jetzinger_.*", "jetzinger", regex=True)
    family = family.str.replace(r"^naguraA$", "nagura", regex=True)
    family = family.str.replace(r"^(cal_[a-z]+)_.*", r"\1", regex=True)
    wp = f"{BENCH}/wp18eb"
    base = sets["set"].str.replace(r"_x1$", "", regex=True)
    set_dir = pd.Series(f"{wp}/sets_p4/", index=sets.index) + base
    parent = pd.Series("", index=sets.index)
    design_src = pd.Series("", index=sets.index)
    is_jetz = family == "jetzinger"
    set_dir[is_jetz] = f"{wp}/sets/" + base[is_jetz]
    is_gtex = family.str.startswith("gtex")
    set_dir[is_gtex] = f"{wp}/sets_grid/gtex/" + base[is_gtex]
    is_cal = family.str.startswith("cal_")
    set_dir[is_cal] = f"{wp}/sets_cal/" + base[is_cal]
    # Nagura partitions were drawn at run time: the folder links the
    # counts of the parent and takes the design the methods used.
    is_p8 = sets["source"] == "nagura"
    set_dir[is_p8] = f"{SETS_OUT}/" + base[is_p8]
    parent[is_p8] = f"{BENCH}/wp18/external/sets/nagura"
    design_src[is_p8] = (f"{wp}/out/p8_fbe/" + sets.loc[is_p8, "set"]
                         + "/rule/design.tsv")
    is_grid_a = sets["source"] == "naguraA"
    set_dir[is_grid_a] = f"{SETS_OUT}/" + base[is_grid_a]
    parent[is_grid_a] = f"{wp}/sets/nagura_a"
    design_src[is_grid_a] = (f"{wp}/out/grid/naguraA/"
                             + sets.loc[is_grid_a, "set"]
                             + "/comp/design.tsv")
    result = pd.DataFrame({
        "set_id": base, "set_dir": set_dir, "family": family,
        "reads": family.map(READS),
        "kind": family.isin(SIMULATED).map({True: "simulated",
                                            False: "real"}),
        "failed": sets["calls"] > 0, "holdout": family.isin(HOLDOUT),
        "parent": parent, "design_src": design_src})

    return result


def main() -> None:
    """Write manifest.tsv and materialize.tsv."""
    parser = argparse.ArgumentParser(description="Calibration manifest.")
    for name in ("p4", "real", "grid", "cal"):
        parser.add_argument(name, type=Path)
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()
    five = ["source", "set", "n", "procedure", "calls"]
    real = read_calls(args.real, five)
    real = real[real["source"] != "temra"]
    cal = read_calls(args.cal, five)
    cal = cal[~cal["source"].str.startswith("cal_def")]
    calls = pd.concat([read_calls(args.p4, five), real,
                       grid_sets(args.grid), cal])
    rows = set_rows(calls)
    if rows["reads"].isna().any():
        raise ValueError("Family without reads: "
                         f"{rows.loc[rows['reads'].isna(), 'family'][:3]}")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    rows.drop(columns=["parent", "design_src"]).to_csv(
        args.out_dir / "manifest.tsv", sep="\t", index=False)
    rows.loc[rows["parent"] != "", ["set_dir", "parent", "design_src"]
             ].to_csv(args.out_dir / "materialize.tsv", sep="\t",
                      index=False)
    print(rows.groupby(["family", "reads", "holdout"])["failed"].agg(
        ["size", "sum"]).to_string())


if __name__ == "__main__":
    main()
