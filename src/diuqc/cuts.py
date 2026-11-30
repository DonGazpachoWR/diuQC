"""
cuts.py

Calibration of the flag cuts on null splits (decisions of 30-11-2026).
Every null split of a real dataset, and every null set of a simulator,
is one reference set with a label: it fails when limma or edgeR with
their default filter make at least one call on it. For every metric
the failure rate is fitted against the metric by weighted isotonic
regression (each family weighs the same, whatever its number of
splits), in the direction (larger values worse or better) that
separates the classes best. The green cut is the last value where the
fitted rate is at most ``GREEN_RATE`` and the amber cut the last one
where it is at most ``AMBER_RATE``. A metric gets cuts only when its
predictions, fitted without the family of every set (leave one family
out), separate the classes with an AUC of at least ``MIN_AUC``. Cuts
are fitted per technology; a technology with fewer than
``MIN_FAMILIES`` families holding both classes uses the cuts fitted on
all the families. Held-out families (DLPFC and mbrain) never enter a
fit; they are scored at the end with the final cuts.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import numpy as np
import pandas as pd
from scipy import optimize

from diuqc.flags import INFO_ONLY, find_cut, flag_value

# Largest fitted failure rate of the green and amber zones.
GREEN_RATE = 0.10
AMBER_RATE = 0.50
# Smallest leave-one-family-out AUC of a metric to get cuts.
MIN_AUC = 0.6
# Smallest number of families with both classes to fit a technology
# on its own.
MIN_FAMILIES = 3
# Metrics with fixed cuts from the literature, never calibrated.
FIXED_METRICS = ("replicates_min", "cramer_v", "depth_confounding",
                 "n_outlier_samples", "dense_signal", "tie_excess")
# Columns of the table of sets.
SET_COLUMNS = ("set_id", "family", "reads", "kind", "failed", "holdout")


def collapse(features: pd.DataFrame) -> pd.DataFrame:
    """Largest and smallest value of every metric of every set.

    Scopes without outliers are left out; a metric measured in several
    conditions keeps its worst value, which is the largest or the
    smallest depending on the direction chosen later.

    Args:
        features: Rows of qc_features.tsv with a ``set_id`` column.

    Returns:
        One row per set and metric with ``high`` and ``low``.
    """
    rows = features[~features["scope"].str.contains("without")]
    rows = rows[~rows["metric"].isin(INFO_ONLY)]
    rows = rows[~rows["metric"].str.split(":").str[0].isin(FIXED_METRICS)]
    rows = rows[rows["metric"].str.split(":").str.len() == 1]
    rows = rows.dropna(subset=["value"])
    result = (rows.groupby(["set_id", "metric"])["value"]
              .agg(high="max", low="min").reset_index())

    return result


def family_weights(families: pd.Series) -> np.ndarray:
    """Weight of every set so that every family weighs the same.

    Args:
        families: Family of every set.

    Returns:
        1 / (sets of the family).
    """
    result = (1.0 / families.map(families.value_counts())).to_numpy()

    return result


def weighted_auc(score: np.ndarray, label: np.ndarray,
                 weight: np.ndarray) -> float:
    """Weighted area under the ROC curve.

    Args:
        score: Larger means more likely to fail.
        label: True for the sets that fail.
        weight: Weight of every set.

    Returns:
        AUC in [0, 1], NaN without both classes. Ties count one half.
    """
    pos, neg = label.astype(bool), ~label.astype(bool)
    if not pos.any() or not neg.any():
        auc = np.nan
    else:
        order = np.argsort(score, kind="stable")
        s, w, p = score[order], weight[order], pos[order]
        frame = pd.DataFrame({"s": s, "pos": w * p, "neg": w * ~p})
        grouped = frame.groupby("s", sort=True)[["pos", "neg"]].sum()
        neg_below = grouped["neg"].cumsum() - grouped["neg"]
        wins = (grouped["pos"] * (neg_below + 0.5 * grouped["neg"])).sum()
        auc = float(wins / (grouped["pos"].sum() * grouped["neg"].sum()))
    result = auc

    return result


def isotonic_fit(x: np.ndarray, label: np.ndarray, weight: np.ndarray
                 ) -> tuple[np.ndarray, np.ndarray]:
    """Increasing failure rate against a score.

    Args:
        x: Score (larger = worse).
        label: True for the sets that fail.
        weight: Weight of every set.

    Returns:
        Distinct scores in increasing order and the fitted rate at each.
    """
    frame = pd.DataFrame({"x": x, "yw": label * weight, "w": weight})
    grouped = frame.groupby("x", sort=True)[["yw", "w"]].sum()
    fitted = optimize.isotonic_regression(
        (grouped["yw"] / grouped["w"]).to_numpy(),
        weights=grouped["w"].to_numpy(), increasing=True).x
    result = (grouped.index.to_numpy(float), fitted)

    return result


def predict(xs: np.ndarray, rates: np.ndarray, x: np.ndarray
            ) -> np.ndarray:
    """Fitted failure rate of new scores (step function).

    Args:
        xs: Fitted scores.
        rates: Fitted rates.
        x: New scores.

    Returns:
        Rate of the largest fitted score not above every new score (the
        first rate below the fitted range).
    """
    index = np.searchsorted(xs, x, side="right") - 1
    result = rates[np.clip(index, 0, len(rates) - 1)]

    return result


def score_of(table: pd.DataFrame, direction: str) -> np.ndarray:
    """Score of every set for a direction (larger = worse).

    Args:
        table: Collapsed rows of one metric.
        direction: ``high`` or ``low``.

    Returns:
        The largest value, or minus the smallest one.
    """
    result = (table["high"].to_numpy(float) if direction == "high"
              else -table["low"].to_numpy(float))

    return result


def choose_direction(table: pd.DataFrame) -> str:
    """Direction that separates the failing sets best.

    Args:
        table: Collapsed rows of one metric with ``failed`` and
            ``weight``.

    Returns:
        ``high`` or ``low``.
    """
    label = table["failed"].to_numpy(bool)
    weight = table["weight"].to_numpy(float)
    aucs = {d: weighted_auc(score_of(table, d), label, weight)
            for d in ("high", "low")}
    result = "high" if aucs["high"] >= aucs["low"] else "low"

    return result


def fit_cuts(table: pd.DataFrame) -> dict:
    """Direction and cuts of one metric.

    Args:
        table: Collapsed rows of one metric with ``failed`` and
            ``weight``.

    Returns:
        ``direction``, ``green``, ``amber`` (in metric units; infinite
        when a zone is empty), and the fit (``xs``, ``rates``) on the
        score scale.
    """
    direction = choose_direction(table)
    xs, rates = isotonic_fit(score_of(table, direction),
                             table["failed"].to_numpy(float),
                             table["weight"].to_numpy(float))
    cuts = {}
    for name, level in (("green", GREEN_RATE), ("amber", AMBER_RATE)):
        inside = xs[rates <= level]
        score_cut = inside.max() if len(inside) else -np.inf
        cuts[name] = score_cut if direction == "high" else -score_cut
    result = {"direction": direction, "green": cuts["green"],
              "amber": cuts["amber"], "xs": xs, "rates": rates}

    return result


def labelled(collapsed: pd.DataFrame, sets: pd.DataFrame
             ) -> pd.DataFrame:
    """Collapsed metrics joined to the labels of their sets.

    Args:
        collapsed: Output of ``collapse``.
        sets: Table with ``SET_COLUMNS``.

    Returns:
        The rows with ``family``, ``reads``, ``kind``, ``failed`` and
        ``holdout``.
    """
    result = collapsed.merge(sets[list(SET_COLUMNS)], on="set_id",
                             how="inner")

    return result


def lofo_predictions(table: pd.DataFrame) -> np.ndarray:
    """Failure rate of every set fitted without its own family.

    Args:
        table: Labelled rows of one metric (fitting families only).

    Returns:
        Predicted rate of every row.
    """
    predicted = np.full(len(table), np.nan)
    for family in table["family"].unique():
        out = (table["family"] == family).to_numpy()
        train = table[~out].assign(weight=family_weights(
            table.loc[~out, "family"]))
        if train["failed"].nunique() == 2:
            fit = fit_cuts(train)
            predicted[out] = predict(fit["xs"], fit["rates"],
                                     score_of(table[out],
                                              fit["direction"]))
    result = predicted

    return result


def calibrate_metric(table: pd.DataFrame) -> dict | None:
    """Cuts of one metric on one pool of families.

    Args:
        table: Labelled rows of one metric (fitting families only).

    Returns:
        ``direction``, ``green``, ``amber``, ``auc`` (leave one family
        out) and ``n_ref`` (families), or None without both classes.
    """
    found = None
    if table["failed"].nunique() == 2:
        predicted = lofo_predictions(table)
        ok = ~np.isnan(predicted)
        auc = weighted_auc(predicted[ok], table["failed"].to_numpy(
            bool)[ok], family_weights(table.loc[ok, "family"]))
        fit = fit_cuts(table.assign(weight=family_weights(
            table["family"])))
        found = {"direction": fit["direction"], "green": fit["green"],
                 "amber": fit["amber"], "auc": auc,
                 "n_ref": int(table["family"].nunique())}
    result = found

    return result


def both_class_families(table: pd.DataFrame) -> int:
    """Number of families that hold failing and passing sets.

    Args:
        table: Labelled rows.

    Returns:
        The count.
    """
    classes = table.groupby("family")["failed"].nunique()
    result = int((classes == 2).sum())

    return result


def calibrate(features: pd.DataFrame, sets: pd.DataFrame
              ) -> pd.DataFrame:
    """Cuts of every metric and technology.

    Args:
        features: Rows of qc_features.tsv of all the sets, with
            ``set_id``.
        sets: Table with ``SET_COLUMNS``.

    Returns:
        Rows of thresholds.tsv (``metric``, ``reads``, ``direction``,
        ``green``, ``amber``, ``n_ref``, ``source``) plus ``auc``, for
        the metrics with AUC >= ``MIN_AUC``.
    """
    table = labelled(collapse(features), sets)
    table = table[~table["holdout"].astype(bool)]
    rows = []
    for metric, block in table.groupby("metric"):
        pooled = calibrate_metric(block)
        for reads in sorted(block["reads"].unique()):
            own = block[block["reads"] == reads]
            enough = both_class_families(own) >= MIN_FAMILIES
            fit = calibrate_metric(own) if enough else pooled
            source = (f"calibrated on {fit['n_ref']} {reads}-read "
                      f"families" if enough and fit is not None else
                      f"shared: {both_class_families(own)} {reads}-read "
                      f"families with both classes")
            if fit is not None and fit["auc"] >= MIN_AUC:
                rows.append({"metric": metric,
                             "reads": reads if enough else "all",
                             "direction": fit["direction"],
                             "green": fit["green"],
                             "amber": fit["amber"],
                             "n_ref": fit["n_ref"], "source": source,
                             "auc": round(fit["auc"], 3)})
    result = pd.DataFrame(rows).drop_duplicates(
        ["metric", "reads"]) if rows else pd.DataFrame(
        columns=["metric", "reads", "direction", "green", "amber",
                 "n_ref", "source", "auc"])

    return result


def set_flags(features: pd.DataFrame, cuts: pd.DataFrame,
              sets: pd.DataFrame) -> pd.DataFrame:
    """Number of red and amber calibrated flags of every set.

    Args:
        features: Rows of qc_features.tsv with ``set_id``.
        cuts: Calibrated cuts (output of ``calibrate``).
        sets: Table with ``SET_COLUMNS`` of the sets to flag.

    Returns:
        One row per set with ``n_red``, ``n_amber`` and the metrics in
        red (``red_metrics``).
    """
    table = labelled(collapse(features), sets)
    rows = []
    for set_id, block in table.groupby("set_id"):
        reads = block["reads"].iloc[0]
        red, amber = [], []
        for _, row in block.iterrows():
            cut = find_cut(cuts, row["metric"], reads)
            if cut is not None:
                value = row["high"] if cut["direction"] == "high" else (
                    row["low"])
                flag = flag_value(value, cut)
                if flag == "red":
                    red.append(row["metric"])
                elif flag == "amber":
                    amber.append(row["metric"])
        rows.append({"set_id": set_id, "n_red": len(red),
                     "n_amber": len(amber),
                     "red_metrics": ",".join(red)})
    result = pd.DataFrame(rows, columns=["set_id", "n_red", "n_amber",
                                         "red_metrics"])

    return result


def evaluate(features: pd.DataFrame, sets: pd.DataFrame) -> pd.DataFrame:
    """Flags of every set with cuts fitted without its family.

    Fitting families are scored leave one family out; held-out
    families with the cuts fitted on all the fitting families.

    Args:
        features: Rows of qc_features.tsv of all the sets, with
            ``set_id``.
        sets: Table with ``SET_COLUMNS``.

    Returns:
        One row per set with its labels, ``n_red``, ``n_amber``,
        ``red_metrics`` and ``scored_by`` (``lofo`` or ``final``).
    """
    holdout = sets["holdout"].astype(bool)
    parts = []
    for family in sets.loc[~holdout, "family"].unique():
        train = sets[(sets["family"] != family) & ~holdout]
        cuts = calibrate(features[features["set_id"].isin(
            train["set_id"])], train)
        test = sets[sets["family"] == family]
        parts.append(set_flags(features, cuts, test).assign(
            scored_by="lofo"))
    final = calibrate(features, sets)
    parts.append(set_flags(features, final, sets[holdout]).assign(
        scored_by="final"))
    result = sets.merge(pd.concat(parts), on="set_id", how="left")

    return result


def summarize(evaluation: pd.DataFrame) -> pd.DataFrame:
    """Sensitivity and specificity of the flags.

    Args:
        evaluation: Output of ``evaluate``.

    Returns:
        One row per technology, scoring and rule (``red``: any red
        flag; ``red_or_amber``) with ``sensitivity``, ``specificity``,
        ``failed`` and ``passed`` (numbers of sets).
    """
    rows = []
    for (reads, scored), block in evaluation.groupby(["reads",
                                                      "scored_by"]):
        failed = block["failed"].astype(bool)
        for rule, predicted in (("red", block["n_red"] > 0),
                                ("red_or_amber", (block["n_red"]
                                                  + block["n_amber"]) > 0)):
            rows.append({
                "reads": reads, "scored_by": scored, "rule": rule,
                "sensitivity": (predicted[failed].mean()
                                if failed.any() else np.nan),
                "specificity": ((~predicted[~failed]).mean()
                                if (~failed).any() else np.nan),
                "failed": int(failed.sum()),
                "passed": int((~failed).sum())})
    result = pd.DataFrame(rows)

    return result
