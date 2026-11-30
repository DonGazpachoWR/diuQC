"""
conftest.py

Shared fixtures of the tests of diuqc: datasets built in memory from
the synthetic simulator.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import pytest
from synthetic import simulate

from diuqc.io import Dataset
from diuqc.pipeline import QcResult, run_qc


def to_dataset(data: dict) -> Dataset:
    """Dataset object from the output of ``simulate``.

    Args:
        data: Simulated counts, design and annotation.

    Returns:
        The dataset, as ``read_dataset`` would build it.
    """
    meta = data["meta"].set_index("transcript")
    result = Dataset(counts=data["counts"].astype(float),
                     design=data["design"].set_index("sample"),
                     meta=meta[["gene", "length"]])

    return result


def qc_of(**kwargs: object) -> QcResult:
    """Run the QC on a simulated dataset.

    Args:
        **kwargs: Arguments of ``simulate``.

    Returns:
        The result of the QC (short reads).
    """
    result = run_qc(to_dataset(simulate(**kwargs)), "short")

    return result


def value_of(result: QcResult, metric: str, scope: str) -> float:
    """Value of one metric row.

    Args:
        result: Result of the QC.
        metric: Metric name.
        scope: Scope label.

    Returns:
        The value.
    """
    rows = result.features
    match = rows[(rows["metric"] == metric) & (rows["scope"] == scope)]
    value = float(match["value"].iloc[0])

    return value


@pytest.fixture(scope="session")
def clean() -> QcResult:
    """QC of a dataset without artefacts."""
    result = qc_of(seed=1)

    return result


@pytest.fixture(scope="session")
def messy() -> QcResult:
    """QC of a dataset with every artefact."""
    result = qc_of(rho=0.05, outlier=True, ties=0.3, batch=0.25,
                   bimodal=0.2, seed=2)

    return result
