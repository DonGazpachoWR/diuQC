"""
test_cli.py

End-to-end run of the command line and checks of the input files.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import sys

import pandas as pd
import pytest
from synthetic import simulate, write

from diuqc import cli
from diuqc.io import read_dataset


def test_cli_writes_every_output(tmp_path, monkeypatch) -> None:
    set_dir = write(simulate(n_genes=300, outlier=True), tmp_path / "set")
    out_dir = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["diuqc", str(set_dir),
                                      str(out_dir), "--reads", "long"])
    cli.main()
    for name in ("qc_features.tsv", "qc_samples.tsv", "qc_report.md",
                 "qc_report.html"):
        assert (out_dir / name).is_file()
    assert len(list((out_dir / "qc_plots").glob("*.png"))) == 7
    features = pd.read_csv(out_dir / "qc_features.tsv", sep="\t")
    assert set(features["flag"]) <= {"green", "amber", "red", "info",
                                     "grey"}
    html = (out_dir / "qc_report.html").read_text(encoding="utf-8")
    assert "plotly" in html
    assert "<script src=" not in html
    samples = pd.read_csv(out_dir / "qc_samples.tsv", sep="\t")
    assert samples["outlier"].sum() == 1


def test_contrast_needs_two_conditions() -> None:
    assert cli.parse_contrast("A, B") == ("A", "B")
    with pytest.raises(Exception, match="two different"):
        cli.parse_contrast("A")


def test_missing_design_column(tmp_path) -> None:
    data = simulate(n_genes=50)
    data["design"] = data["design"].drop(columns="condition")
    set_dir = write(data, tmp_path / "set")
    with pytest.raises(ValueError, match="condition"):
        read_dataset(set_dir)


def test_transcripts_without_gene(tmp_path) -> None:
    data = simulate(n_genes=50)
    data["meta"] = data["meta"].iloc[1:]
    set_dir = write(data, tmp_path / "set")
    with pytest.raises(ValueError, match="without a gene"):
        read_dataset(set_dir)
