"""
test_cli.py

End-to-end run of the command line and checks of the input files.

Version: 0.2
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import re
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
                 "qc_report.html", "qc_guide.html"):
        assert (out_dir / name).is_file()
    assert len(list((out_dir / "qc_plots").glob("*.png"))) == 11
    features = pd.read_csv(out_dir / "qc_features.tsv", sep="\t")
    assert set(features["flag"]) <= {"green", "amber", "red", "info",
                                     "grey"}
    html = (out_dir / "qc_report.html").read_text(encoding="utf-8")
    assert "plotly" in html
    assert "<script src=" not in html
    samples = pd.read_csv(out_dir / "qc_samples.tsv", sep="\t")
    assert samples["outlier"].sum() == 1


def test_help_buttons_open_guide_panels_in_report(tmp_path,
                                                    monkeypatch) -> None:
    set_dir = write(simulate(n_genes=200), tmp_path / "set")
    out_dir = tmp_path / "out"
    monkeypatch.setattr(sys, "argv", ["diuqc", str(set_dir),
                                      str(out_dir), "--reads", "short"])
    cli.main()
    report = (out_dir / "qc_report.html").read_text(encoding="utf-8")
    guide = (out_dir / "qc_guide.html").read_text(encoding="utf-8")
    # The guide must travel inside the report: sandboxed browsers only
    # read the file that was opened.
    targets = set(re.findall(r"class='help' href='#(guide-[\w-]+)'",
                             report))
    panels = set(re.findall(r"class='gpanel' id='([\w-]+)'", report))
    sections = set(re.findall(r"<section id='([\w-]+)'", guide))
    assert len(targets) >= 9
    assert targets <= panels
    assert {f"guide-{s}" for s in sections} == panels
    assert "qc_guide.html#" not in report
    assert "Differential Isoform Usage Quality Control" in report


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
