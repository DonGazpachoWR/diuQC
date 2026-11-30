"""
make_data.py

Build the generated part of the diuQC website from one commit of the
package: the example reports (diuQC run on two public null partitions,
each without its own family in the references), the tiles and
findings of those reports, the reference panel of the metrics shown in
the explorer, the figures of the reading guide split into their
expected and warning-sign halves, and ``assets/data/site-data.js``,
which the page reads.

Usage: python make_data.py --site SITE_DIR --commit SHA
    (with the package of that commit on PYTHONPATH and
    MPLBACKEND=Agg; ``build.sh`` sets both)

Version: 1.0
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import argparse
import json
import shutil
import subprocess
import sys
import tarfile
from datetime import date
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

import diuqc
from diuqc import guide, report
from diuqc.findings import all_findings
from diuqc.flags import load_references
from diuqc.glossary import MODULE_TITLES, describe
from diuqc.plots import STATIC_STYLE

# Example datasets: key, input folder, family in the references and
# the description shown on the page.
EXAMPLES = (
    {"key": "dlpfc", "folder": "dlpfc_null_n5_r5", "family": "dlpfc",
     "title": "Human prefrontal cortex",
     "platform": "PacBio Sequel II, Iso-Seq (SQANTI3 FL counts)",
     "source": "GEO GSE282551",
     "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?"
            "acc=GSE282551",
     "story": "Ten donors of one diagnostic group split at random into "
              "two groups of five, so no real difference exists. The "
              "samples come from three processing lots."},
    {"key": "mbrain", "folder": "mbrain_cerebellum_null_n5_r5",
     "family": "mbrain", "title": "Mouse cerebellum",
     "platform": "Oxford Nanopore GridION, cDNA",
     "source": "GEO GSE246705",
     "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?"
            "acc=GSE246705",
     "story": "The cerebellum of ten mice split at random into two "
              "groups of five, so no real difference exists. The "
              "quantifier tied many isoform pairs."},
)
# Metrics of the reference explorer, in the order of the report.
EXPLORER_METRICS = ("saturation_75", "universe_mean1", "depth_q50",
                    "rho_q50_d1", "disp_outlier_share", "pc1_excess",
                    "loo_top", "bimodal_share", "tie_genes",
                    "null_excess", "sigma_max")
# Significant digits kept for the reference values (the dots of the
# chart) and for the values of the examples (shown as text).
DIGITS = 4
EXACT_DIGITS = 8
# Resolution of the guide figures on the page.
GUIDE_DPI = 150


def run_example(example: dict, examples_dir: Path, site: Path) -> Path:
    """Run diuQC on one example and publish its outputs.

    Args:
        example: Entry of ``EXAMPLES``.
        examples_dir: Folder with the example inputs.
        site: Root of the website.

    Returns:
        Folder of the published report.

    Raises:
        subprocess.CalledProcessError: If diuQC fails.
    """
    out_dir = site / "reports" / example["key"]
    if out_dir.exists():
        shutil.rmtree(out_dir)
    command = [sys.executable, "-c",
               ("import sys; from diuqc.cli import main; "
                "sys.argv[0] = 'diuqc'; main()"),
               str(examples_dir / example["folder"]), str(out_dir),
               "--reads", "long", "--exclude-family", example["family"]]
    subprocess.run(command, check=True, capture_output=True)
    result = out_dir

    return result


def pack_example(example: dict, examples_dir: Path, site: Path) -> str:
    """Pack the input folder of an example for download.

    Args:
        example: Entry of ``EXAMPLES``.
        examples_dir: Folder with the example inputs.
        site: Root of the website.

    Returns:
        Path of the archive relative to the site.
    """
    relative = f"examples/{example['folder']}.tar.gz"
    target = site / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(target, "w:gz") as archive:
        archive.add(examples_dir / example["folder"],
                    arcname=example["folder"])
    result = relative

    return result


def tiles_of(features: pd.DataFrame, n_partitions: int) -> dict:
    """Tiles and findings of a report, as on its first screen.

    Args:
        features: Rows of ``qc_features.tsv``.
        n_partitions: Reference partitions of the technology.

    Returns:
        ``tiles`` (one per module) and ``findings``.
    """
    rows = features[~features["scope"].str.contains("without")]
    findings = all_findings(features, "long", n_partitions)
    tiles = []
    for module, title in MODULE_TITLES.items():
        status = report.module_status(rows, findings, module)
        name, value = report.headline(rows, module, ("A", "B"))
        tiles.append({"module": module, "title": title,
                      "status": status, "metric": name, "value": value,
                      "line": report.module_line(findings, module,
                                                 status)})
    result = {"tiles": tiles,
              "findings": [{"level": f.level, "title": f.title,
                            "evidence": f.evidence, "meaning": f.meaning,
                            "action": f.action, "module": f.module}
                           for f in findings]}

    return result


def explorer_values(features: pd.DataFrame) -> dict[str, list[dict]]:
    """Values of the explorer metrics in one example.

    Args:
        features: Rows of ``qc_features.tsv``.

    Returns:
        Metric -> list of ``scope`` and ``value``.
    """
    rows = features[features["metric"].isin(EXPLORER_METRICS)
                    & ~features["scope"].str.contains("without")]
    rows = rows.dropna(subset=["value"])
    result = {metric: [{"scope": s, "value": round_value(v, EXACT_DIGITS)}
                       for s, v in zip(block["scope"], block["value"],
                                       strict=True)]
              for metric, block in rows.groupby("metric")}

    return result


def round_value(value: float, digits: int = DIGITS) -> float:
    """Round a value to a number of significant digits.

    Args:
        value: Any finite number.
        digits: Significant digits kept.

    Returns:
        The rounded number.
    """
    result = float(f"{value:.{digits}g}")

    return result


def reference_panel(references: pd.DataFrame) -> dict:
    """Values of the explorer metrics per technology and family.

    Args:
        references: Output of ``load_references``.

    Returns:
        ``metrics`` (name, what it measures, module, kind of scope)
        and, per technology, the number of partitions and the values
        of every metric per family.
    """
    rows = references[references["metric"].isin(EXPLORER_METRICS)]
    rows = rows.dropna(subset=["value"])
    metrics = []
    for metric in EXPLORER_METRICS:
        entry = describe(metric)
        kinds = rows.loc[rows["metric"] == metric, "scope"].unique()
        metrics.append({"key": metric, "name": entry.name,
                        "measures": entry.measures,
                        "scope": str(kinds[0]) if len(kinds) else ""})
    panel = {}
    for reads, block in rows.groupby("reads"):
        values = {}
        for (metric, family), part in block.groupby(["metric", "family"]):
            values.setdefault(metric, {})[family] = sorted(
                round_value(v) for v in part["value"])
        panel[reads] = {
            "partitions": int(references.loc[references["reads"] == reads,
                                             "dataset"].nunique()),
            "families": sorted(block["family"].unique()),
            "values": values}
    result = {"metrics": metrics, "panel": panel}

    return result


def split_figure(fig: plt.Figure, stem: Path) -> tuple[str, str]:
    """Save the two columns of a guide figure as two images.

    Args:
        fig: Figure with an expected and a warning-sign column.
        stem: Path without extension; ``-good.png`` and ``-bad.png``
            are added.

    Returns:
        File names of the expected and the warning-sign image.
    """
    full = stem.with_suffix(".tmp.png")
    fig.savefig(full, dpi=GUIDE_DPI, facecolor="white")
    plt.close(fig)
    with Image.open(full) as image:
        width, height = image.size
        names = []
        for suffix, box in (("good", (0, 0, width // 2, height)),
                            ("bad", (width // 2, 0, width, height))):
            path = stem.parent / f"{stem.name}-{suffix}.png"
            image.crop(box).convert("P", palette=Image.ADAPTIVE).save(
                path, optimize=True)
            names.append(path.name)
    full.unlink()
    result = (names[0], names[1])

    return result


def guide_data(site: Path) -> list[dict]:
    """Chapters of the reading guide with their split figures.

    Args:
        site: Root of the website.

    Returns:
        One entry per chapter with its plain-words text and examples.
    """
    folder = site / "assets" / "img" / "guide"
    if folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True)
    rng = np.random.default_rng(guide.SEED)
    out = []
    with plt.rc_context(STATIC_STYLE):
        for chapter in guide.chapters():
            examples = []
            for i, example in enumerate(chapter.examples):
                good, bad = split_figure(example.draw(rng),
                                         folder / f"{chapter.anchor}-{i}")
                examples.append({"title": example.title,
                                 "good": example.good, "bad": example.bad,
                                 "action": example.action,
                                 "imgGood": f"assets/img/guide/{good}",
                                 "imgBad": f"assets/img/guide/{bad}"})
            out.append({"anchor": chapter.anchor, "title": chapter.title,
                        "plain": chapter.plain, "intro": chapter.intro,
                        "examples": examples})
    result = out

    return result


def example_entry(example: dict, examples_dir: Path, site: Path) -> dict:
    """Run, pack and summarise one example.

    Args:
        example: Entry of ``EXAMPLES``.
        examples_dir: Folder with the example inputs.
        site: Root of the website.

    Returns:
        The description, paths, tiles, findings and explorer values of
        the example.
    """
    out_dir = run_example(example, examples_dir, site)
    features = pd.read_csv(out_dir / "qc_features.tsv", sep="\t")
    references = load_references(exclude_family=example["family"])
    n_partitions = int(references.loc[references["reads"] == "long",
                                      "dataset"].nunique())
    design = pd.read_csv(examples_dir / example["folder"] / "design.tsv",
                         sep="\t")
    flags = features["flag"].value_counts()
    entry = {key: example[key] for key in ("key", "family", "title",
                                           "platform", "source", "url",
                                           "story")}
    entry.update(
        name=example["folder"], reads="long",
        samples=len(design),
        covariates=[c for c in design.columns
                    if c not in ("sample", "condition")],
        partitions=n_partitions,
        red=int(flags.get("red", 0)), amber=int(flags.get("amber", 0)),
        report=f"reports/{example['key']}/qc_report.html",
        markdown=f"reports/{example['key']}/qc_report.md",
        features=f"reports/{example['key']}/qc_features.tsv",
        download=pack_example(example, examples_dir, site),
        shot=f"assets/img/shots/{example['key']}.webp",
        values=explorer_values(features), **tiles_of(features,
                                                     n_partitions))
    result = entry

    return result


def build(site: Path, commit: str) -> dict:
    """Build every generated file of the website.

    Args:
        site: Root of the website.
        commit: Short hash of the commit of the package.

    Returns:
        The data written to ``site-data.js``.
    """
    examples_dir = site / "_build" / "examples"
    data = {"version": diuqc.__version__, "commit": commit,
            "built": date.today().isoformat(),
            "modules": [{"key": k, "title": t}
                        for k, t in MODULE_TITLES.items()],
            "examples": [example_entry(e, examples_dir, site)
                         for e in EXAMPLES],
            "reference": reference_panel(load_references()),
            "guide": guide_data(site)}
    guide_dir = site / "guide"
    guide_dir.mkdir(exist_ok=True)
    shutil.copy(site / "reports" / EXAMPLES[0]["key"] / "qc_guide.html",
                guide_dir / "index.html")
    target = site / "assets" / "data" / "site-data.js"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("window.DIUQC_SITE = "
                      + json.dumps(data, separators=(",", ":"))
                      + ";\n", encoding="utf-8")
    result = data

    return result


def main() -> None:
    """Build the generated part of the website."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[3])
    parser.add_argument("--site", type=Path, required=True,
                        help="root of the website")
    parser.add_argument("--commit", required=True,
                        help="short hash of the package commit")
    args = parser.parse_args()
    if not (args.site / "_build" / "examples").is_dir():
        parser.error(f"{args.site}/_build/examples does not exist")
    data = build(args.site, args.commit)
    print(f"site data: {len(data['examples'])} examples, "
          f"{len(data['guide'])} guide chapters, diuQC "
          f"{data['version']} ({data['commit']})")


if __name__ == "__main__":
    main()
