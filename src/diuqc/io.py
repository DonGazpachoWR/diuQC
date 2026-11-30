"""
io.py

Input and output of diuqc. A dataset is a folder in the format of the
DIU benchmark (resbench): ``counts.tsv.gz`` (transcripts x samples,
index ``transcript``), ``design.tsv`` (``sample``, ``condition`` and
optional covariates, every other column being a covariate) and
``meta.tsv.gz`` (``transcript``, ``gene`` and optionally ``length``,
``structural_category`` and ``exons``). Bootstrap or Gibbs replicates
of the quantification are optional: one ``<sample>.tsv.gz`` per sample
(index ``transcript``, one column per replicate).

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

from dataclasses import dataclass
from pathlib import Path
from typing import TextIO

import pandas as pd

# Files of a dataset folder.
COUNTS_FILE = "counts.tsv.gz"
DESIGN_FILE = "design.tsv"
META_FILE = "meta.tsv.gz"
# Optional columns of meta.tsv.gz that some metrics use.
META_OPTIONAL = ("length", "structural_category", "exons")


@dataclass
class Dataset:
    """Counts, design and annotation of one dataset.

    Attributes:
        counts: Transcript counts, transcripts x samples (design order).
        design: One row per sample (index), ``condition`` and the
            covariates, all as text.
        meta: One row per transcript of the counts (index), ``gene``
            and the optional columns present in the file.
        bootstraps: Sample -> replicates (transcripts x replicates), or
            None without bootstraps.
    """

    counts: pd.DataFrame
    design: pd.DataFrame
    meta: pd.DataFrame
    bootstraps: dict[str, pd.DataFrame] | None = None

    @property
    def covariates(self) -> list[str]:
        """Columns of the design other than the condition."""
        result = [c for c in self.design.columns if c != "condition"]

        return result

    @property
    def gene_of(self) -> pd.Series:
        """Gene of every transcript of the counts."""
        result = self.meta["gene"]

        return result


def abrir_archivo(ruta: Path, modo: str) -> TextIO | None:
    """Open a text file and warn instead of failing.

    Args:
        ruta: Path of the file.
        modo: Mode of ``open`` ("r", "w"...).

    Returns:
        The open file, or None if it could not be opened.
    """
    archivo = None
    try:
        archivo = open(ruta, modo, encoding="utf-8")  # noqa: SIM115
    except OSError as error:
        print(f"Could not open {ruta}: {error}")

    return archivo


def cerrar_archivo(archivo: TextIO) -> bool:
    """Close a file and warn instead of failing.

    Args:
        archivo: File opened with ``abrir_archivo``.

    Returns:
        True if it was closed.
    """
    closed = True
    try:
        archivo.close()
    except OSError as error:
        print(f"Could not close {archivo.name}: {error}")
        closed = False

    return closed


def write_text(path: Path, text: str) -> None:
    """Write a text file.

    Args:
        path: Output path.
        text: Content.

    Raises:
        OSError: If the file cannot be opened.
    """
    handle = abrir_archivo(path, "w")
    if handle is None:
        raise OSError(f"Cannot write {path}")
    handle.write(text)
    cerrar_archivo(handle)


def read_bootstraps(boot_dir: Path, samples: list[str],
                    transcripts: pd.Index) -> dict[str, pd.DataFrame]:
    """Read the bootstrap replicates of every sample.

    Args:
        boot_dir: Folder with one ``<sample>.tsv.gz`` per sample.
        samples: Samples of the design.
        transcripts: Transcripts of the counts.

    Returns:
        Sample -> replicates, transcripts x replicates, in the order of
        the counts.

    Raises:
        FileNotFoundError: If a sample has no file.
        ValueError: If a file misses transcripts of the counts or has
            fewer than two replicates.
    """
    result = {}
    for sample in samples:
        path = boot_dir / f"{sample}.tsv.gz"
        if not path.is_file():
            raise FileNotFoundError(f"No bootstrap file {path}")
        table = pd.read_csv(path, sep="\t", index_col="transcript")
        if table.shape[1] < 2:
            raise ValueError(f"{path} needs at least two replicates")
        if table.index.get_indexer_for(transcripts).min() < 0:
            raise ValueError(f"{path} misses transcripts of the counts")
        result[sample] = table.loc[transcripts].astype(float)

    return result


def read_dataset(set_dir: Path, boot_dir: Path | None = None) -> Dataset:
    """Read and check one dataset folder.

    Args:
        set_dir: Folder with the three input files.
        boot_dir: Optional folder of bootstrap replicates.

    Returns:
        The dataset, with the counts in the order of the design.

    Raises:
        FileNotFoundError: If a file is missing.
        ValueError: If columns, samples or transcripts do not match, if
            a condition has a single sample or if a count is negative.
    """
    for name in (COUNTS_FILE, DESIGN_FILE, META_FILE):
        if not (set_dir / name).is_file():
            raise FileNotFoundError(f"Missing {set_dir / name}")
    counts = pd.read_csv(set_dir / COUNTS_FILE, sep="\t",
                         index_col="transcript")
    design = pd.read_csv(set_dir / DESIGN_FILE, sep="\t", dtype=str)
    meta = pd.read_csv(set_dir / META_FILE, sep="\t", dtype={
        "transcript": str, "gene": str, "structural_category": str})
    if not {"sample", "condition"} <= set(design.columns):
        raise ValueError("design.tsv needs the columns sample and "
                         "condition")
    if not {"transcript", "gene"} <= set(meta.columns):
        raise ValueError("meta.tsv.gz needs the columns transcript and "
                         "gene")
    if design["sample"].duplicated().any():
        raise ValueError("Repeated samples in design.tsv")
    if not design["sample"].isin(counts.columns).all():
        raise ValueError("Samples of design.tsv missing from the counts")
    if design["condition"].nunique() < 2:
        raise ValueError("design.tsv needs at least two conditions")
    sizes = design["condition"].value_counts()
    if sizes.min() < 2:
        raise ValueError(f"Conditions with a single sample: "
                         f"{sizes.index[sizes < 2].to_list()}")
    meta = meta.drop_duplicates("transcript").set_index("transcript")
    # A hash lookup: isin on Arrow strings is slow on large tables.
    if (meta.index.get_indexer_for(counts.index) < 0).any():
        raise ValueError("Transcripts of the counts without a gene in "
                         "meta.tsv.gz")
    design = design.set_index("sample")
    counts = counts[design.index.to_list()].astype(float)
    if (counts.to_numpy() < 0).any():
        raise ValueError("Negative counts in counts.tsv.gz")
    keep = ["gene"] + [c for c in META_OPTIONAL if c in meta.columns]
    boots = None
    if boot_dir is not None:
        boots = read_bootstraps(boot_dir, design.index.to_list(),
                                counts.index)
    result = Dataset(counts=counts, design=design,
                     meta=meta.loc[counts.index, keep], bootstraps=boots)

    return result
