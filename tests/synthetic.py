"""
synthetic.py

Synthetic isoform counts for the tests of diuQC: genes with two to four
isoforms whose usage follows a Dirichlet-multinomial with a chosen
overdispersion, and optional artefacts (an outlier sample, tied
isoforms, a hidden batch within the conditions, sQTL-like clusters,
dense differential usage between the conditions).

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

from pathlib import Path

import numpy as np
import pandas as pd


def simulate(n_per_group: int = 6, n_genes: int = 800, rho: float = 0.0,
             outlier: bool = False, ties: float = 0.0,
             batch: float = 0.0, bimodal: float = 0.0,
             dense: float = 0.0, seed: int = 0) -> dict:
    """Simulate counts, design and annotation.

    Args:
        n_per_group: Replicates of each of the conditions A and B.
        n_genes: Number of genes.
        rho: Dirichlet-multinomial overdispersion (0 = multinomial).
        outlier: Give the first sample of A random usage.
        ties: Share of genes whose first two isoforms get equal counts.
        batch: Usage shift of a hidden batch (half of every condition).
        bimodal: Share of genes with two usage clusters in every
            condition.
        dense: Share of genes with a small usage change between
            conditions (a Dirichlet draw around the base usage).
        seed: Random seed.

    Returns:
        ``counts`` (transcripts x samples), ``design`` and ``meta``.
    """
    rng = np.random.default_rng(seed)
    samples = [f"A{i}" for i in range(n_per_group)] + [
        f"B{i}" for i in range(n_per_group)]
    n = len(samples)
    in_batch = np.tile(np.arange(n_per_group) % 2, 2).astype(bool)
    rows, names, genes = [], [], []
    for g in range(n_genes):
        k = int(rng.integers(2, 5))
        base = rng.dirichlet(np.full(k, 2.0))
        props = np.tile(base, (n, 1))
        if g < dense * n_genes:
            props[n_per_group:] = rng.dirichlet(base * 40 + 0.5)
        if batch > 0 and g % 2 == 0:
            shift = np.zeros(k)
            shift[0], shift[1] = batch, -batch
            props[in_batch] = np.clip(props[in_batch] + shift, 0.02, None)
        if g < bimodal * n_genes:
            other = np.roll(base, 1)
            carriers = rng.permutation(n)[: n // 2]
            props[carriers] = other
        if outlier:
            props[0] = rng.dirichlet(np.full(k, 1.0))
        props = props / props.sum(axis=1, keepdims=True)
        totals = rng.negative_binomial(5, 5 / (5 + rng.uniform(20, 600)),
                                       size=n) + 5
        block = np.zeros((k, n))
        for j in range(n):
            p = props[j]
            if rho > 0:
                p = rng.dirichlet(p * (1 - rho) / rho)
            block[:, j] = rng.multinomial(totals[j], p)
        if g < ties * n_genes:
            block[1] = block[0]
        rows.append(block)
        names += [f"g{g}.t{i}" for i in range(k)]
        genes += [f"g{g}"] * k
    counts = pd.DataFrame(np.vstack(rows), index=pd.Index(
        names, name="transcript"), columns=samples)
    design = pd.DataFrame({"sample": samples,
                           "condition": ["A"] * n_per_group
                           + ["B"] * n_per_group,
                           "lot": np.where(in_batch, "L1", "L2")})
    meta = pd.DataFrame({"transcript": names, "gene": genes,
                         "length": rng.integers(300, 4000, len(names))})
    result = {"counts": counts, "design": design, "meta": meta}

    return result


def write(data: dict, folder: Path) -> Path:
    """Write a simulated dataset in the resbench format.

    Args:
        data: Output of ``simulate``.
        folder: Destination folder (created).

    Returns:
        The folder.
    """
    folder.mkdir(parents=True, exist_ok=True)
    data["counts"].to_csv(folder / "counts.tsv.gz", sep="\t")
    data["design"].to_csv(folder / "design.tsv", sep="\t", index=False)
    data["meta"].to_csv(folder / "meta.tsv.gz", sep="\t", index=False)
    result = folder

    return result
