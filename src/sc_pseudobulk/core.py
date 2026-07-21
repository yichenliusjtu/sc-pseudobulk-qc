from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


@dataclass(frozen=True)
class SingleCellData:
    counts: np.ndarray
    donor: np.ndarray
    condition: np.ndarray
    gene_names: list[str]


def simulate_counts(
    *,
    donors_per_condition: int,
    cells_per_donor: int,
    genes: int,
    true_de_genes: int,
    seed: int,
) -> SingleCellData:
    rng = np.random.default_rng(seed)
    total_donors = donors_per_condition * 2
    baseline = rng.normal(2.2, 0.55, size=genes)
    donor_effect = rng.normal(0.0, 0.48, size=(total_donors, genes))
    condition = np.repeat([0, 1], donors_per_condition)
    de = np.zeros(genes)
    de[:true_de_genes] = rng.normal(0.65, 0.12, size=true_de_genes)

    all_counts: list[np.ndarray] = []
    donor_ids: list[int] = []
    conditions: list[int] = []
    for donor in range(total_donors):
        depth = rng.lognormal(0.0, 0.35, size=cells_per_donor)
        cell_state = rng.normal(0.0, 0.25, size=(cells_per_donor, genes))
        log_mu = baseline + donor_effect[donor] + condition[donor] * de + cell_state
        mu = np.exp(log_mu) * depth[:, None]
        counts = rng.poisson(mu).astype(float)
        all_counts.append(counts)
        donor_ids.extend([donor] * cells_per_donor)
        conditions.extend([int(condition[donor])] * cells_per_donor)
    return SingleCellData(
        counts=np.vstack(all_counts),
        donor=np.asarray(donor_ids),
        condition=np.asarray(conditions),
        gene_names=[f"G{idx:03d}" for idx in range(genes)],
    )


def _bh_adjust(p_values: np.ndarray) -> np.ndarray:
    order = np.argsort(p_values)
    ranked = p_values[order]
    q = ranked * p_values.size / np.arange(1, p_values.size + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    result = np.empty_like(q)
    result[order] = np.clip(q, 0.0, 1.0)
    return result


def differential_expression(data: SingleCellData, *, partitions_per_donor: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    library = np.maximum(data.counts.sum(axis=1, keepdims=True), 1.0)
    normalized = np.log1p(data.counts / library * 1.0e4)
    frames: list[pd.DataFrame] = []
    for donor in np.unique(data.donor):
        idx = np.flatnonzero(data.donor == donor)
        for partition in range(partitions_per_donor):
            chosen = idx[np.arange(idx.size) % partitions_per_donor == partition]
            row = normalized[chosen].mean(axis=0)
            frame = pd.DataFrame([row], columns=data.gene_names)
            frame.insert(0, "partition", partition)
            frame.insert(0, "condition", int(data.condition[chosen[0]]))
            frame.insert(0, "donor", int(donor))
            frames.append(frame)
    aggregates = pd.concat(frames, ignore_index=True)

    group0 = aggregates.loc[aggregates["condition"] == 0, data.gene_names].to_numpy()
    group1 = aggregates.loc[aggregates["condition"] == 1, data.gene_names].to_numpy()
    stat, p_value = ttest_ind(group1, group0, axis=0, equal_var=False)
    mean0 = group0.mean(axis=0)
    mean1 = group1.mean(axis=0)
    log2fc = (mean1 - mean0) / np.log(2.0)
    q_value = _bh_adjust(np.asarray(p_value))
    table = pd.DataFrame(
        {
            "gene": data.gene_names,
            "log2fc": log2fc,
            "t_statistic": stat,
            "p_value": p_value,
            "q_value": q_value,
        }
    ).sort_values("q_value", ignore_index=True)
    return table, aggregates
