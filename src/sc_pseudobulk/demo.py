from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False
import numpy as np
import yaml

from .core import differential_expression, simulate_counts

WATERMARK = "SYNTHETIC BENCHMARK — NOT SCIENTIFICALLY VALID"


def _watermark(fig: plt.Figure) -> None:
    fig.text(0.5, 0.015, WATERMARK, ha="center", fontsize=8, alpha=0.55)


def run(config_path: Path, output_dir: Path) -> None:
    cfg = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    output_dir.mkdir(parents=True, exist_ok=True)
    d = cfg["data"]
    data = simulate_counts(
        donors_per_condition=int(d["donors_per_condition"]),
        cells_per_donor=int(d["cells_per_donor"]),
        genes=int(d["genes"]),
        true_de_genes=int(d["true_de_genes"]),
        seed=int(d["seed"]),
    )
    table, aggregates = differential_expression(data, partitions_per_donor=int(d["partitions_per_donor"]))
    a = cfg["analysis"]
    significant = (table["q_value"] < float(a["fdr"])) & (table["log2fc"].abs() >= float(a["minimum_abs_log2fc"]))

    fig, ax = plt.subplots(figsize=(6.5, 4.7), constrained_layout=True)
    y = -np.log10(np.maximum(table["q_value"].to_numpy(), 1e-300))
    ax.scatter(table.loc[~significant, "log2fc"], y[~significant], s=18, alpha=0.55, label="not selected")
    ax.scatter(table.loc[significant, "log2fc"], y[significant], s=28, alpha=0.85, label="selected")
    ax.axvline(float(a["minimum_abs_log2fc"]), linestyle="--", linewidth=1.0)
    ax.axvline(-float(a["minimum_abs_log2fc"]), linestyle="--", linewidth=1.0)
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10(q)")
    ax.set_title("伪总体差异表达火山图")
    ax.legend()
    ax.grid(True, alpha=0.2)
    _watermark(fig)
    fig.savefig(output_dir / "volcano.png", dpi=int(cfg["output"]["dpi"]))
    plt.close(fig)

    top = table.head(16)["gene"].tolist()
    matrix = aggregates.pivot_table(index="donor", values=top, aggfunc="mean").to_numpy()
    matrix = (matrix - matrix.mean(axis=0)) / np.maximum(matrix.std(axis=0), 1e-12)
    fig, ax = plt.subplots(figsize=(8.0, 4.4), constrained_layout=True)
    image = ax.imshow(matrix, aspect="auto", cmap="coolwarm")
    ax.set_xlabel("top-ranked genes")
    ax.set_ylabel("donor")
    ax.set_title("供者层表达摘要")
    ax.set_xticks(np.arange(len(top)), top, rotation=90, fontsize=7)
    fig.colorbar(image, ax=ax, label="z score")
    _watermark(fig)
    fig.savefig(output_dir / "donor_heatmap.png", dpi=int(cfg["output"]["dpi"]))
    plt.close(fig)

    table.to_csv(output_dir / "de_table.csv", index=False)
    metrics = {
        "benchmark_only": True,
        "scientifically_valid": False,
        "cells": int(data.counts.shape[0]),
        "genes": int(data.counts.shape[1]),
        "biological_donors": int(np.unique(data.donor).size),
        "pseudo_aggregate_rows": int(aggregates.shape[0]),
        "selected_genes": int(significant.sum()),
        "generator_true_de_genes": int(d["true_de_genes"]),
        "watermark": WATERMARK,
    }
    (output_dir / "metrics.json").write_text(json.dumps(metrics, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
