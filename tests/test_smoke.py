from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sc_pseudobulk.core import differential_expression, simulate_counts


def test_de_table_has_expected_columns() -> None:
    data = simulate_counts(donors_per_condition=3, cells_per_donor=40, genes=30, true_de_genes=3, seed=4)
    table, aggregates = differential_expression(data, partitions_per_donor=4)
    assert {"gene", "log2fc", "p_value", "q_value"}.issubset(table.columns)
    assert aggregates["donor"].nunique() == 6
    assert table.shape[0] == 30
