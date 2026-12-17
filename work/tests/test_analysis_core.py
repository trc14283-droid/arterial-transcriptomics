import numpy as np
import pandas as pd

from work.scripts.analysis_core import bh_fdr, collapse_duplicate_symbols, dersimonian_laird, fit_ols_matrix, score_modules


def test_bh_fdr_is_monotone_in_pvalue_order():
    p = np.array([0.04, 0.001, 0.02, 0.8])
    q = bh_fdr(p)
    order = np.argsort(p)
    assert np.all(np.diff(q[order]) >= 0)
    assert np.all((q >= 0) & (q <= 1))


def test_fit_ols_matrix_recovers_positive_group_effect():
    group = np.array([0, 0, 0, 1, 1, 1], dtype=float)
    design = np.column_stack([np.ones(6), group])
    expression = np.column_stack([group * 2 + np.array([0, .1, -.1, 0, .1, -.1]), np.arange(6)])
    result = fit_ols_matrix(expression, design, coefficient=1)
    assert result.loc[0, "beta"] > 1.5
    assert result.loc[0, "pvalue"] < 0.01


def test_score_modules_uses_only_overlapping_unique_genes():
    expr = pd.DataFrame({"A": [1, 2, 3], "B": [3, 2, 1], "C": [1, 1, 1]}, index=["s1", "s2", "s3"])
    scores, coverage = score_modules(expr, {"m": ["A", "A", "B"], "missing": ["X"]})
    assert scores.columns.tolist() == ["m"]
    assert coverage.loc["m", "overlap_n"] == 2
    assert np.allclose(scores["m"].mean(), 0, atol=1e-8)


def test_dersimonian_laird_returns_finite_summary():
    result = dersimonian_laird(np.array([0.5, 0.8]), np.array([0.2, 0.25]))
    assert 0.5 <= result["effect"] <= 0.8
    assert result["tau2"] >= 0
    assert 0 <= result["pvalue"] <= 1



def test_collapse_duplicate_symbols_produces_unique_gene_index():
    frame = pd.DataFrame({'gene': ['A', 'A', 'B'], 'artery': [1.0, 3.0, 4.0]})
    result = collapse_duplicate_symbols(frame, 'gene', ['artery'])
    assert result.index.is_unique
    assert result.loc['A', 'artery'] == 2.0

