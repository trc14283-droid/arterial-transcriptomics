from __future__ import annotations

import gzip
import io
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def bh_fdr(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan)
    valid = np.isfinite(p)
    pv = p[valid]
    if not pv.size:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    restored = np.empty_like(adjusted)
    restored[order] = np.clip(adjusted, 0, 1)
    out[valid] = restored
    return out


def fit_ols_matrix(expression: np.ndarray, design: np.ndarray, coefficient: int) -> pd.DataFrame:
    y = np.asarray(expression, dtype=float)
    x = np.asarray(design, dtype=float)
    if y.ndim != 2 or x.ndim != 2 or y.shape[0] != x.shape[0]:
        raise ValueError("expression and design must share the sample dimension")
    xtx_inv = np.linalg.pinv(x.T @ x)
    betas = xtx_inv @ x.T @ y
    residual = y - x @ betas
    dof = x.shape[0] - np.linalg.matrix_rank(x)
    if dof <= 0:
        raise ValueError("design has no residual degrees of freedom")
    sigma2 = np.sum(residual**2, axis=0) / dof
    se = np.sqrt(np.maximum(xtx_inv[coefficient, coefficient] * sigma2, 0))
    beta = betas[coefficient]
    tvalue = np.divide(beta, se, out=np.zeros_like(beta), where=se > 0)
    pvalue = 2 * stats.t.sf(np.abs(tvalue), dof)
    standardized = np.divide(beta, np.sqrt(sigma2), out=np.zeros_like(beta), where=sigma2 > 0)
    standardized_se = np.divide(se, np.sqrt(sigma2), out=np.zeros_like(se), where=sigma2 > 0)
    return pd.DataFrame({
        "beta": beta, "se": se, "t": tvalue, "pvalue": pvalue,
        "fdr": bh_fdr(pvalue), "standardized_beta": standardized,
        "standardized_se": standardized_se, "df_residual": dof,
    })


def score_modules(expression: pd.DataFrame, modules: dict[str, list[str]], minimum_overlap: int = 2):
    z = expression.copy().astype(float)
    means = z.mean(axis=0)
    sd = z.std(axis=0, ddof=0).replace(0, np.nan)
    z = (z - means) / sd
    z = z.fillna(0)
    scores: dict[str, pd.Series] = {}
    coverage = []
    available = set(expression.columns)
    for name, genes in modules.items():
        unique = list(dict.fromkeys(genes))
        overlap = [g for g in unique if g in available]
        coverage.append({"module": name, "input_n": len(unique), "overlap_n": len(overlap), "genes": ";".join(overlap)})
        if len(overlap) >= minimum_overlap:
            scores[name] = z[overlap].mean(axis=1)
    cov = pd.DataFrame(coverage).set_index("module")
    return pd.DataFrame(scores, index=expression.index), cov


def dersimonian_laird(effects: np.ndarray, ses: np.ndarray) -> dict[str, float]:
    y = np.asarray(effects, dtype=float)
    se = np.asarray(ses, dtype=float)
    valid = np.isfinite(y) & np.isfinite(se) & (se > 0)
    y, se = y[valid], se[valid]
    if y.size == 0:
        return {k: np.nan for k in ["effect", "se", "z", "pvalue", "tau2", "q", "i2"]}
    w = 1 / se**2
    fixed = np.sum(w * y) / np.sum(w)
    q = float(np.sum(w * (y - fixed) ** 2))
    df = max(y.size - 1, 0)
    c = np.sum(w) - np.sum(w**2) / np.sum(w)
    tau2 = max(0.0, (q - df) / c) if c > 0 else 0.0
    wr = 1 / (se**2 + tau2)
    effect = float(np.sum(wr * y) / np.sum(wr))
    summary_se = float(np.sqrt(1 / np.sum(wr)))
    z = effect / summary_se if summary_se > 0 else 0.0
    p = float(2 * stats.norm.sf(abs(z)))
    i2 = max(0.0, (q - df) / q) * 100 if q > 0 else 0.0
    return {"effect": effect, "se": summary_se, "z": z, "pvalue": p, "tau2": tau2, "q": q, "i2": i2}


def parse_series_matrix(path: Path):
    metadata: dict[str, list[list[str]]] = {}
    table_lines: list[str] = []
    in_table = False
    with gzip.open(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                table_lines.append(line)
            elif line.startswith("!Sample_"):
                parts = [part.strip().strip('"') for part in line.rstrip().split("\t")]
                metadata.setdefault(parts[0], []).append(parts[1:])
    matrix = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t")
    matrix.columns = [str(c).strip('"') for c in matrix.columns]
    matrix = matrix.rename(columns={matrix.columns[0]: "probe_id"}).set_index("probe_id")
    matrix = matrix.apply(pd.to_numeric, errors="coerce")
    return matrix, metadata


def parse_platform_table(path: Path, gene_column: str) -> pd.DataFrame:
    opener = gzip.open if path.suffix == ".gz" else open
    lines = []
    in_table = False
    with opener(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table:
                lines.append(line)
    table = pd.read_csv(io.StringIO("".join(lines)), sep="\t", low_memory=False)
    id_column = "ID" if "ID" in table.columns else table.columns[0]
    return table[[id_column, gene_column]].rename(columns={id_column: "probe_id", gene_column: "gene"})


def collapse_probes(matrix: pd.DataFrame, annotation: pd.DataFrame) -> pd.DataFrame:
    ann = annotation.dropna().copy()
    ann["gene"] = ann["gene"].astype(str).str.split("///").str[0].str.strip().str.upper()
    ann = ann[ann["gene"].str.match(r"^[A-Z0-9][A-Z0-9.-]*$", na=False)]
    merged = matrix.join(ann.drop_duplicates("probe_id").set_index("probe_id"), how="inner")
    return merged.groupby("gene").mean(numeric_only=True)


def collapse_duplicate_symbols(frame: pd.DataFrame, gene_column: str, value_columns: list[str]) -> pd.DataFrame:
    clean = frame[[gene_column, *value_columns]].dropna(subset=[gene_column]).copy()
    clean[gene_column] = clean[gene_column].astype(str).str.upper()
    return clean.groupby(gene_column, sort=False)[value_columns].median()

