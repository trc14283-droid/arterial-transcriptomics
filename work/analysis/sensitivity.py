"""GSE100927 sensitivity to repeated tissue-specific sample labels.

Use original gene-standardized module scores as stored in the workbook.
Collapse identical label suffixes within tissue and disease group, then
estimate adjusted disease effects and exploratory two-cohort summaries.
Shared labels are evidence for a sensitivity analysis, not proven donor IDs.
"""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def bh(p):
    order = np.argsort(p)
    ranked = p[order] * len(order) / np.arange(1, len(order) + 1)
    adjusted = np.empty_like(ranked)
    adjusted[order] = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    return adjusted


def fit(data, modules):
    cov = pd.get_dummies(data[["tissue", "sex"]], drop_first=True, dtype=float)
    x = np.column_stack([np.ones(len(data)), data["group"], cov])
    y = data[modules].to_numpy()
    b = np.linalg.lstsq(x, y, rcond=None)[0]
    df = len(y) - np.linalg.matrix_rank(x)
    sigma = np.sqrt(((y-x@b)**2).sum(axis=0) / df)
    effects = b[1] / sigma
    se = np.sqrt(np.linalg.inv(x.T@x)[1, 1])
    p = 2 * stats.t.sf(abs(effects/se), df)
    return pd.DataFrame({"std_effect": effects, "std_se": se, "p": p, "bh_q": bh(p)}, index=modules)


def pool(aaa, arterial):
    effects = np.column_stack([aaa['standardized_beta'], arterial['std_effect']])
    ses = np.column_stack([aaa['standardized_se'], arterial['std_se']])
    weights = 1/ses**2
    sums = weights.sum(axis=1)
    fixed = (weights * effects).sum(axis=1) / sums
    q = (weights * (effects - fixed[:, None])**2).sum(axis=1)
    tau2 = np.maximum(0, (q - 1)/(sums - (weights**2).sum(axis=1)/sums))
    random_weights = 1/(ses**2 + tau2[:, None])
    est = (random_weights * effects).sum(axis=1)/random_weights.sum(axis=1)
    se = 1/np.sqrt(random_weights.sum(axis=1))
    p = 2 * stats.norm.sf(abs(est/se))
    return pd.DataFrame({"std_effect": est, "std_se": se, "p": p, "bh_q": bh(p)}, index=arterial.index)


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--scores", type=Path, default=Path("outputs/tables/module_enrichment.xlsx"))
    ap.add_argument("--sample-workbook", type=Path, default=Path("outputs/tables/differential_expression.xlsx"))
    ap.add_argument("--output", type=Path, default=Path("outputs/supplementary/Additional_file_8.csv"))
    ap.add_argument("--summary", type=Path, default=Path("work/analysis/sensitivity_results.txt"))
    args = ap.parse_args()

    scores = pd.read_excel(args.scores, sheet_name="Scores GSE100927").set_index("sample")
    modules = list(scores.columns)
    meta = pd.read_excel(args.sample_workbook, sheet_name="Sample metadata")
    meta = meta[meta.cohort.eq("GSE100927")].set_index("sample")
    if set(scores.index) != set(meta.index) or not scores.index.is_unique or not meta.index.is_unique:
        raise ValueError("GSE100927 sample labels failed to align")
    data = meta.join(scores)
    data["label"] = data.title.str.split(": ", n=1).str[1]
    if data.label.isna().any() or data.sex.isna().any() or data.tissue.isna().any():
        raise ValueError("Missing labels or covariates")
    groups = data.groupby(["group", "tissue", "label"], sort=False)
    if groups.sex.nunique().max() != 1:
        raise ValueError("Conflicting sex within putative repeated labels")
    collapsed = groups[modules].mean().join(groups.sex.first()).reset_index()
    original = fit(data, modules)
    reduced = fit(collapsed, modules)
    archived = pd.read_excel(args.scores, sheet_name="Module effects")
    ath = archived[archived.cohort.eq("GSE100927")].set_index("module").loc[modules]
    aaa = archived[archived.cohort.eq("GSE57691")].set_index("module").loc[modules]
    np.testing.assert_allclose(original.std_effect, ath.standardized_beta, rtol=1e-10)
    np.testing.assert_allclose(original.bh_q, ath.fdr, rtol=1e-10)
    pooled_old, pooled_new = pool(aaa, original), pool(aaa, reduced)
    table = pd.concat([original.add_prefix("GSE100927_all_arrays_"),
                       reduced.add_prefix("GSE100927_label_means_"),
                       pooled_old.add_prefix("pooled_all_arrays_"),
                       pooled_new.add_prefix("pooled_label_means_")], axis=1)
    table.index.name = "module"
    table["GSE100927_all_arrays_case_n"] = int(data.group.sum())
    table["GSE100927_all_arrays_control_n"] = int((data.group==0).sum())
    table["GSE100927_label_means_case_n"] = int(collapsed.group.sum())
    table["GSE100927_label_means_control_n"] = int((collapsed.group==0).sum())
    table["GSE100927_label_means_same_effect_sign"] = np.sign(reduced.std_effect) == np.sign(original.std_effect)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.output, float_format="%.12g")
    text = [
        f"Arrays: {len(data)}; unique tissue/group/sample labels: {len(collapsed)}; repeated labels: {(groups.size()>1).sum()}.",
        "All-array effects and BH-adjusted P values reproduced the original workbook to relative tolerance 1e-10.",
        "Models adjusted for sex and arterial bed; comparisons retain the original z-scored gene modules. Each BH family contains 11 modules.",
        "Original and label-averaged arterial estimates and two-disease summaries:",
        table[["GSE100927_all_arrays_std_effect", "GSE100927_label_means_std_effect", "GSE100927_label_means_bh_q",
               "pooled_label_means_std_effect", "pooled_label_means_bh_q"]].to_string(float_format=lambda x: f"{x:.5g}"),
        "Identical label suffixes do not establish donor identity. The original study reported 65 diseased and 31 control arteries. Residual cross-bed donor dependence is unknown."
    ]
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    args.summary.write_text("\n".join(text)+"\n", encoding="utf-8")
    print("\n".join(text))


if __name__ == "__main__":
    main()
