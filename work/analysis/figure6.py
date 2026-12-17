"""Draw Figure 6 directly from the network and pooled-correlation worksheets."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from openpyxl import load_workbook


MODULES = {
    "contractile_vsmc": "Contractile VSMC",
    "modulated_synthetic_vsmc": "Modulated/synthetic VSMC",
    "vascular_inflammation": "Vascular inflammation",
    "elastic_fiber_integrity": "Elastic-fiber integrity",
    "core_matrisome": "Core matrisome",
    "collagens": "Collagens",
    "collagen_synthesis_organization": "Collagen synthesis/organization",
    "collagen_degradation": "Collagen degradation",
    "ecm_regulators": "ECM regulators",
    "matrix_proteases": "Matrix proteases",
    "wall_expansion_proxy": "Wall-expansion proxy",
}


def read_rows(book, sheet):
    rows = iter(book[sheet].values)
    keys = next(rows)
    return [dict(zip(keys, row)) for row in rows]


def read_edges(path):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        edges = read_rows(book, "Network edges")
        pooled = {frozenset((r["source"], r["target"])): r["pooled_r"]
                  for r in read_rows(book, "Pooled correlations")}
        nodes = {r["node"] for r in read_rows(book, "Network nodes")}
    finally:
        book.close()
    assert nodes == set(MODULES)
    measured, hypotheses = {}, []
    for edge in edges:
        a, b, sign = edge["source"], edge["target"], edge["sign"]
        assert a in nodes and b in nodes and a != b and sign in {"positive", "negative"}
        if edge["evidence_type"] == "curated mechanistic hypothesis":
            hypotheses.append((a, b, sign))
            continue
        assert edge["evidence_type"] == "measured cross-cohort association"
        pair = frozenset((a, b))
        assert pair not in measured
        value = pooled[pair]
        assert (value > 0) == (sign == "positive")
        assert abs(abs(value) - edge["weight"]) < 1e-8
        measured[pair] = value
    assert measured == {pair: value for pair, value in pooled.items() if abs(value) >= 0.25}
    assert len(measured) == 38 and len(set(hypotheses)) == len(hypotheses) == 6
    return measured, hypotheses


def draw(measured, hypotheses, output):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "text.color": "#172630"})
    fig = plt.figure(figsize=(7.1, 7.55), facecolor="white")
    fig.text(0.03, 0.962, "A", fontweight="bold", fontsize=13)
    fig.text(0.075, 0.962, "Associations between module scores", fontweight="bold", fontsize=11)
    fig.text(0.075, 0.931, "Pooled Spearman correlations retained across the two cohorts", fontsize=8.7)

    names = list(MODULES)
    matrix = fig.add_axes([0.40, 0.434, 0.57, 0.455])
    matrix.set(xlim=(-0.5, 9.5), ylim=(10.5, 0.5))
    matrix.axis("off")
    colors = LinearSegmentedColormap.from_list("network", ["#285778", "#f9f8f4", "#9d4a17"])
    norm = Normalize(-1, 1)
    for j in range(10):
        matrix.text(j, 0.19, str(j + 1), ha="center", va="center", fontweight="bold", fontsize=8)
    for i in range(1, 11):
        matrix.text(-0.68, i, f"{i + 1}   {MODULES[names[i]]}", ha="right", va="center", fontsize=8)
        for j in range(i):
            value = measured.get(frozenset((names[i], names[j])))
            fill = "#edefef" if value is None else colors(norm(value))
            label = "–" if value is None else f"{value:+.2f}".replace("-", "−")
            light = value is not None and abs(value) >= 0.7
            matrix.add_patch(Rectangle((j-0.5, i-0.5), 1, 1, facecolor=fill, edgecolor="white", lw=0.85))
            matrix.text(j, i, label, ha="center", va="center", fontsize=7,
                        color="white" if light else "#15232d")
    # The upper triangle is intentionally omitted; the top-left key gives module 1.
    matrix.text(-0.68, 0.19, "1   " + MODULES[names[0]], ha="right", va="center", fontsize=8)
    fig.text(0.075, 0.404, "Column numbers match row labels. A dash marks a pair outside the retention criteria.", fontsize=8)
    fig.text(0.03, 0.345, "B", fontweight="bold", fontsize=13)
    fig.text(0.075, 0.345, "Proposed relationships", fontweight="bold", fontsize=11)
    table = fig.add_axes([0.075, 0.040, 0.89, 0.278])
    table.set(xlim=(0, 1), ylim=(-0.5, 6.6))
    table.axis("off")
    cols = [0, 0.465, 0.875]
    for x, title in zip(cols, ["Source module", "Target module", "Sign"]):
        table.text(x, 6, title, fontsize=8.5, ha="left", va="center", fontweight="bold")
    for i, (a, b, sign) in enumerate(hypotheses):
        y = 5 - i
        table.plot([0, 1], [y + 0.5] * 2, color="#c7ced2", lw=0.6)
        for x, label in zip(cols, [MODULES[a], MODULES[b], sign.capitalize()]):
            table.text(x, y, label, ha="left", va="center", fontsize=8)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=600, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, help="Path to the additional file containing the Network edges sheet.")
    parser.add_argument("--output", type=Path, default=Path("Figure_6.png"))
    args = parser.parse_args()
    root = Path.cwd()
    paths = [root / "Additional_file_4.xlsx", root / "Additional file 4.xlsx",
             root / "outputs/tables/meta_analysis_and_network.xlsx"]
    workbook = args.workbook or next((p for p in paths if p.exists()), None)
    if workbook is None:
        parser.error("Specify the workbook containing Network edges with --workbook.")
    measured, hypotheses = read_edges(workbook)
    draw(measured, hypotheses, args.output)
    print(f"Rendered {len(measured)} retained correlations and {len(hypotheses)} hypotheses.")


if __name__ == "__main__":
    main()
