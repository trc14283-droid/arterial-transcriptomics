"""Draw Figure 3 from the module effects table. No model fitting."""
import argparse, csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import FixedLocator
import numpy as np

LABELS = [('Contractile smooth muscle','contractile_vsmc'),('Elastic fibre integrity','elastic_fiber_integrity'),('Vascular inflammation','vascular_inflammation'),('Modulated smooth muscle','modulated_synthetic_vsmc'),('Collagen synthesis and organisation','collagen_synthesis_organization'),('Collagen degradation','collagen_degradation'),('Matrix proteases','matrix_proteases'),('Core matrisome','core_matrisome'),('Collagen family','collagens'),('Matrix regulators','ecm_regulators'),('Four-component composite','wall_expansion_proxy')]
SERIES = ["GSE57691", "GSE100927"]

def read_table(src):
    if src.suffix == ".csv":
        with src.open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f))
    from openpyxl import load_workbook
    wb = load_workbook(src, read_only=True, data_only=True)
    rows = wb["Module effects"].values
    headers = next(rows)
    result = [dict(zip(headers, r)) for r in rows]
    wb.close()
    return result

def draw(src, dest):
    rows = read_table(src)
    data = {(r["module"],r["cohort"]):r for r in rows}
    assert len(data)==len(rows)==22
    def extract(field):
        return np.array([[float(data[key,c][field]) for c in SERIES] for _,key in LABELS])
    val, q = extract("standardized_beta"), extract("fdr")
    assert np.isfinite(val).all() and np.max(abs(val)) <= 2.25
    assert ((q>=0)&(q<=1)).all()
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9,
                         "pdf.fonttype":42, "text.color":"#132E3B",
                         "xtick.color":"#132E3B","ytick.color":"#132E3B"})
    fig = plt.figure(figsize=(6.42,4.68),facecolor="white")
    ax = fig.add_axes([.425,.035,.435,.836])
    image = ax.imshow(val,cmap="RdBu_r",norm=Normalize(-2.25,2.25),aspect="auto",interpolation="nearest")
    ax.set_yticks(range(11),[s for s,_ in LABELS],fontsize=9.1)
    ax.set_xticks([0,1], ["Aneurysm\nGSE57691 · n = 59","Atherosclerosis\nGSE100927 · n = 104"],fontsize=8.4,fontweight="bold",linespacing=1.45)
    ax.xaxis.tick_top()
    ax.tick_params(length=0,pad=6)
    for l in ax.spines.values(): l.set_visible(False)
    for n in range(10): ax.axhline(n+.5,c="white",lw=1.1)
    ax.axvline(.5,c="white",lw=1.7)
    for (i,j),v in np.ndenumerate(val):
        rgb=np.asarray(image.cmap(image.norm(v))[:3])
        lum = np.dot(np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4),[.2126,.7152,.0722])
        ink = "white" if lum<.179 else "black"
        # Require contrast even when the heatmap is printed in greyscale.
        assert max((lum+.05)/.05,1.05/(lum+.05))>=4.5
        ax.text(j,i,f"{v:+.2f}".replace("-","−")+("*" if q[i,j]<.05 else ""),color=ink,
                fontsize=9.3,ha="center",va="center",weight="medium")
    cb=fig.colorbar(image,cax=fig.add_axes([.885,.074,.024,.755]),ticks=FixedLocator([-2,-1,0,1,2]))
    cb.ax.tick_params(labelsize=8,length=2,pad=3)
    cb.outline.set_visible(False)
    cb.set_label("Standardised disease coefficient",fontsize=8.5,labelpad=4)
    fig.canvas.draw()
    bounds=fig.get_tightbbox(fig.canvas.get_renderer())
    assert bounds.x0>0 and bounds.y0>0 and bounds.x1<6.42 and bounds.y1<4.68, bounds
    fig.savefig(dest.with_suffix(".png"),dpi=600)
    fig.savefig(dest.with_suffix(".pdf"))
    plt.close(fig)
    print("Figure 3:",val.size,"estimates;",int((q<.05).sum()),"FDR < 0.05")

if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("source", type=Path, nargs="?", default=Path("outputs/tables/module_enrichment.xlsx"))
    p.add_argument("output", type=Path, nargs="?", default=Path("Figure_3.png"))
    args=p.parse_args()
    draw(args.source,args.output)
