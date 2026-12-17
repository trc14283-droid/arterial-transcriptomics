from __future__ import annotations

import json
from datetime import date
from pathlib import Path

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "work" / "data" / "raw"
META = ROOT / "work" / "data" / "metadata"
OUT_TABLES = ROOT / "outputs" / "tables"
OUT_REPORTS = ROOT / "outputs" / "reports"


FILES = {
    "GSE57691_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE57nnn/GSE57691/matrix/GSE57691_series_matrix.txt.gz",
    "GSE100927_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE100nnn/GSE100927/matrix/GSE100927_series_matrix.txt.gz",
    "GPL10558.annot.gz": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL10nnn/GPL10558/annot/GPL10558.annot.gz",
    "GPL17077_platform.txt": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?targ=self&acc=GPL17077&form=text&view=full",
    "GTEx_v8_gene_median_tpm.gct.gz": "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz",
    "matrisome.list.rda": "https://raw.githubusercontent.com/Matrisome/MatrisomeAnalyzeR/d8aec6dca3b3a1f0fee2f8c9455999822b92dea8/data/matrisome.list.rda",
}


def download(url: str, target: Path) -> None:
    if target.exists() and target.stat().st_size > 1000:
        return
    response = requests.get(url, stream=True, timeout=120)
    response.raise_for_status()
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".part")
    with temporary.open("wb") as handle:
        for chunk in response.iter_content(1024 * 1024):
            if chunk:
                handle.write(chunk)
    temporary.replace(target)


def build_manifest() -> pd.DataFrame:
    today = date.today().isoformat()
    rows = [
        {
            "source_id": "GSE57691", "source_type": "GEO", "disease": "abdominal aortic aneurysm",
            "species": "Homo sapiens", "tissue": "abdominal aorta", "platform": "GPL10558; Illumina HumanHT-12 v4",
            "case_n": 49, "control_n": 10,
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57691", "retrieval_date": today,
            "status": "included", "contrast": "AAA (small+large) vs donor control",
            "limitation": "AOD samples excluded from the primary AAA contrast; donor controls may differ clinically."
        },
        {
            "source_id": "GSE100927", "source_type": "GEO", "disease": "atherosclerosis",
            "species": "Homo sapiens", "tissue": "carotid/femoral/infrapopliteal artery", "platform": "GPL17077; Agilent 8x60K v2",
            "case_n": 69, "control_n": 35,
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100927", "retrieval_date": today,
            "status": "included", "contrast": "atherosclerotic lesion vs non-atherosclerotic donor artery",
            "limitation": "Anatomic territory is heterogeneous and must be included as a model covariate."
        },
        {
            "source_id": "GTEx_v8", "source_type": "GTEx", "disease": "normal reference",
            "species": "Homo sapiens", "tissue": "Artery - Aorta/Coronary/Tibial", "platform": "RNA-seq; RNASeQC v1.1.9",
            "case_n": pd.NA, "control_n": pd.NA,
            "url": "https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression", "retrieval_date": today,
            "status": "included", "contrast": "median TPM reference only",
            "limitation": "Tissue-level medians are used for contextual expression, not case-control inference."
        },
        {
            "source_id": "MatrisomeAnalyzeR", "source_type": "Matrisome Project", "disease": "not applicable",
            "species": "Homo sapiens", "tissue": "not tissue restricted", "platform": "curated annotation",
            "case_n": pd.NA, "control_n": pd.NA,
            "url": "https://github.com/Matrisome/MatrisomeAnalyzeR", "retrieval_date": today,
            "status": "included", "contrast": "human matrisome categories",
            "limitation": "Gene-set membership is annotation evidence and does not establish disease causality."
        },
    ]
    return pd.DataFrame(rows)


def update_dashboard() -> None:
    path = ROOT / "work" / "dashboard" / "state.json"
    state = json.loads(path.read_text(encoding="utf-8"))
    state["progress"] = 16
    state["steps"] = [{
        "name": "Public data frozen",
        "desc": "Included GSE57691, GSE100927, GTEx v8 artery reference, and official MatrisomeAnalyzeR annotations; raw sources are retained unchanged."
    }]
    path.write_text(json.dumps(state, ensure_ascii=False, indent=2), encoding="utf-8")


def main() -> None:
    for directory in (RAW, META, OUT_TABLES, OUT_REPORTS):
        directory.mkdir(parents=True, exist_ok=True)
    for filename, url in FILES.items():
        download(url, RAW / filename)
    manifest = build_manifest()
    manifest.to_csv(META / "cohort_manifest.csv", index=False)
    with pd.ExcelWriter(OUT_TABLES / "cohort_manifest.xlsx", engine="openpyxl") as writer:
        manifest.to_excel(writer, sheet_name="Included sources", index=False)
        pd.DataFrame([{"filename": k, "download_url": v, "bytes": (RAW / k).stat().st_size} for k, v in FILES.items()]).to_excel(
            writer, sheet_name="Source files", index=False
        )
    report = """# Public-data selection report

## Included evidence layers

GSE57691 was selected as the primary abdominal aortic aneurysm tissue cohort because it contains 49 aneurysmal aortic specimens and 10 donor aortic controls on one platform. The nine aortic occlusive disease samples are retained in the source file but excluded from the primary aneurysm-versus-donor contrast.

GSE100927 was selected as the atherosclerosis cohort because it contains 104 human peripheral-artery samples spanning carotid, femoral, and infrapopliteal territories, with both atherosclerotic lesions and non-atherosclerotic donor arteries. Arterial territory will be modeled as a covariate rather than ignored.

GTEx v8 median gene TPM values are used only to establish normal arterial expression context for aorta, coronary artery, and tibial artery. They are not treated as exchangeable case controls for GEO arrays because the assay technology, sample procurement, and processing differ.

The human matrisome annotation is retrieved from the official MatrisomeAnalyzeR repository maintained by the Matrisome project. Its categories define ECM membership; they do not by themselves support causal disease claims.

## Source and modeling limitations

The GEO cohorts are observational and differ in vascular territory, donor characteristics, disease stage, and microarray platform. All differential analyses are therefore performed within cohort. Cross-study synthesis uses direction and standardized effect estimates instead of direct raw-expression pooling. Bulk-tissue expression cannot distinguish altered cell abundance from cell-intrinsic state changes; smooth-muscle loss and phenotypic modulation are interpreted as transcriptomic signatures requiring experimental or single-cell validation.

## Authoritative links

- NCBI GEO GSE57691: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57691
- NCBI GEO GSE100927: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100927
- GTEx Portal bulk tissue expression: https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression
- MatrisomeDB: https://matrisomedb.org/
- MatrisomeAnalyzeR source repository: https://github.com/Matrisome/MatrisomeAnalyzeR
"""
    (OUT_REPORTS / "data_selection_report.md").write_text(report, encoding="utf-8")
    update_dashboard()


if __name__ == "__main__":
    main()


