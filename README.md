# Arterial transcriptomics analysis software v1.0.0

Extract the ZIP archive into one directory and run the commands below from that directory.
Use Python 3.12 in a clean virtual environment. requirements.txt lists the package
versions present on the machine during preparation of this archive.

    python -m pip install -r requirements.txt
    python prepare_inputs.py
    python prepare_inputs.py --verify-only
    python work/scripts/01_discover_and_fetch.py
    python work/scripts/02_run_transcriptome_mechanism.py
    python -m pytest work/tests/test_analysis_core.py

No upstream source data, platform mappings, Matrisome membership tables, or
generated workbook is included in this archive. Internet access is needed only
to install the dependencies and download inputs. If you have the six frozen
upstream files, replace the first prepare_inputs.py command with:

    python prepare_inputs.py --offline --cache PATH_TO_FROZEN_FILES

The input manifest lists official HTTPS endpoints for the two GEO matrices,
two GEO platforms, public GTEx v8 **tissue medians** and a pinned MatrisomeAnalyzeR
v1.0.1 Git commit. It separates SHA-256 for the original frozen download from
SHA-256 for the analysis input. Only GPL17077 has different values. The helper
reads the first complete platform table from NCBI's compressed family SOFT
stream and closes the connection before reading the sample sections; the
official accession text endpoint is an alternative. It preserves every probe
ID and gene symbol, including missing values and row order. GEO may refresh
other metadata in its full platform record; a live file is acceptable only if
the canonical two-column projection exactly matches its frozen SHA-256.
For a supplied offline cache, both the frozen original GPL text or the exact
verified projection are accepted. Fetching or staging stops for missing or
incorrect inputs and never silently accepts a different annotation release.
The helper ignores .part files. Run it *before* script 01 (the original
analysis workflow used simple existence-based caching and is not a verifier).

Steps 01 and 02 reproduce the cohort manifest, gene-, module- and network-level
workbooks under outputs/tables and the original six plots under outputs/figures.
Sample-level matrices and design metadata are written to work/data/intermediate.
Seven literature-curated member lists and the expression models are defined in
02_run_transcriptome_mechanism.py.
The run date in a newly generated cohort manifest is the date the reader executes
step 01. The original acquisition date was 15 July 2026.

### Additional calculations and the submitted network figure
Step 02 produces complete **private local working tables**. To obtain
the publication version of Additional file 3, retain the numerical module
effects, rank-enrichment results, sample scores, and module coverage counts
(input_n, overlap_n). In Module coverage retain the study-defined marker names
and the four-module composite definition, but replace the member lists for
core_matrisome, collagens and ecm_regulators with a reference to modules() in
work/scripts/02_run_transcriptome_mechanism.py. Do not include the “Matrisome
annotations” sheet. In the GTEx artery reference, retain only the first five
columns: gene identifiers and the three publicly released GTEx v8 arterial
tissue medians; omit Matrisome category/family. The publication workbook
documents sources, date/version and GTEx usage terms. These are publication
filters only: never remove the membership information before score calculation.
Readers reconstruct memberships locally from the cited source and code.
For the tool and source annotations cite Petrov et al. (2023),
https://doi.org/10.1242/jcs.261255 and Naba et al. (2012),
https://doi.org/10.1074/mcp.M111.014647. Public accessibility is not an
assertion that the upstream files are re-licensed under the article's licence.

After running step 02, run:

    python work/analysis/sensitivity.py
    python work/analysis/figure6.py --output Figure_6.png

The sensitivity calculations average module scores within identical study-label,
disease-group and anatomical-site combinations. They produce Additional_file_8.csv
under outputs/supplementary. Figure_6.png displays pooled
module correlations and a separate set of biological hypotheses from the network
workbook.

Alternatively, place the journal's Additional_file_2.xlsx, Additional_file_3.xlsx
and Additional_file_4.xlsx in the extraction directory and run:

    python work/analysis/sensitivity.py --scores Additional_file_3.xlsx --sample-workbook Additional_file_2.xlsx
    python work/analysis/figure6.py --workbook Additional_file_4.xlsx --output Figure_6.png


### Reproducibility notes

Step 02 defines seven study-selected gene sets and derives three additional
sets from the human MatrisomeAnalyzeR object. The eleventh score combines
four of the ten scores; it is not a measured arterial diameter. The repeated-
label calculation is a sensitivity analysis within GSE100927, not an
independent validation.

Figure 1 uses the original scikit-learn PCA(2) with automatic solver selection
and no fixed random seed. The PCA coordinates may vary slightly between runs.
They are used for visualization only, not for model fitting or scoring.
Use figures 1, 2, 4 and 5 from step 02. After step 02 run
`python work/analysis/figure3.py` from the project root for the final
heatmap (Figure_3.png and the corresponding vector PDF). It reads the
Module effects sheet, not gene membership data. Alternatively, pass the
path to Additional_file_3.xlsx or the deposited module_effects.csv as its
first argument. The submitted heatmap used Matplotlib 3.11.1; the pinned
analysis environment uses 3.10.9 and may differ slightly in typography.
Use the separate Figure_6.png generated by work/analysis/figure6.py.
The step 02 heatmap and network plot are intermediate visualizations.

### Licence and attribution

The authors’ original code and documentation are available under the MIT License (LICENSE). Cite the version used; see CITATION.cff. Third-party dependencies and input resources retain their own terms. No GEO or GTEx source matrices or Matrisome annotation object are included. The authors’ derived results are separately licensed under CC BY 4.0.
