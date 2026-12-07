# Integrative analysis of immune gene expression in breast cancer using bulk and single-cell RNA sequencing

A beginner-oriented Python project connecting bulk RNA-seq immune signatures with an annotated single-cell atlas of human breast tumors. The main question is whether immune-expression signatures differ between triple-negative breast cancer (TNBC) and ER-positive tumors, and whether matched bulk and single-cell scores agree. This is an exploratory observational analysis, not a diagnostic tool.

## Data and access

[Wu et al. (2021)](https://doi.org/10.1038/s41588-021-00911-1), [GEO GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078): 24 bulk samples (58,387 gene rows) and 100,064 annotated cells from 26 tumors. The two GEO inputs are processed data: a bulk **fractional Salmon estimated-count** table (5,532,343 bytes) and a single-cell UMI count archive (558,829,202 bytes). Despite the bulk filename, it is a gzipped tar archive; it is not raw sequencing reads. EGA study EGAS00001005173 contains controlled-access sequencing reads; they are not included or analyzed here. The locally calculated SHA-256 digests, sizes, links and access status are in `data/data_manifest.csv`; these hashes are not independent publisher checksums.

One sample, CID3963, is ER+ in GEO and supplementary immunohistochemistry but TNBC in the single-cell metadata. The primary TNBC vs ER+ comparison excludes this sample (8 vs 11); sensitivity analyses include it once under each label. HER2+ and HER2+/ER+ are not in the comparison.

## Results

For 8 TNBC versus 11 ER+ samples, average within-sample rank scores were higher in TNBC: IFN-γ response difference 0.0611 (95% CI 0.0280–0.0943, BH q=0.0036); T-cell markers 0.0669 (0.0074–0.1264, q=0.0299); B-cell markers 0.1052 (0.0289–0.1815, q=0.0163). Welch tests are adjusted across three signatures. Both CID3963 sensitivity assignments retained q < 0.05 for all three. Scores are not directly comparable between signatures and are **not** inferred cell fractions.

Among 19 matched patients, bulk and all-cell single-cell IFN-γ scores correlated (Spearman ρ=0.670, patient-bootstrap 95% CI 0.254–0.858; BH q=0.0135 over eight exploratory associations). This may reflect shared subtype structure and overlapping genes; it is not independent validation. A T-cell marker score also correlated with the exhausted-CD8 marker score (ρ=0.577, q=0.0387). Marker expression alone does not establish T-cell dysfunction. Bulk and single-cell specimens share patients and are not independent cohorts.

![Bulk immune signature comparison](results/figures/bulk_immune_signatures.png)

![Atlas and matched IFN signatures](results/figures/atlas_integration.png)

## Installation and quick start (Ubuntu)

Place the repository at `/home/albertdo/pjapplyformsc/breast-cancer-repoproject`. The scripts resolve inputs and outputs relative to the repository itself, so the same code also works in other checkout locations.

```bash
cd /home/albertdo/pjapplyformsc/breast-cancer-repoproject
mkdir -p .cache/tmp .cache/pip .cache/matplotlib .cache/xdg .cache/numba
export TMPDIR="$PWD/.cache/tmp"
export PIP_CACHE_DIR="$PWD/.cache/pip"
export MPLCONFIGDIR="$PWD/.cache/matplotlib"
export XDG_CACHE_HOME="$PWD/.cache/xdg"
export NUMBA_CACHE_DIR="$PWD/.cache/numba"
python3 -m venv .venv
.venv/bin/python -m pip install -e .
.venv/bin/python -m pytest -q
.venv/bin/python scripts/run_example.py
.venv/bin/python scripts/download_data.py
```

The test example uses synthetic data. The downloader verifies locally calculated SHA-256 digests and downloads about 564 MB of GEO processed inputs to `data/raw/`. Large inputs and generated checkpoints are excluded from Git. Outputs and temporary atlas extraction files are written within this project folder.

## Full analysis

To construct the atlas locally from the GEO archive and run the full analysis:

```bash
.venv/bin/python scripts/run_analysis.py --preprocess
```

The single-cell matrix and intermediate files require several GB of disk space and substantial memory and compute time. The local Scanpy preprocessing uses the original QC thresholds and dimensions, but differs in implementation from the preprocessing that generated the included atlas results: its embeddings, clusters, and derived scores may differ. The included figures and tables are the original results, not a validation of the local reconstruction. Running the full analysis overwrites files with the same names in `results/`.

To use a compatible preprocessed atlas placed within `data/processed/` instead:

```bash
.venv/bin/python scripts/run_analysis.py --atlas data/processed/atlas_preprocessed.h5ad
```

A checkpoint is not included in the repository; it can be generated with `--preprocess`. Results go to `results/tables/` and `results/figures/`. The walkthrough is `notebooks/01_results_walkthrough.ipynb`.

### Figure notes

**Bulk signatures:** Each dot is one patient; bars show the group mean and 95% t confidence interval. q values are Benjamini–Hochberg-adjusted Welch test results across three signatures; CID3963 is excluded.

**Atlas integration:** Cell-type annotations are from the original study. The scatterplot shows 19 matched patients; ρ is Spearman's correlation, and q is Benjamini–Hochberg-adjusted across eight patient-level associations. The single-cell score is control-subtracted.

## Methods and limitations

- Bulk: log2(CPM+1), filtering ≥1 CPM in ≥3 samples, then mean within-sample percentile ranks. Fractional counts are not rounded. Reference definitions and coverage are reported.
- Single cell: author's annotated atlas; minimum 200 genes per cell and 3 cells per gene; log normalization, 2,000 variable genes for embedding, UMAP and Leiden (resolution 1). Cell labels are from the original study, not newly validated. The included atlas was generated with an accelerated implementation; its embedding used the implementation default and Leiden used seed 0. The local Scanpy reconstruction uses seed 0 for PCA, neighbors, UMAP and Leiden; module scoring and bootstrap use seed 42.
- Single-cell programs use Scanpy control-subtracted scoring on the full retained feature set, with original-to-older annotation symbol substitutions documented in `references/gene_sets/README.md`. Patient means for B cells and macrophages require at least 20 cells; otherwise missing. Cell fractions are fractions of **recovered** cells, subject to dissociation and sampling biases.
- Tests and correlation confidence intervals operate on patients, not cells; Spearman p-values are asymptotic and intervals are patient bootstrap percentiles. Correlations are exploratory, not adjusted for subtype or other confounding. No independent external cohort, survival, treatment response, causal or clinical validation was performed. The samples are small, and subgroup/batch effects can affect the findings.
- Gene set coverage and provenance are in `references/gene_sets/` and `results/tables/`; inspect source licenses before redistributing marker collections. Original authors' curated atlas has pre-existing QC and cell-type labels.
