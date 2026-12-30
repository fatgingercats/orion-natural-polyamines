# Reproducibility
Source: [NCBI GEO GSE113957](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113957) public fibroblast transcriptome. Obtain the FPKM supplementary file from GEO under original source terms; it is not redistributed here. Install Python 3.12, numpy, pandas and scipy. Run from the repository root:

```bash
python aging/analysis/aggregate_aging.py --input GSE113957_fpkm.txt.gz --output aging/results
```

Validation on 2026-12-31: all four tables were reproduced from the original public FPKM input with Python 3.12, NumPy 2.6.0, pandas 3.1.2 and SciPy 1.18.1; values matched the exported CSVs within relative numerical tolerance 1e-6 (absolute tolerance 1e-12).

This exports four aggregate tables (gene-age correlations, pathway residual correlation and p-value matrices, group comparisons). Figures are aggregate group/correlation figures from the source analysis. Raw donor data and individual-level outputs are excluded. The linked inflammation paper has its own methods and source materials on bioRxiv; it is not reproduced by this script. The index has no assigned Zenodo DOI.
