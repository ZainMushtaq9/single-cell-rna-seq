# Single-Cell RNA-Seq — PBMC 3k QC, PCA and Clustering with Marker Genes
An ML notebook, with a full 30-cell EDA,
QC, PCA and KMeans clustering of a 500-cell PBMC subsample with per-cluster
marker genes and putative cell-type annotation — built with plain
scikit-learn tools only.
- **Dataset:** PBMC 3k peripheral blood mononuclear cells, filtered gene-barcode count matrix (32,738 genes × 2,700 cells); shipped as a 500-cell × 322-gene log-normalised subsample
- **Notebook:** `single-cell-rna-seq.ipynb` (40 code cells, 0 markdown cells, executed, no errors)
- **Full report:** `REPORT.md`
## Results (verified, 500 cells, seed 42)
KMeans (k=5) on the top 10 PCs: silhouette **0.3954**, against **−0.1195** for a random assignment with the same cluster sizes — the clusters are real structure, not chance.
| Cluster | Cells | Putative type | Top marker gene (mean in cluster vs rest) |
|---|---|---|---|
| 0 | 253 (50.6%) | T cell | CD3D (2.42 vs 0.57) |
| 1 | 123 (24.6%) | Monocyte | LYZ (5.18 vs 1.05) |
| 2 | 64 (12.8%) | NK cell | NKG7 (4.70 vs 0.46) |
| 3 | 6 (1.2%) | Platelet | PPBP (7.09 vs 0.06) |
| 4 | 54 (10.8%) | B cell | HLA-DRA (4.92 vs 1.46); CD79A (3.06 vs 0.09), MS4A1 (2.38 vs 0.12) |
Silhouette by k: k=2 → 0.4505; k=3 → **0.4539**; k=4 → 0.3643; k=5 → 0.3954; k=6 → 0.2856; k=7 → 0.2282; k=8 → 0.2147.
**Stated plainly:** k=3 scores higher on silhouette (0.4539) than k=5 (0.3954) — three broad groups separate more cleanly than five. k=5 was kept because it resolves the five expected PBMC populations, each with clean textbook markers. Top 10 PCs explain 33.9% of variance (PC1 14.3%, PC2 6.9%).
## Graphs
![PCA scree](outputs/figures/eda16_pca_scree.png)
![Marker heatmap](outputs/figures/marker_heatmap.png)
![PC1 vs PC2 by cluster](outputs/figures/pca_clusters_pc1_pc2.png)
![Silhouette by k](outputs/figures/silhouette_by_k.png)
## What's inside
- `single-cell-rna-seq.ipynb` — clean notebook: 40 code cells only (0 markdown cells), 30 EDA code cells (EDA 1–EDA 30),
PCA, KMeans clustering, silhouette-by-k with random baseline, per-cluster marker genes (Welch t-tests), putative annotation, marker heatmap
- `data/pbmc3k_subsample_log1p.csv` — expression subsample (500 cells × 322 genes)
- `data/pbmc3k_cell_qc.csv` — per-cell QC table (500 rows)
- `outputs/figures/` — 27 PNG charts
- `outputs/tables/` — 22 CSV tables (cluster sizes, marker table, silhouette by k, annotation, …)
## How to run
```bash
cd 55-single-cell-rna-seq
~/workspace/venv_nb/bin/python -m nbconvert --to notebook --execute \
single-cell-rna-seq.ipynb \
--output single-cell-rna-seq.ipynb \
--ExecutePreprocessor.timeout=1200
```
Runs in under a minute and regenerates `outputs/figures/` and `outputs/tables/`.
