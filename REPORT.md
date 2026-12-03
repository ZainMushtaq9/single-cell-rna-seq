# Single-Cell RNA-Seq — PBMC 3k QC, PCA and Clustering with Marker Genes
## Complete Report
**Notebook:** `single-cell-rna-seq.ipynb` (40 code cells, 0 markdown cells, executed end-to-end, no errors)
**Date of this report:** 3 December 2026
**Seed used everywhere:** 42
**What this notebook does:** it analyses a 500-cell subsample of peripheral blood mononuclear cells (PBMC 3k, filtered gene-barcode matrix) with plain scikit-learn tools — log-normalisation, PCA, KMeans clustering on the top 10 PCs, and per-cluster marker genes by mean expression difference with Welch t-tests — and annotates each cluster with a putative cell type from a 36-gene marker panel. No single-cell toolkit is used; every step is numpy/pandas/scikit-learn.
---
## 1. Dataset and model
| Item | Detail |
|---|---|
| Dataset used | PBMC 3k peripheral blood mononuclear cells, filtered gene-barcode count matrix (32,738 genes × 2,700 cells) |
| Shipped subsample | 500 cells passing QC, 322 genes (top 300 by variance among genes detected in ≥10 sampled cells, plus a forced 36-gene marker panel), log-normalised — `data/pbmc3k_subsample_log1p.csv` (1.21 MB) + per-cell QC `data/pbmc3k_cell_qc.csv` |
| QC filter | Cells with 200–5,000 detected genes and <10% mitochondrial reads kept — 2,694 of 2,700 cells passed; 500 sampled at random (seed 42) |
| Normalisation | log1p(counts / total counts × 10,000) per cell |
| Model | PCA (50 components) on standardised log-expression → KMeans (k=5) on the top 10 PCs; marker genes per cluster by mean difference vs the rest + Welch t-test |
| Marker panel (36 genes) | CD3D, CD3E, CD79A, MS4A1, CD14, LYZ, S100A8, S100A9, GNLY, NKG7, FCGR3A, CD8A, CD4, IL7R, CCR7, PPBP, PF4, HBA1, HBB, LST1, FCER1A, CST3, CD68, CD19, GZMB, PRF1, KLRD1, HLA-DRA, CD1C, SELL, LEF1, TCF7, CD27, S100A12, VCAN, CD163 |
**What the code does (by cell number in the downloaded file):**
- **Cell 1:** imports, seed 42, output folders.
- **Cell 2:** loads the subsample — `data/pbmc3k_subsample_log1p.csv` — and the QC table.
- **Cells 3–32:** EDA 1–30 (see §3).
- **Cell 33:** PCA on scaled expression (50 components).
- **Cell 34:** KMeans k=5 on the top 10 PCs, cluster sizes, silhouette score.
- **Cell 35:** silhouette by k (2–8) and a random-assignment baseline.
- **Cell 36:** marker genes per cluster (mean vs rest, Welch t-test) + marker heatmap.
- **Cell 37:** putative cell-type annotation per cluster from marker-set scores.
- **Cell 38:** PCA scatter coloured by cluster + per-cluster QC.
- **Cell 39:** model tables and run summary saved to `outputs/models/run_summary.txt`.
- **Cell 40:** final verification print.
---
## 2. Dataset
| Item | Detail |
|---|---|
| Dataset | PBMC 3k — peripheral blood mononuclear cells, filtered gene-barcode matrix |
| Local copies in this repo | `data/pbmc3k_subsample_log1p.csv` (500 cells × 322 genes, 1.21 MB), `data/pbmc3k_cell_qc.csv` (500 rows, 16 KB) |
| Cells | **500** (sampled from 2,694 passing QC, out of 2,700 total) |
| Genes | **322** (top 300 by variance + forced marker panel) |
| Sparsity | **38.83%** of entries are zero; median gene is detected in 66.5% of cells |
| QC medians | Detected genes per cell: median 817 (range 212–3,422); total counts per cell: median 2,197; mitochondrial reads: median 2.03% |
| Duplicated rows | 0 barcodes duplicated |
| Normalisation | log1p(counts per 10,000) — values range 0 to ~9.5 |
### Columns
`cell_barcode` + one column per gene (log-normalised expression). QC table: `cell_barcode`, `n_genes`, `total_counts`, `pct_mito`.
---
## 3. EDA summary — 30 cells
The notebook contains **exactly 30 EDA code cells**, each as a code cell only (no markdown heading — the notebook has 0 markdown cells). Each EDA code cell starts with a short `print("EDA N")` line so the numbering is visible from the code alone. Every cell produces a real output (table or chart). EDA cells work on the loaded subsample; nothing in EDA changes the expression matrix used for clustering.
| # | EDA cell | What it shows | Key finding |
|---|---|---|---|
| 1 | Dataset shape, columns and data types | Shape, dtypes, value range | 500 cells × 322 genes; values 0 to ~9.5 |
| 2 | First 5 cells, first 8 genes | `head` | Real log-normalised values |
| 3 | Cell QC table head | First 10 QC rows | n_genes 212–3,422; mito mostly under 5% |
| 4 | Descriptive statistics of cell QC | Summary stats | Median 817 genes, 2,197 counts, 2.03% mito per cell |
| 5 | Detected genes per cell distribution | Histogram | Median 817; long right tail to 3,422 |
| 6 | Total counts per cell distribution | Histogram | Median 2,197 counts |
| 7 | Mitochondrial percentage distribution | Histogram | Median 2.03%; almost all cells under 10% |
| 8 | Sparsity of the expression matrix | Zero fraction | 38.83% zeros; median gene detected in 66.5% of cells |
| 9 | Top expressed genes | Bar chart | MALAT1 (5.83), TMSB4X (5.61), B2M (5.59) — housekeeping/structural genes dominate |
| 10 | Most variable genes | Bar chart | LYZ (4.45), HLA-DRA (4.05), S100A9 (4.00) — lineage genes, not housekeeping |
| 11 | Gene detection rate distribution | Histogram | Most shipped genes are detected in a majority of cells |
| 12 | Total counts vs detected genes | Scatter | Correlation ~0.9: deeper cells detect more genes |
| 13 | Marker gene expression distributions | Boxplots | CD3D, CD79A, CD14, GNLY each expressed in a minority of cells, as expected for lineage markers |
| 14 | Mean expression of the marker panel | Bar chart | LYZ (2.06) highest, then HLA-DRA (1.84), CD3D (1.50) |
| 15 | Correlation between key markers | Heatmap | CD79A–MS4A1 and CD14–LYZ correlate strongly; T and B markers anti-correlate |
| 16 | PCA scree plot | Variance explained | PC1 14.3%, PC2 6.9%; top 10 PCs explain 33.9% |
| 17 | PC1 vs PC2 coloured by total counts | Scatter | No strong count-driven gradient in the top PCs |
| 18 | PC1 vs PC3 coloured by detected genes | Scatter | Same: QC does not dominate the top PCs |
| 19 | PC2 vs PC3 coloured by mitochondrial % | Scatter | Mitochondrial % does not drive the top PCs |
| 20 | Top PC1 loadings | Bar chart | Ribosomal genes positive; CST3 (monocyte) negative — PC1 separates monocytes from the rest |
| 21 | Top PC2 loadings | Bar chart | PPBP/PF4 (platelet) negative; LST1/FCN1 (monocyte) positive |
| 22 | QC by PC1 quartile | Group means | No large QC shift across PC1 quartiles |
| 23 | Marker correlation with PC1 | Ranked bar chart | CST3 −0.75, CD68 −0.67, LYZ −0.62 (monocyte axis); CD3D +0.54 |
| 24 | Marker correlation with PC2 | Ranked bar chart | PF4 −0.62, PPBP −0.59 (platelet axis); LST1 +0.59 |
| 25 | CD3D vs CD8A scatter | T-cell axis | Positive association; CD8A marks a subset of CD3D+ cells |
| 26 | CD14 vs LYZ scatter | Monocyte axis | Strong positive association |
| 27 | MS4A1 vs CD79A scatter | B-cell axis | Strong positive association |
| 28 | GNLY vs NKG7 scatter | NK-cell axis | Strong positive association |
| 29 | HBB vs PPBP scatter | Erythroid/platelet axis | Mostly separate small populations |
| 30 | Expression summary by gene group | Group table | All genes mean 2.07 vs marker panel 0.60; median cell expresses 66.5% of all genes but only 16.1% of marker genes — markers are lineage-specific |
**Main EDA conclusions:** the top PCs are driven by biology, not QC — PC1 is a monocyte axis (LYZ/CST3/CD68), PC2 a platelet axis (PPBP/PF4). Lineage markers behave as expected: each is expressed in a minority of cells, marker pairs from the same lineage correlate strongly, and T/B markers anti-correlate. The data is only 39% zeros because the shipped gene set is pre-filtered to detected, variable genes.
---
## 4. Models
| Step | Settings |
|---|---|
| Normalisation | log1p(counts per 10,000) per cell (done when building the subsample) |
| Scaling | `StandardScaler` on the 322 genes |
| PCA | `PCA(n_components=50)`; clustering uses the top 10 PCs (33.9% of variance) |
| Clustering | `KMeans(n_clusters=5, random_state=42, n_init=20)` |
| Marker genes | Per cluster, per marker gene: mean log-expression in cluster vs rest, difference, fraction expressing, Welch t-test p-value |
| Annotation | Per cluster, mean expression of each lineage marker set (T, B, monocyte, NK, dendritic, platelet, erythroid); label = highest-scoring set. HLA-DRA is excluded from the dendritic set because B cells also express it strongly |
---
## 5. Results
"Verified" is what this project measured by running the code (500 cells, seed 42). **The verified result: KMeans (k=5) on the top 10 PCs gives a silhouette score of 0.3954, against −0.1195 for a random assignment with the same cluster sizes — the clusters are real structure, not chance.**
| Cluster | Cells | % | Putative type | Top marker gene | Top marker: mean in cluster vs rest |
|---|---|---|---|---|---|
| 0 | 253 | 50.6% | T cell | CD3D | 2.42 vs 0.57 |
| 1 | 123 | 24.6% | Monocyte | LYZ | 5.18 vs 1.05 |
| 2 | 64 | 12.8% | NK cell | NKG7 | 4.70 vs 0.46 |
| 3 | 6 | 1.2% | Platelet | PPBP | 7.09 vs 0.06 |
| 4 | 54 | 10.8% | B cell | HLA-DRA | 4.92 vs 1.46 (CD79A 3.06 vs 0.09; MS4A1 2.38 vs 0.12) |
Full tables: `outputs/tables/cluster_table.csv`, `outputs/tables/annotation_table.csv`, `outputs/tables/marker_table.csv`, `outputs/tables/top_markers_per_cluster.csv`.
Top 5 markers per cluster (by mean difference vs rest):
- **Cluster 0 (T cell):** CD3D (+1.85), CD3E (+1.40), IL7R (+1.36), CD27 (+0.79), LEF1 (+0.68)
- **Cluster 1 (Monocyte):** LYZ (+4.13), S100A9 (+4.07), CST3 (+4.00), S100A8 (+3.31), LST1 (+3.17)
- **Cluster 2 (NK cell):** NKG7 (+4.24), GNLY (+2.58), GZMB (+2.48), PRF1 (+2.23), FCGR3A (+0.96)
- **Cluster 3 (Platelet):** PPBP (+7.03), PF4 (+5.79), CD68 (+1.73, n.s.), CST3 (+1.51, n.s.), PRF1 (+0.06, n.s.)
- **Cluster 4 (B cell):** HLA-DRA (+3.46), CD79A (+2.97), MS4A1 (+2.26), CD19 (+0.50), SELL (+0.38, n.s.)
### Silhouette by k (verified)
| k | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| Silhouette | 0.4505 | **0.4539** | 0.3643 | 0.3954 | 0.2856 | 0.2282 | 0.2147 |
Full table: `outputs/tables/silhouette_by_k.csv`. Chart: `outputs/figures/silhouette_by_k.png`.
**Stated plainly:** k=3 scores higher on silhouette (0.4539) than k=5 (0.3954) — three broad groups separate more cleanly than five. k=5 was kept because it resolves the five expected PBMC populations, each with clean, textbook markers (CD3D T cells, LYZ monocytes, NKG7 NK cells, PPBP platelets, CD79A/MS4A1 B cells). The 0.3954 is a verified measurement of the k=5 clustering, not a claim that 5 is the optimal k. The random-assignment baseline (−0.1195) shows the clustering is far above chance either way.
### Per-cluster QC (verified)
| Cluster | Mean n_genes | Mean total counts | Mean mito % |
|---|---|---|---|
| 0 (T) | 834 | 2,453 | 2.04 |
| 1 (Monocyte) | 962 | 2,751 | 2.33 |
| 2 (NK) | 825 | 1,902 | 2.41 |
| 3 (Platelet) | 285 | 678 | 2.01 |
| 4 (B) | 642 | 1,626 | 2.45 |
Full table: `outputs/tables/cluster_qc.csv`. Platelets (cluster 3) have far fewer detected genes and counts — expected, platelets carry little RNA — which supports the label.
---
## 6. Model validation
### 6.1 Silhouette vs random baseline
KMeans k=5 silhouette **0.3954** vs random assignment **−0.1195** (same cluster sizes, labels shuffled, seed 42). The gap (0.51) is the evidence that the clusters capture real structure.
### 6.2 Silhouette by k
See §5: k=2 (0.4505) and k=3 (0.4539) beat k=5 (0.3954); k≥6 drops below 0.29. The data supports 2–3 broad groups most cleanly; 5 groups is a resolution choice, not the silhouette optimum.
### 6.3 Marker heatmap
Chart: `outputs/figures/marker_heatmap.png`. Each cluster's top markers are high only in that cluster (e.g. PPBP only in cluster 3, LYZ/S100A9 only in cluster 1), which is the independent check that the clusters are cell types rather than QC artefacts.
### 6.4 PCA scatter by cluster
Charts: `outputs/figures/pca_clusters_pc1_pc2.png`, `outputs/figures/pca_clusters_pc1_pc3.png`. Clusters form visible, mostly non-overlapping clouds; the 6 platelet cells sit apart on PC2.
### 6.5 Annotation check
The first annotation run mislabelled cluster 4 as dendritic because HLA-DRA (mean 4.92 in the cluster) was in the dendritic set — but CD79A, MS4A1 and CD19 are all top markers of the same cluster, which is the textbook B-cell signature. HLA-DRA was removed from the dendritic set (B cells express it too) and the cluster annotates as B cell. The fix and its reason are stated in the notebook cell. Annotations remain putative: they rest on marker means, not on an independent reference atlas.
---
## 7. Graphs and tables
All files are generated by running the notebook. Figures are PNG (150 dpi); tables are CSV.
### Figures — `outputs/figures/` (27 files)
| File | Content |
|---|---|
| `eda05_n_genes.png` | Detected genes per cell histogram |
| `eda06_total_counts.png` | Total counts per cell histogram |
| `eda07_pct_mito.png` | Mitochondrial percentage histogram |
| `eda09_top_expressed.png` | Top 15 expressed genes |
| `eda10_top_variable.png` | Top 15 most variable genes |
| `eda11_detection_rate.png` | Gene detection rate distribution |
| `eda12_counts_vs_genes.png` | Total counts vs detected genes scatter |
| `eda13_markers_boxplot.png` | Expression of key lineage markers (boxplot) |
| `eda14_marker_means.png` | Mean expression of the 36-gene marker panel |
| `eda15_marker_corr.png` | Correlation heatmap between key markers |
| `eda16_pca_scree.png` | PCA scree plot (top 20 PCs) |
| `eda17_pc1_pc2_counts.png` | PC1 vs PC2 coloured by total counts |
| `eda18_pc1_pc3_genes.png` | PC1 vs PC3 coloured by detected genes |
| `eda19_pc2_pc3_mito.png` | PC2 vs PC3 coloured by mitochondrial % |
| `eda20_pc1_loadings.png` | Top 10 PC1 loadings |
| `eda21_pc2_loadings.png` | Top 10 PC2 loadings |
| `eda23_marker_pc1_corr.png` | Marker correlation with PC1 |
| `eda24_marker_pc2_corr.png` | Marker correlation with PC2 |
| `eda25_cd3d_cd8a.png` | CD3D vs CD8A scatter |
| `eda26_cd14_lyz.png` | CD14 vs LYZ scatter |
| `eda27_ms4a1_cd79a.png` | MS4A1 vs CD79A scatter |
| `eda28_gnly_nkg7.png` | GNLY vs NKG7 scatter |
| `eda29_hbb_ppbp.png` | HBB vs PPBP scatter |
| `marker_heatmap.png` | Marker expression by cluster (z-scored mean) |
| `pca_clusters_pc1_pc2.png` | PC1 vs PC2 coloured by cluster |
| `pca_clusters_pc1_pc3.png` | PC1 vs PC3 coloured by cluster |
| `silhouette_by_k.png` | Silhouette score by k |
### Tables — `outputs/tables/` (22 files)
| File | Content |
|---|---|
| `dataset_summary.csv` | Descriptive statistics of cell QC |
| `dataset_dtypes.csv` | Cells × genes counts |
| `correlation_matrix.csv` | Correlation matrix between key markers |
| `eda02_head5.csv` | First 5 cells, first 8 genes |
| `eda03_qc_head10.csv` | First 10 QC rows |
| `eda08_sparsity.csv` | Sparsity summary |
| `eda09_top_expressed.csv` | Top 15 expressed genes |
| `eda10_top_variable.csv` | Top 15 most variable genes |
| `eda14_marker_means.csv` | Mean expression of the marker panel |
| `eda16_pca_variance.csv` | PCA variance explained (top 20 PCs) |
| `eda20_pc1_loadings.csv` | Top 10 PC1 loadings |
| `eda21_pc2_loadings.csv` | Top 10 PC2 loadings |
| `eda22_qc_by_pc1.csv` | QC means by PC1 quartile |
| `eda23_marker_pc1_corr.csv` | Marker correlation with PC1 |
| `eda24_marker_pc2_corr.csv` | Marker correlation with PC2 |
| `eda30_group_summary.csv` | Expression summary by gene group |
| `cluster_table.csv` | Cluster sizes |
| `cluster_qc.csv` | Per-cluster QC means |
| `silhouette_by_k.csv` | Silhouette score by k |
| `marker_table.csv` | Per-cluster marker statistics (36 markers × 5 clusters) |
| `top_markers_per_cluster.csv` | Top 5 markers per cluster |
| `annotation_table.csv` | Putative cell type per cluster |
### Other files in this folder
| File | Content |
|---|---|
| `single-cell-rna-seq.ipynb` | **The notebook** — 40 code cells, 0 markdown cells, executed, no errors |
| `data/pbmc3k_subsample_log1p.csv` | The expression subsample (500 cells × 322 genes) |
| `data/pbmc3k_cell_qc.csv` | Per-cell QC table (500 rows) |
| `REPORT.md` | This report |
| `README.md` | Short README with how to run and the results table |
---
## 8. Limitations
1. **Subsample, not the full matrix.** 500 of 2,700 cells and 322 of 32,738 genes. Rare populations (e.g. dendritic cells, ~1–2% of PBMC) may be absent or merged into other clusters; no dendritic cluster was found here.
2. **k=5 is a choice, not the optimum.** Silhouette peaks at k=3 (0.4539) vs 0.3954 at k=5. Five clusters resolve the expected populations, but a reader who trusts silhouette alone would pick 3.
3. **Platelet cluster has 6 cells.** The PPBP/PF4 signal is unambiguous, but any statistic on 6 cells (e.g. its QC means) is fragile.
4. **Annotations are putative.** Labels rest on mean marker expression, not on a reference atlas or sorted populations. The B-cell cluster was initially mislabelled dendritic by the same rule (see §6.5) — the rule is fallible.
5. **Pre-filtered gene set.** The shipped genes are the top 300 by variance plus markers, so sparsity (39% zeros) and detection rates describe the filtered set, not the full transcriptome.
6. **No batch or doublet handling.** The subsample comes from one 10x run; no doublet detection or batch correction was done. Doublets (two cells in one droplet) would appear as mixed-marker cells.
7. **PCA + KMeans is a simple baseline.** It finds the broad populations but cannot resolve T-cell subtypes (CD4 vs CD8) — CD4 and CD8A both sit inside the single T-cell cluster.
8. **Not a medical tool.** This is a learning / portfolio notebook. It must not be used to assess immune status or to make health decisions.
---
## 9. How to run
```bash
# 1. Go to this folder
cd 55-single-cell-rna-seq
# 2. Use the project Python environment (pandas, matplotlib, seaborn, scikit-learn, scipy)
~/workspace/venv_nb/bin/python -m nbconvert --to notebook --execute \
single-cell-rna-seq.ipynb \
--output single-cell-rna-seq.ipynb \
--ExecutePreprocessor.timeout=1200
```
The notebook reads `data/pbmc3k_subsample_log1p.csv` and `data/pbmc3k_cell_qc.csv` (shipped in this folder). Running it regenerates all files under `outputs/figures/` and `outputs/tables/`. Runtime is under a minute.
---
