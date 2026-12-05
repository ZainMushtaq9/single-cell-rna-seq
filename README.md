# Single-Cell RNA-seq: PBMC Clustering

Unsupervised clustering of single-cell RNA sequencing data from human peripheral blood mononuclear cells (PBMCs) — recovering the main immune cell populations without any labels.

## Headline result

| Model | Metric | Value |
|---|---|---|
| KMeans k = 5 on top 10 PCs | silhouette | **0.3954** |
| Random-assignment baseline (same sizes, shuffled labels) | silhouette | -0.1195 |
| Gap over random | — | 0.5149 |
| Best silhouette by k | k = 3 | 0.4539 |
| Cells | n | 500 |
| Clusters | k | 5 |

This is unsupervised clustering, so there is no accuracy metric. A silhouette of **0.3954** against a random baseline of **-0.1195** means the clusters are moderately separated and clearly better than random, but not tight.

## The five clusters

| Cluster | Cell type | Cells | Share | Top marker |
|---|---|---|---|---|
| 0 | T cell | 253 | 50.6% | CD3D |
| 1 | Monocyte | 123 | 24.6% | LYZ |
| 2 | NK cell | 64 | 12.8% | NKG7 |
| 3 | Platelet | 6 | 1.2% | PPBP |
| 4 | B cell | 54 | 10.8% | HLA-DRA |

Each cluster's top markers are textbook lineage genes, and the annotation is labelled putative — it is scored from marker sets, with no independent reference atlas used.

## What the numbers say

- **Silhouette by k:** k = 2 → 0.4505, k = 3 → 0.4539, k = 4 → 0.3643, k = 5 → 0.3954, k = 6 → 0.2856, k = 7 → 0.2282, k = 8 → 0.2147. k = 5 is a resolution choice that recovers the five expected PBMC populations, not the silhouette optimum (k = 3 scores higher).
- **Stable across seeds:** re-running KMeans with seeds 0–4 gives an adjusted Rand index of 0.9409–0.9944 against the main run.
- **PCs:** the top 10 PCs explain 33.87% of the variance; PC1 alone (14.28%) separates monocytes from T cells.
- **Final prediction demo:** the trained model assigns the first 3 cells to their clusters — **3/3 MATCH**.

## Pipeline

1. Load the 500-cell x 322-gene log-normalised expression matrix and the per-cell QC table (0 missing values, 0 duplicate barcodes, 0 cells outside the QC bands — the dataset is 100% ready, nothing needed removing).
2. Explore: QC statistics, sparsity (38.83% zeros), top expressed genes, marker-panel expression, lineage-marker correlations.
3. Standardise expression, run PCA, cluster the top 10 PCs with KMeans (k = 5, n_init = 20).
4. Validate against a shuffled-label baseline, a k sweep (2–8), and five random seeds.
5. Find marker genes per cluster with Welch's t-tests and annotate clusters from canonical lineage gene sets.

## Results in pictures

![Silhouette score by k](figures/fig_11_silhouette_by_k.png)

![PCA scatter by cluster, PC1 vs PC2](figures/fig_13_pca_scatter_by_cluster_pc1_pc2.png)

![Top marker genes per cluster](figures/fig_12_top_marker_genes_per_cluster.png)

![PCA scree plot](figures/fig_08_pca_scree_plot.png)

![Marker correlation](figures/fig_06_lineage_marker_correlation.png)

![Detected genes per cell](figures/fig_01_detected_genes_per_cell.png)

![Total counts per cell](figures/fig_02_total_counts_per_cell.png)

![Mitochondrial percentage per cell](figures/fig_03_mitochondrial_percentage.png)

![Top 10 expressed genes](figures/fig_04_top10_expressed_genes.png)

![Mean expression of the 36-gene marker panel](figures/fig_05_marker_panel_mean_expression.png)

![Expression of key lineage markers](figures/fig_07_key_lineage_markers.png)

![PCA scatter, PC1 vs PC2 (unlabelled)](figures/fig_09_pca_scatter_unlabelled.png)

![Detected genes vs total counts per cell](figures/fig_10_detected_genes_vs_total_counts.png)

![PCA scatter by cluster, PC1 vs PC3](figures/fig_14_pca_scatter_by_cluster_pc1_pc3.png)

## Files

- `55-single-cell-rna-seq-github.ipynb` — the full notebook: 34 code cells, 0 markdown cells, 0 comments, all executed with stored outputs.
- `REPORT.md` — the full write-up: gap, innovation, methodology, dataset, results, validation, prediction demo, future plan, references, reproducibility.
- `figures/` — 14 PNG figures extracted from the notebook's stored outputs.
- Data files (in the project folder): `pbmc3k_subsample_log1p.csv`, `pbmc3k_cell_qc.csv`.

## Reproducibility

Run the notebook top to bottom. Random seeds are fixed (KMeans `random_state=42`, `n_init=20`; PCA `random_state=42`; baseline `RandomState(42)`). Python 3 with pandas, NumPy, SciPy, scikit-learn, matplotlib and seaborn. Full details in `REPORT.md`.
