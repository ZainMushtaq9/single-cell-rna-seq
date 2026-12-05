# Single-Cell RNA-seq: PBMC Clustering

## 1. Title

**Single-Cell RNA-seq PBMC Clustering — Recovering Immune Cell Types from 500 Peripheral Blood Cells with PCA and KMeans**

## 2. Abstract

This project clusters single-cell RNA sequencing data from human peripheral blood mononuclear cells (PBMCs) to recover the main immune cell populations without any labels. The data are a 500-cell subsample of the PBMC 3k dataset (10x Genomics, 32,738 genes x 2,700 cells), reduced to 322 genes and log-normalised, with a per-cell quality-control table. The pipeline standardises expression, reduces it to the top 10 principal components (33.87% of variance), and clusters the cells with KMeans (k = 5, n_init = 20, random_state = 42). The result is five clusters with a silhouette score of **0.3954**, against a random-assignment baseline of **-0.1195** — a gap of 0.5149. Each cluster carries clean textbook markers, and a marker-set score annotates them as T cells (253 cells), monocytes (123), NK cells (64), platelets (6) and B cells (54). The clusters are stable across KMeans seeds (adjusted Rand index 0.9409–0.9944), and a final live prediction check assigns the first 3 cells to their clusters with **3/3 MATCH**. This is unsupervised clustering, so there is no accuracy metric: the silhouette of 0.3954 means the clusters are moderately separated and clearly better than random, but not tight. k = 3 scores higher on silhouette (0.4539) than k = 5, so 5 is a resolution choice that recovers the five expected PBMC populations, not the silhouette optimum.

## 3. Gap

A single-cell expression matrix is high-dimensional, sparse and unreadable in raw form: here 500 cells x 322 genes with 38.83% of entries equal to zero, and a single cell's expression alone says almost nothing about its identity. There are no labels, so a supervised classifier cannot be trained, and the cell types have to be recovered from the structure of the data itself. The gap this project closes is practical: going from a raw log-normalised count matrix to named, biologically interpretable cell populations — with an honest measure of how well separated those populations actually are, instead of a clustering that is reported without any baseline or stability check. Most quick clustering demos stop at the cluster plot; here the clustering is tested against a shuffled-label baseline, against other values of k, and across random seeds, and every cluster is checked for marker genes before it is given a name.

## 4. Innovation

The innovation is a complete, verified, end-to-end single-cell clustering pipeline in one notebook, built only from the data in front of it:

- **Full EDA before any modelling.** Quality control, sparsity, duplicate and missing-value checks, per-gene detection rates and marker-panel expression are all measured first, and the notebook proves the data need no cleaning (0 missing values, 0 duplicate barcodes, 0 cells outside the QC bands) instead of assuming it.
- **Dimensionality reduction tied to the biology.** PCA on standardised expression, with a scree plot and marker correlation with PC1 — PC1 is dominated by monocyte markers (CST3 -0.748, CD68 -0.674, LYZ -0.620) against the T-cell marker CD3D (+0.540), so the first component already separates the two largest lineages.
- **Clustering with a baseline, not just a score.** The headline silhouette of 0.3954 is reported next to a random-assignment baseline of -0.1195 (same cluster sizes, labels shuffled), so the reader can see the structure is real and how large the margin is.
- **Annotation from the data, not from a reference atlas.** Each cluster is tested gene by gene with Welch's t-tests against the rest of the cells, and the top markers are scored against canonical lineage gene sets (T, B, monocyte, NK, dendritic, platelet, erythroid). The annotation is labelled putative in the notebook, because no independent reference atlas was used.
- **Stability as a validation step.** The same clustering is re-run with five different KMeans seeds and compared with the adjusted Rand index (0.9409–0.9944), so the clusters are shown to be a property of the data, not of one lucky seed.

## 5. Methodology

1. **Load.** Expression matrix `pbmc3k_subsample_log1p.csv` (500 cells x 323 columns: cell barcode + 322 genes) and QC table `pbmc3k_cell_qc.csv` (500 rows: cell barcode, n_genes, total_counts, pct_mito). A 36-gene marker panel of canonical lineage genes is defined; all 36 are present.
2. **Explore.** Descriptive statistics of the QC table; missing-value and duplicate-barcode checks on both files; expression range, zero fraction and per-gene detection rates; histograms of detected genes, total counts and mitochondrial percentage; top expressed genes; mean expression of the 36-gene marker panel; correlation between ten key lineage markers; boxplots of CD3D, CD79A, CD14 and GNLY; correlation of detected genes with total counts.
3. **Clean.** A cleaning gate checks missing values, duplicates, marker presence and value range. Nothing needed removing: the subsample had already passed QC (200–5000 detected genes, mitochondrial reads under 10%), so all 500 cells were kept and the dataset is 100% ready.
4. **Reduce.** StandardScaler standardisation of the expression matrix, then PCA with 20 components for inspection (scree plot) and 50 components for the model. The top 10 PCs (33.87% of variance explained) are the clustering input, shape (500, 10).
5. **Cluster.** KMeans with k = 5, n_init = 20, random_state = 42 on the top 10 PCs. Silhouette score computed on the same 10-PC space.
6. **Baseline and k sweep.** A random baseline: the same cluster sizes with labels shuffled (RandomState 42), silhouette -0.1195. Silhouette computed for k = 2 to 8 to see how k = 5 compares.
7. **Marker discovery.** For every cluster and every gene, a Welch's t-test (unequal variances) of expression inside the cluster versus the rest, with mean difference recorded; the top 5 genes per cluster are reported and the top 3 per cluster are shown as a heatmap.
8. **Annotation.** Each cluster is scored against seven canonical marker sets by mean expression of the set's genes; the highest-scoring set names the cluster. The annotation is putative.
9. **Stability and QC.** KMeans re-run with seeds 0–4 and compared to the main run with the adjusted Rand index; per-cluster mean QC values (n_genes, total_counts, pct_mito) computed.
10. **Final check.** The trained KMeans model predicts the clusters of the first 3 cells from their top-10-PC coordinates and the predictions are compared with the clusters those cells received in the full run.

Tools: Python, pandas, NumPy, SciPy (Welch's t-test), scikit-learn (StandardScaler, PCA, KMeans, silhouette score, adjusted Rand index), matplotlib and seaborn.

## 6. Dataset

| Item | Detail |
|---|---|
| Origin | PBMC 3k peripheral blood mononuclear cells, filtered gene-barcode count matrix (10x Genomics, 32,738 genes x 2,700 cells) |
| Shipped files | `pbmc3k_subsample_log1p.csv`, `pbmc3k_cell_qc.csv` |
| Subsample | 500 cells passing QC, 322 genes (top 300 by variance plus a forced 36-gene marker panel), log-normalised |
| Expression shape | 500 cells x 322 genes |
| QC rows | 500 |
| Marker genes present | 36 of 36 |
| Expression value range | 0.0 to 7.792 |
| Zero fraction | 0.3883 (38.83% of the matrix is zero) |
| Median gene detected in | 66.5% of cells |
| Genes detected in at least 10 cells | 318 of 322 |
| Genes never detected in any cell | 1 |
| QC bands (subsample already passed) | 200–5000 detected genes, mitochondrial reads under 10% |
| Cells with n_genes < 200 | 0 |
| Cells with n_genes > 5000 | 0 |
| Cells with mito >= 10% | 0 |
| Missing values (expression and QC) | 0 |
| Duplicate cell barcodes | 0 |
| Cells before / after cleaning | 500 / 500 |

Cell QC descriptive statistics:

| Statistic | n_genes | total_counts | pct_mito |
|---|---|---|---|
| mean | 837.22 | 2345.03 | 2.20 |
| std | 280.39 | 1109.76 | 1.03 |
| min | 212.00 | 568.00 | 0.00 |
| 25% | 684.25 | 1741.50 | 1.53 |
| 50% (median) | 808.00 | 2178.00 | 2.03 |
| 75% | 941.00 | 2771.25 | 2.61 |
| max | 3315.00 | 15301.00 | 8.80 |

Top 10 expressed genes (mean log-normalised expression): MALAT1 5.831, TMSB4X 5.607, B2M 5.587, RPL10 5.256, RPL13 5.130, RPL13A 5.120, RPS2 4.915, RPS6 4.868, RPS18 4.756, RPS3 4.692.

## 7. Results

### 7.1 Headline

| Model | Metric | Value |
|---|---|---|
| KMeans k = 5 on top 10 PCs | silhouette | **0.3954** |
| Random-assignment baseline (same sizes, shuffled labels) | silhouette | -0.1195 |
| Gap over random | — | 0.5149 |
| Best silhouette by k | k = 3 | 0.4539 |
| Cells | n | 500 |
| Clusters | k | 5 |
| Cluster sizes | — | 253, 123, 64, 6, 54 |

This is unsupervised clustering, so there is no accuracy metric. A silhouette of 0.3954 means moderate separation: the clusters are real structure, clearly above the random baseline, but they are not tight.

### 7.2 Silhouette by k

| k | Silhouette |
|---|---|
| 2 | 0.4505 |
| 3 | 0.4539 |
| 4 | 0.3643 |
| 5 | 0.3954 |
| 6 | 0.2856 |
| 7 | 0.2282 |
| 8 | 0.2147 |

Silhouette peaks at k = 3 (0.4539) and falls as k grows past 5. k = 5 was chosen because it resolves the five expected PBMC populations (T, B, monocyte, NK, platelet), not because it is the silhouette optimum — that trade-off is stated openly.

![Silhouette score by k](figures/fig_11_silhouette_by_k.png)

### 7.3 PCA variance explained

| PC | Variance explained | Cumulative |
|---|---|---|
| PC1 | 0.1428 | 0.1428 |
| PC2 | 0.0685 | 0.2113 |
| PC3 | 0.0367 | 0.2480 |
| PC4 | 0.0233 | 0.2713 |
| PC5 | 0.0163 | 0.2876 |
| PC6 | 0.0130 | 0.3007 |
| PC7 | 0.0101 | 0.3108 |
| PC8 | 0.0097 | 0.3205 |
| PC9 | 0.0093 | 0.3298 |
| PC10 | 0.0090 | 0.3387 |

PC1–10 explain 0.3387 of the variance; all 50 PCs explain 0.5814. PC1 alone (14.28%) carries the monocyte-versus-T-cell axis.

![PCA scree plot (top 20 PCs)](figures/fig_08_pca_scree_plot.png)

![PCA scatter, PC1 vs PC2 (unlabelled)](figures/fig_09_pca_scatter_unlabelled.png)

### 7.4 Clusters and annotation

| Cluster | Annotation | n | Share | Top marker | Mean in cluster | Mean in rest |
|---|---|---|---|---|---|---|
| 0 | T cell | 253 | 50.6% | CD3D | 2.42 | 0.56 |
| 1 | Monocyte | 123 | 24.6% | LYZ | 5.18 | 1.05 |
| 2 | NK cell | 64 | 12.8% | NKG7 | 4.70 | 0.46 |
| 3 | Platelet | 6 | 1.2% | PPBP | 7.09 | 0.06 |
| 4 | B cell | 54 | 10.8% | HLA-DRA | 4.92 | 1.46 |

Top 5 marker genes per cluster (by mean difference versus the rest, Welch's t-test):

| Cluster | Top 5 markers |
|---|---|
| 0 (T cell) | CD3D, LDHB, LTB, IL32, CD3E |
| 1 (Monocyte) | LYZ, S100A9, CST3, TYROBP, S100A8 |
| 2 (NK cell) | NKG7, CCL5, GNLY, GZMB, PRF1 |
| 3 (Platelet) | PPBP, PF4, GPX1, CCL5, TIMP1 |
| 4 (B cell) | HLA-DRA, CD79A, CD74, HLA-DPB1, HLA-DPA1 |

Marker-set scores used for annotation (top 3 sets per cluster):

| Cluster | Assigned | Top scores |
|---|---|---|
| 0 | T cell | T cell 1.12, Monocyte 0.24, NK cell 0.20 |
| 1 | Monocyte | Monocyte 2.58, B cell 1.01, NK cell 0.31 |
| 2 | NK cell | NK cell 2.44, T cell 0.64, Monocyte 0.21 |
| 3 | Platelet | Platelet 6.46, Monocyte 0.69, B cell 0.47 |
| 4 | B cell | B cell 2.72, T cell 0.31, Monocyte 0.24 |

![PCA scatter by cluster, PC1 vs PC2](figures/fig_13_pca_scatter_by_cluster_pc1_pc2.png)

![PCA scatter by cluster, PC1 vs PC3](figures/fig_14_pca_scatter_by_cluster_pc1_pc3.png)

![Top marker genes per cluster (mean log-expression)](figures/fig_12_top_marker_genes_per_cluster.png)

### 7.5 Marker correlations confirm the biology

Correlation between key lineage markers (selected values):

| Pair | Correlation |
|---|---|
| CD79A – MS4A1 (B cell) | 0.66 |
| CD14 – LYZ (monocyte) | 0.65 |
| GNLY – NKG7 (NK cell) | 0.59 |
| CD3D – CD8A (T cell) | 0.29 |
| CD3D – LYZ (T vs monocyte) | -0.42 |
| CD3D – CD14 (T vs monocyte) | -0.35 |

Markers of the same lineage correlate positively; markers of different lineages correlate negatively — the expected pattern if the clusters are real cell types and not artefacts of the algorithm.

![Correlation between key lineage markers](figures/fig_06_lineage_marker_correlation.png)

![Expression of key lineage markers](figures/fig_07_key_lineage_markers.png)

### 7.6 Per-cluster QC

| Cluster | Mean n_genes | Mean total_counts | Mean pct_mito |
|---|---|---|---|
| 0 (T cell) | 834.26 | 2452.70 | 2.04 |
| 1 (Monocyte) | 962.07 | 2751.09 | 2.33 |
| 2 (NK cell) | 825.39 | 1901.62 | 2.41 |
| 3 (Platelet) | 285.33 | 677.50 | 2.01 |
| 4 (B cell) | 642.07 | 1626.46 | 2.45 |

The platelet cluster has far fewer detected genes (285.33) and far lower total counts (677.50) than the others — consistent with platelets, which carry little RNA. Mitochondrial percentage is low and similar across all clusters (2.01–2.45%), so no cluster is a low-quality or dying-cell artefact.

### 7.7 EDA figures

![Detected genes per cell](figures/fig_01_detected_genes_per_cell.png)

![Total counts per cell](figures/fig_02_total_counts_per_cell.png)

![Mitochondrial percentage per cell](figures/fig_03_mitochondrial_percentage.png)

![Top 10 expressed genes](figures/fig_04_top10_expressed_genes.png)

![Mean expression of the 36-gene marker panel](figures/fig_05_marker_panel_mean_expression.png)

![Detected genes vs total counts per cell](figures/fig_10_detected_genes_vs_total_counts.png)

Detected genes and total counts correlate at 0.9505 — cells with more reads detect more genes, as expected, so neither QC variable alone separates cell types.

## 8. Validation

- **Silhouette (k = 5): 0.3954.** Moderate separation. Silhouette runs from -1 to 1; 0.3954 sits well above 0 but far from 1, so the clusters are real but not tight — cells sit closer to their own cluster than to neighbours, but the boundaries are not sharp.
- **Random baseline: -0.1195.** Shuffling the labels while keeping the same cluster sizes gives a negative silhouette, i.e. worse than no structure at all. The gap of 0.5149 over random is the evidence that the clustering found real structure rather than noise.
- **k sweep:** silhouette peaks at k = 3 (0.4539), then k = 2 (0.4505), then k = 5 (0.3954), falling to 0.2147 at k = 8. This tells us the data's coarsest structure is three broad groups, and splitting to five costs some separation — the price of resolving the five expected PBMC populations.
- **Seed stability (adjusted Rand index vs the main run):** seed 0 = 0.9944, seed 1 = 0.9944, seed 2 = 0.9409, seed 3 = 0.9944, seed 4 = 0.9409. The clustering is essentially the same under every seed, so the result is not a lucky initialisation.
- **Recorded validation score:** `cv_score` in `results_summary.csv` is 0.4539, equal to the best silhouette across k (k = 3). It is recorded as the validation reference for the run, not as a k-fold cross-validation score — there is no labelled target to fold over in unsupervised clustering.
- **Biological cross-check:** every cluster's top markers are textbook lineage genes (CD3D/CD3E for T cells, LYZ/S100A9 for monocytes, NKG7/GNLY for NK cells, PPBP/PF4 for platelets, HLA-DRA/CD79A for B cells), and same-lineage markers correlate positively while cross-lineage markers correlate negatively.

### What the silhouette and the baseline do and do not prove

The silhouette plus the random baseline prove that the five groups are real structure in the top-10-PC space and not an artefact of the algorithm or the seed. They do **not** prove that five is the true number of cell types (k = 3 separates better), they do **not** prove the annotation labels are correct (the labels are putative, scored from marker sets, with no independent reference atlas), and they do **not** measure classification performance — there are no true labels, so no accuracy-style metric exists for this task.

### Overfit / underfit verdict

**Neither overfit nor underfit in the supervised sense, with a resolution trade-off to note.** There is no train/test split and no label to memorise, so classic overfitting does not apply; the seed-stability check (ARI ≥ 0.9409) rules out a fragile, seed-specific solution. The underfit risk is real but bounded: the top 10 PCs capture only 33.87% of the variance, and the higher silhouette at k = 3 shows the five-cluster solution splits some broader structure. The platelet cluster (n = 6) is a genuine rare population — its markers PPBP (7.09 vs 0.06) and PF4 (5.82 vs 0.03) are the strongest signals in the whole analysis — but with only 6 cells it is the least certain group. Verdict: **a stable, moderately separated five-cluster solution that recovers the expected PBMC populations; k = 5 is a resolution choice, not the optimum, and the platelet group should be treated as provisional until confirmed on more cells.**

## 9. Final Prediction Demo + Verdict

The trained KMeans model assigns the first 3 cells to clusters from their top-10-PC coordinates, compared with the clusters those cells received in the full run:

| Cell | Barcode | Predicted | Assigned | Result | Top gene |
|---|---|---|---|---|---|
| 1 | AAATCAACGGAAGC-1 | Cluster 0 (T cell) | 0 | MATCH | MALAT1 |
| 2 | AAATCAACTCGCAA-1 | Cluster 0 (T cell) | 0 | MATCH | MALAT1 |
| 3 | AAATCCCTCCACAA-1 | Cluster 2 (NK cell) | 2 | MATCH | RPL13 |

**Match: 3 / 3.**

**Verdict:** the demo passes. The trained model matches the full-run assignment for all three sampled cells, including a cell from the smaller NK cluster, which shows the prediction path (new cell → standardised expression → top 10 PCs → nearest KMeans centroid) works end to end. Three cells are a small demo, not a validation set — the real evidence for the clustering is the silhouette against the random baseline and the seed stability in Section 8.

## 10. Future Plan

1. **More cells.** Re-run on the full 2,700-cell PBMC 3k matrix (and on more genes than the 322-gene subsample) to confirm the platelet cluster, which rests on only 6 cells here, and to test whether finer populations (e.g. CD4 vs CD8 T cells, classical vs non-classical monocytes) separate.
2. **Better dimensionality reduction.** Compare PCA with UMAP/t-SNE visualisations and with a graph-based method (Louvain/Leiden on a nearest-neighbour graph) to see whether the five populations hold under a different geometry.
3. **Resolve the k = 3 vs k = 5 question.** Run hierarchical clustering and a stability analysis across k to decide whether the three broad groups split cleanly into five, and report the silhouette cost of each split.
4. **Independent annotation.** Validate the putative labels against an independent reference atlas or a labelled PBMC reference instead of marker sets alone.
5. **Doublet and ambient-RNA checks.** Add doublet detection and ambient-RNA correction, which the current pipeline does not include, before trusting the smallest cluster.
6. **More variance.** Test more PCs (e.g. top 20 or 30) as the clustering input, since the top 10 capture only 33.87% of the variance.

## 11. References

- 10x Genomics — PBMC 3k dataset: peripheral blood mononuclear cells, filtered gene-barcode count matrix, 32,738 genes x 2,700 cells (public reference dataset; the 500-cell, 322-gene log-normalised subsample used here is derived from it).
- Pedregosa, F. et al. — Scikit-learn: Machine Learning in Python. Journal of Machine Learning Research 12, 2011. (StandardScaler, PCA, KMeans, silhouette score, adjusted Rand index.)
- McKinney, W. — Data Structures for Statistical Computing in Python (pandas), 2010.
- Harris, C. R. et al. — Array programming with NumPy. Nature 585, 2020.
- Virtanen, P. et al. — SciPy 1.0: Fundamental Algorithms for Scientific Computing in Python. Nature Methods 17, 2020. (Welch's t-test.)
- Hunter, J. D. — Matplotlib: A 2D Graphics Environment. Computing in Science & Engineering 9, 2007.
- Waskom, M. — seaborn: statistical data visualization. Journal of Open Source Software 6, 2021.
- Rousseeuw, P. J. — Silhouettes: A graphical aid to the interpretation and validation of cluster analysis. Journal of Computational and Applied Mathematics 20, 1987.
- Hubert, L. and Arabie, P. — Comparing partitions. Journal of Classification 2, 1985. (Adjusted Rand index.)

## 12. Reproducibility

- **Notebook:** `55-single-cell-rna-seq-github.ipynb` — 34 code cells, 0 markdown cells, 0 comments, all 34 cells executed with stored outputs, 0 error outputs. Run top to bottom.
- **Data files (in the project folder):** `pbmc3k_subsample_log1p.csv` (500 cells x 322 genes, log-normalised), `pbmc3k_cell_qc.csv` (500 rows of per-cell QC). The notebook looks for them in the current folder first.
- **Random seeds:** KMeans `random_state=42`, `n_init=20`; PCA `random_state=42`; random baseline `RandomState(42)`; stability seeds 0–4. Re-running with the same seeds gives the same clusters (ARI 0.9409–0.9944 across seeds).
- **Environment:** Python 3 with pandas, NumPy, SciPy, scikit-learn, matplotlib and seaborn.
- **Results file:** `results_summary.csv` — model "KMeans k=5 on top 10 PCs", metric "silhouette", metric_value 0.3954, silhouette_k3 0.4539, silhouette_random_baseline -0.1195, n_cells 500, n_clusters 5, cv_score 0.4539.
- **Figures:** 14 PNGs in `figures/`, extracted from the notebook's stored outputs: QC histograms (fig_01–03), top genes and marker panel (fig_04–05), marker correlation and boxplots (fig_06–07), PCA scree and scatter (fig_08–09), genes vs counts (fig_10), silhouette by k (fig_11), marker heatmap (fig_12), cluster scatters (fig_13–14).
