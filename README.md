# Single-nucleus RNA-seq analysis of healthy and fibrotic human liver

Final project, Single-cell transcriptomics (MSU Faculty of Biology, Fall 2026).

## 1. Dataset

- **Accession:** GEO GSE210077
- **Publication:** Watson BR, Paul B, Rahman RU, et al. Spatial transcriptomics of healthy and fibrotic human liver at single-cell resolution. *Nat Commun*. 2025;16(1):319. PMID: 39747812.
- **Technology:** snRNA-seq, 10x Genomics, Illumina NextSeq 500.
- **Subset used:** two representative samples from the 40-sample series:
  - `6854-13` — Healthy (donor 1, AM042, female, 51–60 years)
  - `6854-32` — Fibrosis F4 (donor 4, AM031, male, 51–60 years)
- **Files:** raw Cell Ranger output (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`) from the GEO archive `GSE210077_RAW.tar`.
- **Size:** raw matrices contain 2 082 996 barcodes (Healthy) and 1 075 899 barcodes (Fibrosis), 3 158 895 total, 75 777 genes. After empty-droplet removal, QC, and doublet removal: **9 786 nuclei** (5 301 Healthy, 4 485 Fibrosis).
- **Why only two samples:** to keep the analysis tractable in Colab while retaining a direct Healthy vs Fibrosis comparison. 

## 2. Why this dataset

The liver is the primary site of drug metabolism, and my Master's research is in pharmacogenetics — genotyping cytochrome P450 genes (mainly `CYP2D6` and `CYP2B6`) and predicting drug-metabolism phenotypes. This dataset lets me ask a question directly relevant to that work: **are CYP genes expressed specifically in hepatocytes, and does their expression change in fibrotic injury?**

The original publication focused on spatial zonation and fibrotic remodeling using MERFISH + snRNA-seq. Re-analysing the snRNA-seq part with a standard Scanpy pipeline lets me:

1. reproduce the major cell types of the liver;
2. test whether CYP genes are hepatocyte-specific;
3. compare CYP expression between healthy and fibrotic tissue.

### Biological context

- **Tissue:** human liver, healthy margins of surgical resections and fibrotic (F4 cirrhosis) tissue.
- **Conditions:** Healthy vs Fibrosis F4.
- **Expected cell types (from literature, before analysis):** hepatocytes (zones 1–3), macrophages (Kupffer cells), hepatic stellate cells (HSCs), endothelial cells, cholangiocytes, T/NK cells, neutrophils.

### Expected markers (prior)

| Cell type | Markers |
|---|---|
| Hepatocytes | ALB, APOA1, TTR, HP, CPS1 |
| Macrophages | CD74, CD68, C1QA, CSF1R |
| HSCs | PDGFRB, LAMB1, COL1A1, ACTA2 |
| Endothelial | PECAM1, VWF, DNASE1L3 |
| T/NK cells | PTPRC, CD3E, NKG7 |
| Cholangiocytes | KRT7, KRT19, SOX9 |
| Neutrophils | CSF3R, SRGN, PREX1 |

### Batches and conditions

Two samples = two batches (donor + condition). Batch is confounded with condition (one healthy donor, one fibrotic donor).

## 3. Pipeline

### 3.1 Loading and QC (`01_loading_qc.ipynb`)

1. **Loading.** Unpack `GSE210077_RAW.tar`, place files for `6854-13` and `6854-32` in separate folders, read with `sc.read_10x_mtx`, make gene names unique, prefix barcodes with sample ID, concatenate with `join="outer", merge="same"`. Assert integer counts. Keep raw counts in `layers["counts"]`.
2. **Empty-droplet removal.** Knee plots for UMI and genes (log-log, threshold lines at 300). Threshold 300 UMI / 300 genes chosen at the knee; applied per sample. This removes ~99.7% of barcodes (3 158 895 → 9 786 after full QC).
3. **Quality control.** Mitochondrial fraction computed per sample; violin/histogram plots; thresholds: ≥300 genes, ≤10% mitochondrial reads (matching Watson et al.). Number of nuclei removed reported per sample.
4. **Doublets.** Scrublet on raw counts per sample; 2 doublets predicted and removed (9 788 → 9 786).
5. **Raw counts** preserved in `layers["counts"]` before any transformation.

### 3.2 Normalization, PCA, Harmony, clustering (`02_norm_pca.ipynb`)

6. **Normalization:** `sc.pp.normalize_total(target_sum=1e4)` + `sc.pp.log1p`.
7. **HVG:** 2 000 highly variable genes with `batch_key='condition'`.
8. **Scaling and PCA:** `sc.pp.scale(max_value=10)`, `sc.tl.pca(n_comps=50, svd_solver='arpack')`.
9. **Batch correction:** Harmony (`sc.external.pp.harmony_integrate(key='batch')`) on the PCA embedding.
10. **Graph and UMAP:** kNN graph on `X_pca_harmony` (`n_neighbors=15`), UMAP.
11. **Clustering:** Leiden at two resolutions — `res=0.5` (9 clusters, kept as main annotation) and `res=1.0` (14 clusters, used to explore sub-structure).
12. **Reproducibility:** `random_state=42` fixed for PCA, neighbors, UMAP and Leiden. With this seed, `res=0.5` yields 9 clusters and `res=1.0` yields 14 clusters stably across runs.

### 3.3 Annotation and pharmacogenetics (`03_annotation.ipynb`)

13. **Marker UMAPs:** known markers from Watson et al. plotted on UMAP (ALB, APOA1, TTR, HP; CD74, CD68, C1QA, CSF1R; PDGFRB, LAMB1, COL1A1, ACTA2; PECAM1, VWF, DNASE1L3; PTPRC, CD3E, NKG7; KRT7, KRT19, SOX9; EPCAM, KRT18).
14. **Final annotation (9 clusters, res=0.5):** Hepatocytes, Hepatocytes (Zone 1), Hepatocytes (Zone 2), Hepatocytes (Zone 3), Endothelial, HSCs, Macrophages, Immune (T/NK/B) cells, Cholangiocytes.
15. **Dot plot** of marker genes per annotated cell type.
16. **CYP expression:** dot plot of `CYP2D6`, `CYP2B6`, `CYP2E1`, `CYP1A2`, `CYP3A4` across cell types; violin plots Healthy vs Fibrosis; CYP-positive fraction and violin plots within hepatocyte clusters.
17. **Composition:** bar plot of cell-type proportions per condition.

## 4. Results

- **Cell-type atlas:** UMAP shows clear separation of hepatocytes, macrophages, HSCs, endothelial cells, T/NK cells, cholangiocytes. Hepatocytes split into several clusters corresponding to zone-like/metabolic states, consistent with Watson et al.
- **CYP450 expression:** dot plot confirms that `CYP2D6`, `CYP2B6`, `CYP2E1`, `CYP1A2` and `CYP3A4` are expressed predominantly in hepatocytes, as expected for drug-metabolizing enzymes.
- **CYP zonation within hepatocytes:** fraction of CYP-positive cells differs by cluster — `CYP1A2`, `CYP2E1` and `CYP3A4` peak in Zone 3-like cells (43.0%, 89.7%, 87.8%), `CYP2B6` is highest in Zone 2-like cells (71.6%), `CYP3A4` drops in Zone 2 (22.0%); `CYP2D6` is low across all clusters (5–40%), consistent with weak nuclear detection in snRNA-seq.
- **Fibrosis effect:** violin plots show a trend toward lower expression of `CYP2E1` and `CYP3A4` in fibrosis compared with healthy liver, consistent with impaired drug metabolism in chronic liver injury.
- **Comparison with Watson et al. (2025):** major cell types agree; the authors additionally resolved spatial zonation and fibrotic hepatocyte states using MERFISH, which snRNA-seq alone cannot fully reproduce.

## 5. Reproducibility

- **Data:** download `GSE210077_RAW.tar` from GEO, extract files for `6854-13` and `6854-32` into `data/raw/6854-13/` and `data/raw/6854-32/` as `matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`.
- **Order of notebooks:**
  1. `01_loading_qc.ipynb` — loading, knee plots, QC, Scrublet → `liver_qc.h5ad`
  2. `02_norm_pca.ipynb` — normalization, HVG, PCA, Harmony, Leiden → `liver_clustered.h5ad`
  3. `03_annotation.ipynb` — markers, annotation, CYP analysis, composition → `liver_final.h5ad`
- **Seed:** `random_state=42` for PCA, neighbors, UMAP, Leiden.
- **Figures:** saved in `figures/` (knee plots, QC distributions, UMAP by cluster/condition, marker dot plot, CYP dot plot, CYP violin plots by condition and by hepatocyte cluster, composition bar plot).

## 6. Limitations

- Only two samples (one healthy, one fibrotic); composition differences are descriptive, no formal statistics.
- snRNA-seq captures nuclear RNA; CYP enzymes are cytoplasmic, so absolute CYP levels are underestimated (particularly `CYP2D6`). Relative comparisons remain valid because both samples were processed identically.
- Ambient RNA removal (SoupX) was not applied; strict QC thresholds mitigate but do not eliminate this.
- Spatial information (MERFISH) is not used; zonation is inferred only from expression clusters.
- Cluster numbering depends on the fixed seed; with `random_state=42`, `res=0.5` gives 9 clusters and `res=1.0` gives 14.
