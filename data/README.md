# Data

Raw data are not stored in this repository. Download `GSE210077_RAW.tar` from GEO (GSE210077) and place files for samples `6854-13` and `6854-32` into:

- `data/raw/6854-13/` — `matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`
- `data/raw/6854-32/` — `matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`

Then run notebooks in order: `01_loading_qc.ipynb` → `02_norm_pca.ipynb` → `03_annotation.ipynb`.