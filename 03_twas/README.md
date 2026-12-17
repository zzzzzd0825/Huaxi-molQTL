# `03_twas/`: Transcriptome-Wide Association Studies (`S-PrediXcan`)

Model filtering and multi-modality S-PrediXcan TWAS workflows across liver and skeletal muscle `OmiGA` prediction weights.

## Key Scripts

| Script | Role |
| --- | --- |
| `filter_predictdb_models.py` | Filter PredictDB SQLite databases by `OmiGA` cross-validation performance and feature QC |
| `run_spredixcan_two_tissue.sh` | Shell runner invoking `MetaXcan` `SPrediXcan.py` across 43 GWAS summary statistics |
| `joint_xwas_annotation.py` | Cross-modality TWAS feature annotation helper |
| `joint_xwas_molqtl.R` | Downstream multi-modality TWAS summary and FDR aggregation |
