# `07_alphagenome2/`: AlphaGenome 2 Sequence & Variant Effect Predictions

Evaluation pipeline using `alphagenome==2.0.0` (requiring `ALPHAGENOME_API_KEY`) for human 1-Mb orthologous single-cell RNA scoring, bovine `ARS-UCD1.2` 16,384-bp scATAC-seq accessibility deltas, and total-vs-poly(A)+ RNA splicing PSI predictions.

## Run Order

1. `01_run_human_ortholog_cell_scoring.py`: run 1-Mb GRCh38 orthologous single-cell gene expression scoring.
2. `02_run_bovine_native_seq_cell_eval.py`: run 16,384-bp ARS-UCD1.2 single-cell ATAC variant scoring.
3. `03_eval_lap3_317skip_cells.py` and `04_eval_smdt1_chain_cells.py`: predict total vs poly(A)+ splice-junction ratios confirming NMD clearance of *LAP3* vs stability of *SMDT1*.
