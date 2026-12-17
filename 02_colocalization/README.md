# `02_colocalization/`: Single-Modality, Cross-Modality, and Multi-Trait Colocalization

Scripts for Bayesian colocalization (`coloc v5.2.3`, `moloc`, `HyPrColoc`, `ColocBoost`) between liver/muscle *cis*-molQTLs and GWAS summary statistics across 43 Huaxi cattle complex traits.

## Key Scripts

| Script | Role |
| --- | --- |
| `lead_window_prepare.R`, `lead_window_coloc.R` | Separate-modality `coloc.abf` within +/-1 Mb of 936 GCTA-COJO lead SNPs |
| `joint_cojo_abf.R` | Cross-modality `coloc.abf` within +/-1 Mb of COJO leads |
| `helpers.R`, `worker.R` | `moloc` and `HyPrColoc` posterior probability decompositions |
| `multimethod_common.R`, `multimethod_gwas.R`, `multimethod_phenotypes.R`, `multimethod_qtl.R`, `multimethod_boost.R` | Integrated multi-trait evaluation across `coloc`, `moloc`, `HyPrColoc`, and `ColocBoost` |
| `colocboost_numeric_guard.R` | Process-local stabilized generalized least-squares weight guard sourced by `multimethod_boost.R` |
| `bta6_coloc_susie_unified.R` | Fine-mapped `coloc.susie` unification at the BTA6 *LAP3*–*NCAPG*–*LCORL* locus |
