# Huaxi cattle *cis*-molQTL analysis code

Code repository accompanying the manuscript:

> **Molecular quantitative trait loci link gene expression and RNA processing to complex traits in beef cattle**
> Zhida Zhao#, Qunhao Niu#, Yingxiao Su#, Huanhuan Gong, Wenxuan Zhang, Yanhao Gao, Xue Gao, Bo Zhu, Lupei Zhang, Huijiang Gao, Junya Li*, Yan Chen* & Lingyang Xu*

This release is synchronized with the final manuscript across all seven RNA phenotypes: `gene expression (eQTL)`, `exon expression (exonQTL; filename prefix exQTL in Zenodo)`, `isoform abundance (isoQTL)`, `splicing (sQTL)`, `RNA stability (stQTL)`, `alternative polyadenylation (apaQTL)`, and `RNA editing (edQTL)`.

## Repository layout

| Directory | Analysis scope & key entry points |
| --- | --- |
| `01_mapping/` | Single-modality `QTLtools v1.3.1` shell driver (`run_single_modality_qtltools.sh`) and cross-modality `tensorqtl==1.0.10` shell & Python pipelines (`run_cross_modality_mapping.sh`, `leave_one_layer_out.py`, `cached_conditional.py`, `mapping_validation.py`); see `01_mapping/README.md` |
| `02_colocalization/` | Separate & cross-modality `coloc.abf` within ±1 Mb of GCTA-COJO leads (`lead_window_coloc.R`, `joint_cojo_abf.R`), multi-trait `moloc`/`HyPrColoc`/`ColocBoost` (`worker.R`, `multimethod_boost.R`, `colocboost_numeric_guard.R`), and BTA6 `coloc.susie` (`bta6_coloc_susie_unified.R`); see `02_colocalization/README.md` |
| `03_twas/` | S-PrediXcan TWAS model filtering and association scanning (`filter_predictdb_models.py`, `run_spredixcan_two_tissue.sh`, `joint_xwas_molqtl.R`); see `03_twas/README.md` |
| `04_epigenomics_abc/` | Liver (power-law contact, ABC >= 0.016) and skeletal muscle (5-kb Hi-C contact, ABC >= 0.025) Activity-by-Contact enhancer-gene predictions (`run_abc_genome_muscle_hic.sh`, `build_cattle_ref_muscle.py`, `abc_map_variants.py`, `muscle_abc_eqtl_enrichment.py`); see `04_epigenomics_abc/README.md` |
| `05_locus_lmm_and_replication/` | Expression-adjusted paired GRM-REML (`expression_adjustment_lmm.py`), locus-level GRM-REML for *MPRIP*/*GHITM*/*GID4* and *LAP3*/*SMDT1* (`locus_reml_refit_targets.py`, `lap3_constitutive_exon_counts.py`, `lap3_constitutive_reml_models.py`), and CattleGTEx Phase 1 replication (`cattlegtex_phase1_replication.py`); see `05_locus_lmm_and_replication/README.md` |
| `06_allelic_splicing_and_structure/` | WASP2 v1.4.0 splice-aware allele-specific splicing for *SMDT1* and *LAP3* (`smdt1_run_wasp2_region.sh`, `lap3_run_wasp2_one.sh`, `fix_wasp_total.py`, `filter_unspliced_pairs.py`, `lap3_concordant_cmh_and_power.py`), *SMDT1* AlphaFold 3 interface geometry (`smdt1_af3_*.py`), and *LAP3* GTEx v8, EIF4A3 depletion (SRP117312), and vertebrate conservation (`lap3_gtex_eif4a3_homology.py`); see `06_allelic_splicing_and_structure/README.md` |
| `07_alphagenome2/` | AlphaGenome 2 v2.0.0 1-Mb human ortholog single-cell RNA scoring, 16,384-bp ARS-UCD1.2 scATAC-seq predictions, and total-vs-poly(A)+ splicing PSI predictions (`01_run_human_ortholog_cell_scoring.py` – `04_eval_smdt1_chain_cells.py`); see `07_alphagenome2/README.md` |
| `08_figures/` | Standalone per-subpanel plotting scripts (`Fig1/Fig1a.R`–`Fig6/Fig6g.R`, `Fig4/Fig4g.py`, and `FigS1/FigS1a.R`–`FigS7/FigS7g.R`; `94` subpanels total, without multi-panel assembly wrappers), batch shell driver (`run_all_figures.sh`), shared visual helpers (`common/`, `Fig1_common.R`–`Fig6_common.R`), and subpanel index (`08_figures/README.md`) |
| `config/` | Environment path template (`paths.example.sh`) and R package bootstrapper (`install_r_packages.R`) |

## Associated data and accession numbers

- **Zenodo summary statistics, downstream catalogs & source data**: [10.5281/zenodo.23967374](https://doi.org/10.5281/zenodo.23967374) (liver & muscle *cis*-molQTLs across all 7 RNA phenotypes, 43-trait GWAS summary statistics, `Huaxi_molQTL_source_data.tar.gz`, and `Huaxi_molQTL_downstream_catalogs.tar.gz`).
- **RNA-seq & epigenomics (NGDC)**: Subset of Huaxi cattle RNA-seq datasets under GSA `CRA043855` (BioProject `PRJCA061624`); ATAC-seq, WGBS, ChIP-seq, and Hi-C epigenomic datasets under BioProjects `PRJCA017331`, `PRJCA033424`, and `PRJCA041184`.
- **Restricted breeding data**: Genome-wide individual-level genotypes and phenotypes, 311 WGS datasets, and unreleased RNA-seq libraries are restricted under commercial breeding and germplasm data-sharing agreements and are excluded from this repository (de-identified single-locus allelic splice-junction counts at *SMDT1* and *LAP3* are included in the Zenodo source-data archive).

## Setup notes

1. Configure local paths before running any pipeline script:
   ```bash
   cp config/paths.example.sh config/paths.local.sh
   # Edit placeholder /path/to/... roots to match your local workspace and reference files
   source config/paths.local.sh
   ```
   Inspect mapping shell entry points with `--dry-run`:
   ```bash
   bash 01_mapping/run_single_modality_qtltools.sh --tissue liver --modality sQTL --mode permute --dry-run
   bash 01_mapping/run_cross_modality_mapping.sh --tissue liver --stage all --dry-run
   bash 08_figures/run_all_figures.sh --figure Fig4 --dry-run
   ```
2. Install required R packages via `Rscript config/install_r_packages.R`. Core Python packages are listed in `requirements.txt`. External command-line software used across workflows (`QTLtools v1.3.1`, `OmiGA`, `GCTA`, `WASP2 v1.4.0`, `RegTools v1.0.0`, `LeafCutter`, `DaPars2`, `REDItools v3.7`, `MetaXcan v0.7.5`, `ABC-Enhancer-Gene-Prediction`, and R `4.x` with `data.table`, `coloc 5.2.3`, `moloc`, `hyprcoloc`, `ColocBoost`, `ggplot2`, `patchwork`) should be installed separately in your analysis environment. Upstream RNA phenotype quantification (`LeafCutter`, `DaPars2`, `REDItools v3.7`), *cis*-heritability (`OmiGA`), and fine-mapping (`SuSiE`) follow standard upstream CLI/R workflows described in the manuscript Methods, with the resulting summary tables archived in Zenodo.
3. Scripts under `/path/to/huaxi-molqtl`, `/path/to/molecular_qtl`, and `/path/to/reference` retain the relative pipeline inputs/outputs structure documented in the manuscript and Zenodo companion archives. See `CITATION.cff` for citation metadata.

## License

This repository is distributed under the [MIT License](LICENSE).
