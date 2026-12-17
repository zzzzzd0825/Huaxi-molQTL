# `04_epigenomics_abc/`: Activity-by-Contact Enhancer-Gene Predictions

Scripts for constructing cattle `ARS-UCD1.2` / `Ensembl 104` reference annotations, incorporating 5-kb Knight-Ruiz skeletal muscle Hi-C contact maps, running ABC predictions (liver threshold `0.016`, muscle 5-kb Hi-C threshold `0.025`), and testing fine-mapped `cis`-molQTL enrichments.

## Key Scripts

| Script | Role |
| --- | --- |
| `build_cattle_ref_muscle.py` | Build ARS-UCD1.2 gene bounds, promoter tracks, and exclusion BED files for ABC |
| `run_abc_genome_muscle_hic.sh` | Shell pipeline executing skeletal muscle genome-wide ABC predictions with measured 5-kb Hi-C contacts |
| `abc_map_variants.py` | Map fine-mapped `cis`-molQTLs (`PIP >= 0.50`) to ABC enhancer-gene links |
| `muscle_abc_eqtl_enrichment.py` | Quantify fine-mapped `cis`-molQTL enrichments across ABC elements |
