# Manuscript Figure Scripts (`08_figures/`)

Organized as **one standalone subpanel-drawing script per panel** (`94` total subpanels: `Fig1a`–`Fig6g` for Main Figures 1–6 and `FigS1a`–`FigS7g` for Supplementary Figures S1–S7), without multi-panel page assembly or stitching wrappers, sharing lightweight helpers under `08_figures/common/` and per-figure commons (`Fig1_common.R`–`Fig6_common.R`). Subpanel scripts read formatted intermediate plotting tables derived from the manuscript's Zenodo summary datasets and Supplementary Tables (`Fig4g.py` additionally combines AlphaFold 3 `.cif` coordinates with pre-rendered PyMOL images).

## Quick Start & Environment Variables

- `HUAXI_PROJECT_ROOT`: workspace root containing `outputs/` and source tables (default fallback `/path/to/huaxi-molqtl`).
- `HUAXI_FIGURE_AUX_DIR`: directory containing precomputed auxiliary `.tsv`/`.png` assets (`fig4_assets/`, `fig6_assets/`) used by `Fig4g.py`, `Fig5d.R`, `Fig6f.R`, `Fig6g.R`, and `FigS7g.R` (default `<HUAXI_PROJECT_ROOT>/results/figures/aux`).
- `HUAXI_FIG_OUT_DIR`: output directory where `<PanelID>.pdf` files are written (default `<HUAXI_PROJECT_ROOT>/results/figures`).

Example standalone or batch invocation:
```bash
export HUAXI_PROJECT_ROOT="/path/to/huaxi-molqtl"
export HUAXI_FIG_OUT_DIR="$HUAXI_PROJECT_ROOT/results/figures"
Rscript 08_figures/Fig1/Fig1a.R
python 08_figures/Fig4/Fig4g.py
# Batch run via shell driver (inspect commands via --dry-run or render a full figure / panel):
bash 08_figures/run_all_figures.sh --figure Fig4 --dry-run
bash 08_figures/run_all_figures.sh --panel Fig1a
bash 08_figures/run_all_figures.sh --group all
```

## Shared Helpers (`08_figures/common/` & `FigX_common.R`)

| Path | Role |
| --- | --- |
| `08_figures/run_all_figures.sh` | Batch shell driver for rendering individual subpanels, full figures, or all 94 panels |
| `08_figures/common/style_common.R` | Shared paths, TSV/Excel loaders, trait formatting, and `save_panel_pdf()` |
| `08_figures/common/palette_swatch.R` | Publication color palettes for tissues and molecular phenotypes |
| `08_figures/common/supp_common.R` | Shared paths, formatters, and `theme_supp()` for Supplementary Figures S1–S7 |
| `08_figures/Fig1/Fig1_common.R` – `Fig6/Fig6_common.R` | Figure-specific themes, data loaders, palettes, and shared subpanel helpers |

## Complete Subpanel Index (94 Subpanels)

| Panel | Script | Description |
| --- | --- | --- |
| `Fig1a` | `08_figures/Fig1/Fig1a.R` | Figure 1a: Discovery count and proportion across 7 molecular phenotypes |
| `Fig1b` | `08_figures/Fig1/Fig1b.R` | Figure 1b: Conditional allelic heterogeneity across modalities |
| `Fig1c` | `08_figures/Fig1/Fig1c.R` | Figure 1c: Distance distribution of lead cis-molQTLs relative to TSS/TES |
| `Fig1d` | `08_figures/Fig1/Fig1d.R` | Figure 1d: SuSiE 95% credible set size distribution |
| `Fig1e` | `08_figures/Fig1/Fig1e.R` | Figure 1e: OmiGA cis-heritability distribution across modalities |
| `Fig1f` | `08_figures/Fig1/Fig1f.R` | Figure 1f: Functional genomic annotation enrichments |
| `Fig1g` | `08_figures/Fig1/Fig1g.R` | Figure 1g: Chromatin state enrichments across liver and muscle |
| `Fig1h` | `08_figures/Fig1/Fig1h.R` | Figure 1h: ABC regulatory element enrichment and lead support |
| `Fig1i` | `08_figures/Fig1/Fig1i.R` | Figure 1i: Variant-to-ABC-to-molQTL Sankey alluvial flows (Liver & Muscle) |
| `Fig2a` | `08_figures/Fig2/Fig2a.R` | Figure 2a: 14 x 14 cross-tissue and cross-modality sharing matrix |
| `Fig2b` | `08_figures/Fig2/Fig2b.R` | Figure 2b: Single-tissue vs cross-modality independent signal and gene counts |
| `Fig2c` | `08_figures/Fig2/Fig2c.R` | Figure 2c: Leave-one-modality-out net signal change across tissues |
| `Fig2d` | `08_figures/Fig2/Fig2d.R` | Figure 2d: Non-eQTL signal retention and |beta| ratio after adjusting for gene expression |
| `Fig2e` | `08_figures/Fig2/Fig2e.R` | Figure 2e: 35 complex traits x 16 tissue-modality GWAS colocalization and TWAS overview |
| `Fig2f` | `08_figures/Fig2/Fig2f.R` | Figure 2f: Ternary simplex of moloc posterior regimes (GA+GA.E, GAE, distinct) |
| `Fig2g` | `08_figures/Fig2/Fig2g.R` | Figure 2g: Expression independence regime breakdown by RNA modality |
| `Fig2h` | `08_figures/Fig2/Fig2h.R` | Figure 2h: 12 mechanistic loci multi-method colocalization summary matrix |
| `Fig2i` | `08_figures/Fig2/Fig2i.R` | Figure 2i: 4-step GRM-REML conditional forest for MPRIP, GHITM, GID4, and controls |
| `Fig3a` | `08_figures/Fig3/Fig3a.R` | Figure 3a: BTA19 SLC39A11 3-track marbling GWAS + isoQTL/eQTL LD stack |
| `Fig3b` | `08_figures/Fig3/Fig3b.R` | Figure 3b: SLC39A11 normalized expression and isoform abundance by genotype |
| `Fig3c` | `08_figures/Fig3/Fig3c.R` | Figure 3c: SLC39A11 exon coverage profile across donor 21-nt window by genotype |
| `Fig3d` | `08_figures/Fig3/Fig3d.R` | Figure 3d: SLC39A11 transcript compositional proportions by genotype |
| `Fig3e` | `08_figures/Fig3/Fig3e.R` | Figure 3e: Intramuscular fat marbling score by SLC39A11 genotype |
| `Fig3f` | `08_figures/Fig3/Fig3f.R` | Figure 3f: Neighboring gene colocalization PP.H4 scan around SLC39A11 |
| `Fig3g` | `08_figures/Fig3/Fig3g.R` | Figure 3g: BTA1 ACTL6A-MRPL47 3-track hide weight GWAS + apaQTL/eQTL LD stack |
| `Fig3h` | `08_figures/Fig3/Fig3h.R` | Figure 3h: ACTL6A and MRPL47 cross-tissue PP.H4 matrix across modalities |
| `Fig3i` | `08_figures/Fig3/Fig3i.R` | Figure 3i: ACTL6A and MRPL47 alternative polyadenylation cleavage architecture |
| `Fig3j` | `08_figures/Fig3/Fig3j.R` | Figure 3j: 3-step sequential GRM-REML conditional forest for ACTL6A and MRPL47 |
| `Fig3k` | `08_figures/Fig3/Fig3k.R` | Figure 3k: Observed intron junction usage by MRPL47 genotype across tissues |
| `Fig4a` | `08_figures/Fig4/Fig4a.R` | Figure 4a: BTA5 SMDT1 4-track hind leg GWAS + muscle/liver QTL LD stack |
| `Fig4b` | `08_figures/Fig4/Fig4b.R` | Figure 4b: SuSiE 95% credible set PIP and allelic haplotype discordance tests |
| `Fig4c` | `08_figures/Fig4/Fig4c.R` | Figure 4c: SMDT1 exon 1 coverage profile and sashimi junction diagram by genotype |
| `Fig4d` | `08_figures/Fig4/Fig4d.R` | Figure 4d: WASP2 allele-specific splicing of SMDT1 alternative donor |
| `Fig4e` | `08_figures/Fig4/Fig4e.R` | Figure 4e: 3-step sequential GRM-REML conditional forest for SMDT1 |
| `Fig4f` | `08_figures/Fig4/Fig4f.R` | Figure 4f: 2D EMRE secondary structure, MTS cleavage, and PDB 6O5B contacts |
| `Fig4g` | `08_figures/Fig4/Fig4g.py` | Figure 4g: 3D MCU-EMRE AlphaFold 3 structural visualization |
| `Fig4h` | `08_figures/Fig4/Fig4h.R` | Figure 4h: AlphaFold 3 45-run EMRE-MCU interface ipTM distributions |
| `Fig4i` | `08_figures/Fig4/Fig4i.R` | Figure 4i: SMDT1 7-modality multi-QTL association Z-score profile |
| `Fig4j` | `08_figures/Fig4/Fig4j.R` | Figure 4j: AlphaGenome 2 non-NMD splicing predictions across cell types and tissues |
| `Fig4k` | `08_figures/Fig4/Fig4k.R` | Figure 4k: Cross-trait GWAS Z-scores at SMDT1 rs41257417 |
| `Fig5a` | `08_figures/Fig5/Fig5a.R` | Figure 5a: 29-autosome multi-trait GWAS overview zooming into 500-kb BTA6 locus |
| `Fig5b` | `08_figures/Fig5/Fig5b.R` | Figure 5b: 840-kb LAP3 multi-QTL spire and pairwise LD matrix |
| `Fig5c` | `08_figures/Fig5/Fig5c.R` | Figure 5c: ColocBoost 10-trait multi-locus pleiotropy matrix at LAP3 |
| `Fig5d` | `08_figures/Fig5/Fig5d.R` | Figure 5d: BTA6 S-PrediXcan TWAS significance matrix across six cis-molQTL modalities |
| `Fig5e` | `08_figures/Fig5/Fig5e.R` | Figure 5e: LAP3-NCAPG haplotype schematic and chr6:37,166,897 / p.Ile442Met alleles |
| `Fig5f` | `08_figures/Fig5/Fig5f.R` | Figure 5f: Half-inclusion exon 8-10 skipping PSI and WASP2 allelic dosage at LAP3 |
| `Fig5g` | `08_figures/Fig5/Fig5g.R` | Figure 5g: GRM-REML conditional models separating LAP3 splicing from total expression |
| `Fig5h` | `08_figures/Fig5/Fig5h.R` | Figure 5h: AlphaGenome 2 chromatin accessibility variant effect at chr6:37,183,090 |
| `Fig5i` | `08_figures/Fig5/Fig5i.R` | Figure 5i: 197-kb BTA6 ABC links, epigenomic tracks, and 4-kb enhancer windows |
| `Fig6a` | `08_figures/Fig6/Fig6a.R` | Figure 6a: Conserved exon structure and premature termination codon across cattle, human, and mouse |
| `Fig6b` | `08_figures/Fig6/Fig6b.R` | Figure 6b: GTEx v8 baseline junction usage and PSI across human tissues |
| `Fig6c` | `08_figures/Fig6/Fig6c.R` | Figure 6c: Human EIF4A3 depletion (SRP117312) enrichment of the frameshift isoform |
| `Fig6d` | `08_figures/Fig6/Fig6d.R` | Figure 6d: Huaxi muscle vs liver skipping PSI and dosage-dependent exon depletion |
| `Fig6e` | `08_figures/Fig6/Fig6e.R` | Figure 6e: AlphaGenome 2 total vs poly(A)+ RNA splicing predictions confirming NMD clearance |
| `Fig6f` | `08_figures/Fig6/Fig6f.R` | Figure 6f: 252-vertebrate conservation and LAP3 catalytic domain truncation |
| `Fig6g` | `08_figures/Fig6/Fig6g.R` | Figure 6g: Catalytic PS00631 WebLogo and vertebrate active-site conservation heatmap |
| `FigS1a` | `08_figures/FigS1/FigS1a.R` | Figure S1a: RNA-seq clean read pairs and alignment rate across tissues |
| `FigS1b` | `08_figures/FigS1/FigS1b.R` | Figure S1b: Molecular features quantified per gene across seven RNA modalities |
| `FigS1c` | `08_figures/FigS1/FigS1c.R` | Figure S1c: Exclusive multi-modality overlap of regulated genes (UpSet) |
| `FigS1d` | `08_figures/FigS1/FigS1d.R` | Figure S1d: Pairwise Spearman correlations of feature classes within liver and muscle |
| `FigS1e` | `08_figures/FigS1/FigS1e.R` | Figure S1e: Cumulative cis-molGene discovery added beyond eGenes |
| `FigS1f` | `08_figures/FigS1/FigS1f.R` | Figure S1f: CattleGTEx Phase 1 gene-level cis-molQTL replication |
| `FigS1g` | `08_figures/FigS1/FigS1g.R` | Figure S1g: CattleGTEx genome-wide lead-feature replication concordance and pi1 |
| `FigS1h` | `08_figures/FigS1/FigS1h.R` | Figure S1h: Lead cis-molQTL variant enrichment in skeletal muscle 5-kb Hi-C loop anchors |
| `FigS2a` | `08_figures/FigS2/FigS2a.R` | Figure S2a: Cross-modality signal sharing patterns within and across tissues |
| `FigS2b` | `08_figures/FigS2/FigS2b.R` | Figure S2b: Exclusivity of modalities under leave-one-modality-out testing |
| `FigS2c` | `08_figures/FigS2/FigS2c.R` | Figure S2c: Cumulative distance to TSS for eQTL-retained vs non-eQTL joint signals |
| `FigS2d` | `08_figures/FigS2/FigS2d.R` | Figure S2d: Functional enrichment odds ratios comparing joint signal classes |
| `FigS2e` | `08_figures/FigS2/FigS2e.R` | Figure S2e: Paired |beta| density before and after expression adjustment |
| `FigS2f` | `08_figures/FigS2/FigS2f.R` | Figure S2f: Gene-clustered bootstrap 95% CIs on median |beta_adj|/|beta_base| |
| `FigS3a` | `08_figures/FigS3/FigS3a.R` | Figure S3a: Complex trait colocalization and TWAS yield across trait categories |
| `FigS3b` | `08_figures/FigS3/FigS3b.R` | Figure S3b: Neighboring gene colocalization scan at CCDC69 |
| `FigS3c` | `08_figures/FigS3/FigS3c.R` | Figure S3c: COQ3 eQTL and isoQTL normalized abundance by rs381306409 genotype |
| `FigS3d` | `08_figures/FigS3/FigS3d.R` | Figure S3d: Average daily gain across COQ3 rs381306409 genotypes |
| `FigS3e` | `08_figures/FigS3/FigS3e.R` | Figure S3e: Six-locus comparison of eQTL PP.H4 vs expression-coupled and distinct moloc PPAs |
| `FigS4a` | `08_figures/FigS4/FigS4a.R` | Figure S4a: AlphaGenome 2 human ortholog 1-Mb single-cell RNA predictions |
| `FigS4b` | `08_figures/FigS4/FigS4b.R` | Figure S4b: AlphaGenome 2 bovine ARS-UCD1.2 16,384-bp scATAC-seq predictions |
| `FigS4c` | `08_figures/FigS4/FigS4c.R` | Figure S4c: Base-resolution scATAC chromatin profile across chr6:37,183,090 |
| `FigS5a` | `08_figures/FigS5/FigS5a.R` | Figure S5a: Phased SMDT1 haplotype frequencies and donor skipping rates |
| `FigS5b` | `08_figures/FigS5/FigS5b.R` | Figure S5b: Neighbor gene colocalization at SMDT1 for hind leg circumference |
| `FigS5c` | `08_figures/FigS5/FigS5c.R` | Figure S5c: Neighbor gene eQTL and sQTL conditional independence at SMDT1 |
| `FigS5d` | `08_figures/FigS5/FigS5d.R` | Figure S5d: SMDT1 sQTL replication comparing Huaxi cattle and CattleGTEx |
| `FigS5e` | `08_figures/FigS5/FigS5e.R` | Figure S5e: Hind leg circumference marginal vs rs41257417-conditioned GWAS |
| `FigS5f` | `08_figures/FigS5/FigS5f.R` | Figure S5f: Allelic alternative 5' site odds ratio in concordant vs discordant haplotypes |
| `FigS6a` | `08_figures/FigS6/FigS6a.R` | Figure S6a: Cross-trait GWAS effect directions at SMDT1 rs41257417 across 43 traits |
| `FigS6b` | `08_figures/FigS6/FigS6b.R` | Figure S6b: TargetP-2.0 mitochondrial transit peptide probabilities for EMRE isoforms |
| `FigS6c` | `08_figures/FigS6/FigS6c.R` | Figure S6c: AlphaFold 3 pLDDT scores across MCU and EMRE structural chains |
| `FigS7a` | `08_figures/FigS7/FigS7a.R` | Figure S7a: BTA6 GWAS significance scan across 43 complex traits |
| `FigS7b` | `08_figures/FigS7/FigS7b.R` | Figure S7b: coloc.susie vs coloc.abf comparison across BTA6 traits |
| `FigS7c` | `08_figures/FigS7/FigS7c.R` | Figure S7c: BTA6 six-modality x seven-trait colocalization PP.H4 heatmap |
| `FigS7d` | `08_figures/FigS7/FigS7d.R` | Figure S7d: ColocBoost credible sets across LAP3-NCAPG traits and modalities |
| `FigS7e` | `08_figures/FigS7/FigS7e.R` | Figure S7e: Seven-omics variant attribution and ABC score across candidate CREs |
| `FigS7f` | `08_figures/FigS7/FigS7f.R` | Figure S7f: Bovine LAP3 AlphaFold pLDDT structural profile by exon block |
| `FigS7g` | `08_figures/FigS7/FigS7g.R` | Figure S7g: PDB 1LAM functional hexamer contacts and Zn(II) binding sites partitioned by exon block |
