# `06_allelic_splicing_and_structure/`: WASP2 Allele-Specific Splicing, AlphaFold 3 & NMD Conservation

Scripts for reference-bias-corrected allele-specific splicing (`WASP2 v1.4.0`), *SMDT1* EMRE-MCU structural modeling (`AlphaFold 3`, `TargetP 2.0`, `NetSurfP 3.0`), and evolutionary/NMD evidence at *LAP3* (GTEx v8, `SRP117312` `EIF4A3` knockdown, and vertebrate conservation).

## Key Scripts

| Script | Role |
| --- | --- |
| `smdt1_run_wasp2_region.sh`, `lap3_run_wasp2_one.sh` | Per-library `WASP2 v1.4.0` two-pass splice-aware BAM remapping drivers |
| `fix_wasp_total.py`, `filter_unspliced_pairs.py` | Required `WASP2 v1.4.0` Rust phased read-name copy-count fix and intronic read pre-filter |
| `smdt1_haplotype_junction_counts.py`, `lap3_allelic_splicing_and_ase.py`, `lap3_concordant_cmh_and_power.py` | Phased haplotype junction counts, Wilcoxon/CMH allelic tests, and LD-discordant haplotype analyses |
| `smdt1_af3_analyze_models.py`, `smdt1_af3_compare_human_geometry.py`, `smdt1_af3_map_interfaces.py` | AlphaFold 3 MCU-EMRE complex metrics and human PDB `6O5B` contact geometry comparison |
| `lap3_gtex_eif4a3_homology.py` | Public human GTEx v8, `EIF4A3` depletion (`SRP117312`), and vertebrate homology profiling |
