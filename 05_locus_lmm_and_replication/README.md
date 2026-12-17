# `05_locus_lmm_and_replication/`: Expression-Adjusted Mixed Models & CattleGTEx Replication

Sequential GRM-REML linear mixed models partitioning post-transcriptional *cis*-molQTLs from total gene expression, plus external validation against CattleGTEx Phase 1 summary statistics.

## Key Scripts

| Script | Role |
| --- | --- |
| `expression_adjustment_lmm.py` | Paired GRM-REML models before and after total gene expression adjustment across 11,942 non-eQTL signals |
| `locus_reml_refit_targets.py` | Locus-level 4-step GRM-REML conditional models for *MPRIP*, *GHITM*, *GID4*, and control loci |
| `lap3_constitutive_exon_counts.py`, `lap3_constitutive_reml_models.py` | Constitutive exon/intron/junction BAM counting, REMBRANDTS stability, and intronic REML models across 732 samples |
| `cattlegtex_phase1_replication.py` | Genome-wide CattleGTEx Phase 1 replication (`pi1` and allelic concordance) across six shared RNA modalities |
