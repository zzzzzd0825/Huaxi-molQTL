# `01_mapping/`: Single- and Cross-Modality *cis*-molQTL Mapping

Shell entry points and Python pipelines for mapping *cis*-molQTLs across 302 liver and 430 skeletal muscle samples and seven RNA phenotypes (`eQTL`, `exonQTL`, `isoQTL`, `sQTL`, `stQTL`, `apaQTL`, `edQTL`).

## Key Scripts

| Script | Role |
| --- | --- |
| `run_single_modality_qtltools.sh` | Shell driver for `QTLtools v1.3.1` (`--mode permute`, `nominal`, `conditional`) with chunked parallel execution and `--dry-run` support |
| `run_cross_modality_mapping.sh` | Shell driver orchestrating cross-modality and leave-one-modality-out `tensorqtl==1.0.10` mapping |
| `leave_one_layer_out.py` | Optimized leave-one-modality-out GPU/CPU `tensorQTL` driver |
| `cached_conditional.py` | Cached stepwise conditional signal discovery across combined molecular modalities |
| `mapping_validation.py` | Strict chromosome-29 provenance and input validation guards imported by `leave_one_layer_out.py` and `cached_conditional.py` |

## Example Commands

```bash
bash 01_mapping/run_single_modality_qtltools.sh --tissue muscle --modality sQTL --mode permute --dry-run
bash 01_mapping/run_cross_modality_mapping.sh --tissue liver --stage all --dry-run
```
