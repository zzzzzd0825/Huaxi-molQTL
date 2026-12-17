#!/bin/bash
# Genome-wide ABC pipeline for Huaxi cattle skeletal muscle with 5-kb Knight-Ruiz Hi-C contacts.

set -euo pipefail
W="${HUAXI_PROJECT_ROOT:-/path/to/huaxi-molqtl}/outputs/epigenomics/abc"
E="${HUAXI_ABC_ENV:-/path/to/conda/envs/huaxi_abc}/bin"
HIC_BASE="${HUAXI_HIC_DIR:-/path/to/huaxi-molqtl/outputs/epigenomics/muscle_hic}"
HJ="$HIC_BASE/abc_juicebox_muscle"
export PATH="$E:$PATH"
grep -q EXPORT_DONE "$HIC_BASE/export_abc.log" || { echo "muscle Hi-C export not finished"; exit 1; }
for c in $(seq 1 29) X; do
  [ -s $HJ/chr$c/chr$c.KRobserved.gz ] && [ -s $HJ/chr$c/chr$c.KRnorm.gz ] || { echo "missing Hi-C for chr$c"; exit 1; }
done

cd $W/ABC
$E/python - "$HJ" <<'PY'
import sys
import pandas as pd
t = pd.read_csv("config/config_biosamples_cattle_genome.tsv", sep="\t", dtype=str, keep_default_na=False)
t = t[t.biosample == "HX_Muscle"].copy()
t["HiC_file"], t["HiC_type"], t["HiC_resolution"] = sys.argv[1], "juicebox", "5000"
assert len(t) == 1 and t.DHS.iloc[0] == "" and t.ATAC.iloc[0] != ""
t.to_csv("config/config_biosamples_cattle_genome_muscle_hic.tsv", sep="\t", index=False)
PY
sed -e "s#config/config_biosamples_cattle_genome.tsv#config/config_biosamples_cattle_genome_muscle_hic.tsv#" \
    -e "s#results_dir: \"results_cattle_genome/\"#results_dir: \"results_cattle_genome_muscle_hic/\"#" \
    -e "s#threshold: null#threshold: 0.025#" \
    config/config_cattle_genome.yaml > config/config_cattle_genome_muscle_hic.yaml
grep -n "threshold:\|results_dir\|biosamplesTable" config/config_cattle_genome_muscle_hic.yaml
cut -f1,6-8 config/config_biosamples_cattle_genome_muscle_hic.tsv

R=results_cattle_genome_muscle_hic
mkdir -p $R/HX_Muscle
[ -e $R/HX_Muscle/Peaks ] || cp -r results_cattle_genome/HX_Muscle/Peaks $R/HX_Muscle/
[ -e $R/HX_Muscle/Neighborhoods ] || cp -r results_cattle_genome/HX_Muscle/Neighborhoods $R/HX_Muscle/
[ -e $R/HX_Muscle/processed_genes_file.bed ] || cp results_cattle_genome/HX_Muscle/processed_genes_file.bed $R/HX_Muscle/
[ -e $R/tmp ] || cp -r results_cattle_genome/tmp $R/
rm -rf .snakemake/locks
snakemake -j 16 --configfile config/config_cattle_genome_muscle_hic.yaml --keep-going --rerun-incomplete --forcerun create_predictions

echo "[$(date)] variant mapping"
ABC_THRESH=0.025 ABC_BIOSAMPLES=HX_Muscle $E/python -W ignore $W/abc_map_variants.py $R $W/variant_mapping_genome_muscle_hic
echo "[$(date)] ALL_DONE"
