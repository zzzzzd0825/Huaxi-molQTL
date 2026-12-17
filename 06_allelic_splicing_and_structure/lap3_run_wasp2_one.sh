#!/bin/bash
# Per-library WASP2 v1.4.0 two-pass splice-aware remapping driver for LAP3.
# Usage: lap3_run_wasp2_one.sh <tissue> <chip> <lib> <threads> <mode: ss|plain|intronic>

set -uo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
W=${MOLQTL_WORK_HOME:?Missing required MOLQTL_WORK_HOME}/lap3_nmd
FIX="$SCRIPT_DIR/fix_wasp_total.py"
E="${HUAXI_WASP2_ENV:-/path/to/conda/envs/huaxi_wasp2}"
IDX="${HUAXI_REFERENCE_ROOT:-/path/to/reference}/hisat2_ARS_UCD1_2/Bos_taurus_ARS_UCD1_2"
export PATH=$E/bin:$PATH
cd "$W"

TISSUE=$1; CHIP=$2; LIB=$3; T=${4:-2}; MODE=${5:-ss}
in=$TISSUE/orig_clean_bam/$LIB.bam
fin=$TISSUE/wasp2_$MODE/$LIB.bam
[ -s "$fin.bai" ] && exit 0

od=$TISSUE/wasp2_work_$MODE/$LIB
mkdir -p "$od/tmp" "$TISSUE/wasp2_$MODE"

case "$MODE" in
  ss)
    VCF="$TISSUE/lap3.exonic.phased.vcf.gz"
    HOPT="--novel-splicesite-infile $W/lap3_region_splicesites.txt"
    cp "$in" "$od/src.bam"
    ;;
  plain)
    VCF="$TISSUE/lap3.exonic.phased.vcf.gz"
    HOPT=""
    cp "$in" "$od/src.bam"
    ;;
  intronic)
    VCF="$TISSUE/lap3.intronic.phased.vcf.gz"
    HOPT="--no-spliced-alignment"
    python "$SCRIPT_DIR/filter_unspliced_pairs.py" "$in" "$od/src.bam"
    ;;
  *)
    echo "Unknown mode: $MODE" >&2; exit 2
    ;;
esac

samtools sort -@ "$T" -o "$od/in.bam" "$od/src.bam" 2>/dev/null
N_IN=$(samtools view -c "$od/in.bam")
if [ "$N_IN" -eq 0 ]; then
  samtools sort -@ "$T" -o "$fin" "$od/in.bam" && samtools index "$fin"
  rm -rf "$od"
  exit 0
fi
samtools index "$od/in.bam"

wasp2-map make-reads "$od/in.bam" "$VCF" -s "$CHIP" --temp "$od/tmp" -o "$od" --threads "$T" > "$od/make_reads.log" 2>&1 || { echo "$LIB $MODE make-reads failed" >&2; exit 1; }
J=$(ls "$od"/*_wasp_data_files.json 2>/dev/null | head -1)
[ -n "$J" ] || { echo "$LIB $MODE no wasp json" >&2; exit 1; }
FQ1=$(ls "$od"/*_swapped_alleles_r1.fq* | head -1)
FQ2=$(ls "$od"/*_swapped_alleles_r2.fq* | head -1)
KEEP=$(ls "$od"/*_keep.bam | head -1)

if [ -s "$FQ1" ]; then
  python "$FIX" "$FQ1" "$FQ2" "$od/fix_r1.fq" "$od/fix_r2.fq" > "$od/fix.log" || { echo "$LIB $MODE fix failed" >&2; exit 1; }
  hisat2 -x "$IDX" -1 "$od/fix_r1.fq" -2 "$od/fix_r2.fq" --dta $HOPT -p "$T" 2> "$od/hisat2.log" | samtools sort -@ "$T" -o "$od/remapped.bam" - 2>/dev/null && samtools index "$od/remapped.bam"
  wasp2-map filter-remapped -j "$J" "$od/remapped.bam" --out "$od/wasp_filtered.bam" --remap_keep_bam "$od/remap_pass.bam" > "$od/filter.log" 2>&1 || { echo "$LIB $MODE filter failed" >&2; exit 1; }
  cp "$od/wasp_filtered.bam" "$od/merged.bam"
else
  cp "$KEEP" "$od/merged.bam"
fi

samtools sort -n -@ "$T" -o "$od/ns.bam" "$od/merged.bam" 2>/dev/null
samtools fixmate -m -@ "$T" "$od/ns.bam" "$od/fm.bam" 2>/dev/null
samtools sort -@ "$T" -o "$od/fs.bam" "$od/fm.bam" 2>/dev/null
samtools markdup -r -@ "$T" "$od/fs.bam" "$fin" 2> "$od/markdup.log" && samtools index "$fin"

printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$LIB" "$MODE" "$N_IN" "$(samtools view -c "$KEEP")" \
  "$(samtools view -c "$od"/*_to_remap.bam 2>/dev/null || echo 0)" "$(samtools view -c "$fin")" > "$od/counts.tsv"

rm -f "$od/src.bam" "$od/in.bam" "$od/in.bam.bai" "$od/ns.bam" "$od/fm.bam" "$od/fs.bam" "$od/merged.bam" \
  "$od/remapped.bam" "$od/remapped.bam.bai" "$od"/*.fq "$od/remap_pass.bam" "$od/wasp_filtered.bam" \
  "$od/wasp_filtered.bam.bai" "$od"/*_to_remap.bam*
