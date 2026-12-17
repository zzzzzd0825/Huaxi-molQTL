#!/bin/bash
# Per-library WASP2 v1.4.0 two-pass splice-aware remapping driver for SMDT1.
# Usage: smdt1_run_wasp2_region.sh <tissue> <chip> <lib> [threads] [mode: ss|plain]

set -uo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
W="${MOLQTL_WORK_HOME:-/path/to/huaxi-molqtl}/smdt1_allelic_splicing"
E="${HUAXI_WASP2_ENV:-/path/to/conda/envs/huaxi_wasp2}"
IDX="${HUAXI_REFERENCE_ROOT:-/path/to/reference}/hisat2_ARS_UCD1_2/Bos_taurus_ARS_UCD1_2"
export PATH=$E/bin:$PATH
cd "$W"
TISSUE=$1; CHIP=$2; LIB=$3; T=${4:-2}; MODE=${5:-ss}
case $MODE in
  ss) SS="--novel-splicesite-infile $W/smdt1_region_splicesites.txt" ;;
  plain) SS="" ;;
  *) echo "unknown mode $MODE" >&2; exit 2 ;;
esac
in=$TISSUE/orig_bam/$LIB.bam
od=$TISSUE/wasp2_work_$MODE/$LIB; mkdir -p "$od/tmp" "$TISSUE/wasp2_region_$MODE"
fin=$TISSUE/wasp2_region_$MODE/$LIB.bam
[ -s "$fin.bai" ] && exit 0
samtools sort -@ "$T" -o "$od/in.bam" "$in" 2>/dev/null && samtools index "$od/in.bam"
wasp2-map make-reads "$od/in.bam" "$TISSUE/smdt1.exonic.phased.vcf.gz" -s "$CHIP" --temp "$od/tmp" -o "$od" --threads "$T" > "$od/make_reads.log" 2>&1 || { echo "$LIB make-reads failed" >&2; exit 1; }
J=$(ls "$od"/*_wasp_data_files.json 2>/dev/null | head -1)
[ -n "$J" ] || { echo "$LIB no wasp json" >&2; exit 1; }
FQ1=$(ls "$od"/*_swapped_alleles_r1.fq* | head -1); FQ2=$(ls "$od"/*_swapped_alleles_r2.fq* | head -1)
KEEP=$(ls "$od"/*_keep.bam | head -1)
if [ -s "$FQ1" ]; then
  python "$SCRIPT_DIR/fix_wasp_total.py" "$FQ1" "$FQ2" "$od/fix_r1.fq" "$od/fix_r2.fq" > "$od/fix.log" || { echo "$LIB fix failed" >&2; exit 1; }
  hisat2 -x "$IDX" -1 "$od/fix_r1.fq" -2 "$od/fix_r2.fq" --dta $SS -p "$T" 2> "$od/hisat2.log" | samtools sort -@ "$T" -o "$od/remapped.bam" - 2>/dev/null && samtools index "$od/remapped.bam"
  wasp2-map filter-remapped -j "$J" "$od/remapped.bam" --out "$od/wasp_filtered.bam" --remap_keep_bam "$od/remap_pass.bam" > "$od/filter.log" 2>&1 || { echo "$LIB filter failed" >&2; exit 1; }
  cp "$od/wasp_filtered.bam" "$od/merged.bam"
else
  cp "$KEEP" "$od/merged.bam"
fi
samtools sort -n -@ "$T" -o "$od/ns.bam" "$od/merged.bam" 2>/dev/null
samtools fixmate -m -@ "$T" "$od/ns.bam" "$od/fm.bam"
samtools sort -@ "$T" -o "$od/fs.bam" "$od/fm.bam" 2>/dev/null
samtools markdup -r -@ "$T" "$od/fs.bam" "$fin" 2> "$od/markdup.log" && samtools index "$fin"
printf "%s\t%s\t%s\t%s\t%s\n" "$LIB" "$(samtools view -c "$od/in.bam")" "$(samtools view -c "$KEEP")" \
  "$(samtools view -c "$od"/*_to_remap.bam)" "$(samtools view -c "$fin")" > "$od/counts.tsv"
rm -f "$od/in.bam" "$od/in.bam.bai" "$od/ns.bam" "$od/fm.bam" "$od/fs.bam" "$od/merged.bam" "$od/remapped.bam" \
  "$od/remapped.bam.bai" "$od"/*.fq "$od/remap_pass.bam" "$od/wasp_filtered.bam" "$od/wasp_filtered.bam.bai" "$od"/*_to_remap.bam*
