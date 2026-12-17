#!/usr/bin/env bash
# Batch S-PrediXcan TWAS runner across liver and skeletal muscle PredictDB models.

set -uo pipefail

MOLQTL_ROOT="${HUAXI_MOLQTL_ROOT:?Set HUAXI_MOLQTL_ROOT}"
GWAS_ROOT="${HUAXI_GWAS_ROOT:?Set HUAXI_GWAS_ROOT}/cattle_db"
OUTPUT_ROOT="${HUAXI_PROJECT_ROOT:?Set HUAXI_PROJECT_ROOT}/twas"
METAXCAN="${HUAXI_WORKSPACE_ROOT:?Set HUAXI_WORKSPACE_ROOT}/software/MetaXcan/software/SPrediXcan.py"
CONDA="${HUAXI_CONDA_ROOT:?Set HUAXI_CONDA_ROOT}/bin/conda"
MAX_JOBS="${MAX_JOBS:-8}"

GWAS_DIRS=(growth_carcass meat_quality retail_cuts offal_byproduct)
TISSUES=(liver muscle)

if [[ "$MAX_JOBS" -lt 1 ]]; then
  echo "MAX_JOBS must be >= 1" >&2
  exit 2
fi

mkdir -p "$OUTPUT_ROOT"/{results,logs,status}

run_one() {
  local tissue="$1"
  local qtl="$2"
  local db="$3"
  local gwas="$4"
  local trait="$5"
  local cov="$MOLQTL_ROOT/$tissue/predictdb/$qtl/results_manual/all_covariances.txt"
  local result_dir="$OUTPUT_ROOT/results/$tissue/$qtl"
  local log_dir="$OUTPUT_ROOT/logs/$tissue/$qtl"
  local out="$result_dir/${trait}.csv"
  local tmp="$result_dir/.${trait}.csv.$$"
  local log="$log_dir/${trait}.log"

  mkdir -p "$result_dir" "$log_dir"
  if [[ -s "$out" ]]; then
    printf 'SKIP\t%s\t%s\t%s\n' "$tissue" "$qtl" "$trait"
    return 0
  fi
  if [[ ! -s "$cov" ]]; then
    printf 'FAIL\t%s\t%s\t%s\tmissing_covariance\n' "$tissue" "$qtl" "$trait" >&2
    return 1
  fi

  if "$CONDA" run -n twas python "$METAXCAN" \
      --model_db_path "$db" \
      --model_db_snp_key rsid \
      --gwas_file "$gwas" \
      --snp_column SNP \
      --effect_allele_column A1 \
      --non_effect_allele_column A2 \
      --beta_column b \
      --se_column se \
      --pvalue_column p \
      --keep_non_rsid \
      --covariance "$cov" \
      --additional_output \
      --throw \
      --output_file "$tmp" >"$log" 2>&1; then
    if [[ -s "$tmp" ]]; then
      mv "$tmp" "$out"
      printf 'DONE\t%s\t%s\t%s\n' "$tissue" "$qtl" "$trait"
      return 0
    fi
  fi
  printf 'FAIL\t%s\t%s\t%s\n' "$tissue" "$qtl" "$trait" >&2
  return 1
}

declare -a pids=()
failures=0
submitted=0

reap_one() {
  local pid
  pid="${pids[0]}"
  if ! wait "$pid"; then
    failures=$((failures + 1))
  fi
  pids=("${pids[@]:1}")
}

for tissue in "${TISSUES[@]}"; do
  while IFS= read -r db; do
    qtl="$(basename "$(dirname "$db")")"
    while IFS= read -r gwas; do
      trait="$(basename "$gwas" .mlma)"
      run_one "$tissue" "$qtl" "$db" "$gwas" "$trait" &
      pids+=("$!")
      submitted=$((submitted + 1))
      if [[ "${#pids[@]}" -ge "$MAX_JOBS" ]]; then
        reap_one
      fi
    done < <(find "${GWAS_DIRS[@]/#/$GWAS_ROOT/}" -maxdepth 1 -type f -name '*.mlma' -print | sort)
  done < <(find "$MOLQTL_ROOT/huaxi_molqtl/twas_models_filtered/$tissue" -type f -name '*_filtered.db' -print | sort)
done

for pid in "${pids[@]}"; do
  if ! wait "$pid"; then
    failures=$((failures + 1))
  fi
done

printf 'submitted=%s failures=%s completed_at=%s\n' "$submitted" "$failures" "$(date -Is)" \
  | tee "$OUTPUT_ROOT/status/last_batch_summary.txt"
exit "$failures"
