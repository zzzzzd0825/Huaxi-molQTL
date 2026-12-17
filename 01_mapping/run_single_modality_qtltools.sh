#!/usr/bin/env bash
# Shell driver for single-modality QTLtools cis-molQTL mapping.

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"
PATHS_LOCAL="$REPO_ROOT/config/paths.local.sh"

TISSUE="liver"
MODALITY="eQTL"
MODE="permute"
VCF=""
BED=""
COV=""
OUT_DIR=""
THRESHOLDS=""
CHUNKS=29
MAX_JOBS=8
WINDOW=1000000
NOMINAL_PVAL="1"
SEED=20260916
QTLTOOLS_BIN="${QTLTOOLS_BIN:-QTLtools}"
DRY_RUN=0

usage() {
  cat <<'EOF'
Usage: bash 01_mapping/run_single_modality_qtltools.sh [options]

Options:
  --tissue <liver|muscle>                     Target tissue (default: liver)
  --modality <eQTL|exonQTL|isoQTL|sQTL|stQTL|apaQTL|edQTL>
                                              RNA molecular phenotype (default: eQTL)
  --mode <permute|nominal|conditional>        QTLtools cis subcommand mode (default: permute)
  --vcf <path>                                Phased/indexed genotype VCF.gz
  --bed <path>                                Normalized phenotype BED.gz
  --cov <path>                                Covariates matrix (10 genotype PCs + 10 PEER factors)
  --out-dir <dir>                             Output directory for chunk files
  --thresholds <file>                         Nominal P-value thresholds file (required for --mode conditional;
                                              derived from beta-approximated permutation BH FDR <= 0.05)
  --chunks <int>                              Number of QTLtools --chunk partitions (default: 29)
  --max-jobs <int>                            Maximum concurrent chunk processes (default: 8)
  --window <bp>                               Cis window size around TSS/feature (default: 1000000)
  --nominal-pval <float>                      P-value threshold for --mode nominal (default: 1)
  --seed <int>                                Random seed for QTLtools (default: 20260916)
  --qtltools-bin <bin>                        Path to QTLtools v1.3.1 binary (default: QTLtools)
  --dry-run                                   Print chunk commands without executing
  -h, --help                                  Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --tissue)
      [[ $# -ge 2 ]] || { echo "ERROR: --tissue requires a value" >&2; exit 2; }
      TISSUE="$2"
      shift 2
      ;;
    --modality)
      [[ $# -ge 2 ]] || { echo "ERROR: --modality requires a value" >&2; exit 2; }
      MODALITY="$2"
      shift 2
      ;;
    --mode)
      [[ $# -ge 2 ]] || { echo "ERROR: --mode requires a value" >&2; exit 2; }
      MODE="$2"
      shift 2
      ;;
    --vcf)
      [[ $# -ge 2 ]] || { echo "ERROR: --vcf requires a value" >&2; exit 2; }
      VCF="$2"
      shift 2
      ;;
    --bed)
      [[ $# -ge 2 ]] || { echo "ERROR: --bed requires a value" >&2; exit 2; }
      BED="$2"
      shift 2
      ;;
    --cov)
      [[ $# -ge 2 ]] || { echo "ERROR: --cov requires a value" >&2; exit 2; }
      COV="$2"
      shift 2
      ;;
    --out-dir)
      [[ $# -ge 2 ]] || { echo "ERROR: --out-dir requires a value" >&2; exit 2; }
      OUT_DIR="$2"
      shift 2
      ;;
    --thresholds)
      [[ $# -ge 2 ]] || { echo "ERROR: --thresholds requires a value" >&2; exit 2; }
      THRESHOLDS="$2"
      shift 2
      ;;
    --chunks)
      [[ $# -ge 2 ]] || { echo "ERROR: --chunks requires a value" >&2; exit 2; }
      CHUNKS="$2"
      shift 2
      ;;
    --max-jobs)
      [[ $# -ge 2 ]] || { echo "ERROR: --max-jobs requires a value" >&2; exit 2; }
      MAX_JOBS="$2"
      shift 2
      ;;
    --window)
      [[ $# -ge 2 ]] || { echo "ERROR: --window requires a value" >&2; exit 2; }
      WINDOW="$2"
      shift 2
      ;;
    --nominal-pval)
      [[ $# -ge 2 ]] || { echo "ERROR: --nominal-pval requires a value" >&2; exit 2; }
      NOMINAL_PVAL="$2"
      shift 2
      ;;
    --seed)
      [[ $# -ge 2 ]] || { echo "ERROR: --seed requires a value" >&2; exit 2; }
      SEED="$2"
      shift 2
      ;;
    --qtltools-bin)
      [[ $# -ge 2 ]] || { echo "ERROR: --qtltools-bin requires a value" >&2; exit 2; }
      QTLTOOLS_BIN="$2"
      shift 2
      ;;
    --dry-run)
      DRY_RUN=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "ERROR: Unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

case "$TISSUE" in
  liver|muscle) ;;
  *) echo "ERROR: Invalid --tissue '$TISSUE' (expected liver or muscle)" >&2; exit 2 ;;
esac

case "$MODALITY" in
  eQTL|exonQTL|isoQTL|sQTL|stQTL|apaQTL|edQTL) ;;
  *) echo "ERROR: Invalid --modality '$MODALITY'" >&2; exit 2 ;;
esac

case "$MODE" in
  permute|nominal|conditional) ;;
  *) echo "ERROR: Invalid --mode '$MODE' (expected permute, nominal, or conditional)" >&2; exit 2 ;;
esac

if ! [[ "$CHUNKS" =~ ^[0-9]+$ ]] || [[ "$CHUNKS" -lt 1 ]]; then
  echo "ERROR: --chunks must be >= 1" >&2
  exit 2
fi
if ! [[ "$MAX_JOBS" =~ ^[0-9]+$ ]] || [[ "$MAX_JOBS" -lt 1 ]]; then
  echo "ERROR: --max-jobs must be >= 1" >&2
  exit 2
fi
if ! [[ "$WINDOW" =~ ^[0-9]+$ ]] || [[ "$WINDOW" -lt 1 ]]; then
  echo "ERROR: --window must be >= 1" >&2
  exit 2
fi
if ! [[ "$SEED" =~ ^[0-9]+$ ]]; then
  echo "ERROR: --seed must be a non-negative integer" >&2
  exit 2
fi
if [[ "$MODE" == "conditional" && -z "$THRESHOLDS" ]]; then
  echo "ERROR: --mode conditional requires --thresholds <file>" >&2
  exit 2
fi

if [[ -f "$PATHS_LOCAL" ]] && [[ -z "${HUAXI_PROJECT_ROOT:-}" || -z "${HUAXI_MOLQTL_ROOT:-}" ]]; then
  set -a
  source "$PATHS_LOCAL"
  set +a
fi

MOLQTL_ROOT="${HUAXI_MOLQTL_ROOT:-/path/to/molecular_qtl}"
PROJECT_ROOT="${HUAXI_PROJECT_ROOT:-/path/to/huaxi-molqtl}"
OUTPUT_ROOT="${HUAXI_OUTPUT_ROOT:-results}"

VCF="${VCF:-${MOLQTL_ROOT}/${TISSUE}/${TISSUE}.vcf.gz}"
BED="${BED:-${MOLQTL_ROOT}/${TISSUE}/${MODALITY}/${TISSUE}.${MODALITY}.bed.gz}"
COV="${COV:-${MOLQTL_ROOT}/${TISSUE}/${MODALITY}/${TISSUE}.${MODALITY}.covariance.txt}"
OUT_DIR="${OUT_DIR:-${PROJECT_ROOT}/${OUTPUT_ROOT}/qtltools/${TISSUE}/${MODALITY}}"

if [[ "$DRY_RUN" -eq 0 ]]; then
  if [[ -z "${HUAXI_MOLQTL_ROOT:-}" ]] && [[ "$VCF" == /path/to/* || "$BED" == /path/to/* || "$COV" == /path/to/* ]]; then
    echo "ERROR: Set HUAXI_MOLQTL_ROOT (or pass explicit --vcf/--bed/--cov paths)" >&2
    exit 2
  fi
  if ! command -v "$QTLTOOLS_BIN" >/dev/null 2>&1; then
    echo "ERROR: QTLtools binary not found: $QTLTOOLS_BIN" >&2
    exit 2
  fi
  [[ -s "$VCF" ]] || { echo "ERROR: Missing --vcf file: $VCF" >&2; exit 2; }
  [[ -s "$BED" ]] || { echo "ERROR: Missing --bed file: $BED" >&2; exit 2; }
  [[ -s "$COV" ]] || { echo "ERROR: Missing --cov file: $COV" >&2; exit 2; }
  if [[ "$MODE" == "conditional" ]]; then
    [[ -s "$THRESHOLDS" ]] || { echo "ERROR: Missing --thresholds file: $THRESHOLDS" >&2; exit 2; }
  fi
  mkdir -p "$OUT_DIR"
fi

declare -a pids=()
failures=0

reap_one() {
  local pid="${pids[0]}"
  if ! wait "$pid"; then
    failures=$((failures + 1))
  fi
  pids=("${pids[@]:1}")
}

build_and_run_chunk() {
  local chunk="$1"
  local -a cmd=(
    "$QTLTOOLS_BIN" cis
    --vcf "$VCF"
    --bed "$BED"
    --cov "$COV"
    --window "$WINDOW"
    --normal
    --seed "$SEED"
  )
  local out_file=""
  case "$MODE" in
    permute)
      out_file="${OUT_DIR}/${TISSUE}.${MODALITY}.permutation.${chunk}.txt.gz"
      cmd+=(--permute 1000 10000 --chunk "$chunk" "$CHUNKS" --out "$out_file")
      ;;
    nominal)
      out_file="${OUT_DIR}/${TISSUE}.${MODALITY}.nominal.${chunk}.txt.gz"
      cmd+=(--nominal "$NOMINAL_PVAL" --chunk "$chunk" "$CHUNKS" --out "$out_file")
      ;;
    conditional)
      out_file="${OUT_DIR}/${TISSUE}.${MODALITY}.conditional.${chunk}.txt.gz"
      cmd+=(--mapping "$THRESHOLDS" --chunk "$chunk" "$CHUNKS" --out "$out_file")
      ;;
  esac

  if [[ "$DRY_RUN" -eq 1 ]]; then
    printf '[DRY-RUN]'
    printf ' %q' "${cmd[@]}"
    printf '\n'
  else
    "${cmd[@]}" >"${out_file%.txt.gz}.log" 2>&1 &
    pids+=("$!")
    if [[ "${#pids[@]}" -ge "$MAX_JOBS" ]]; then
      reap_one
    fi
  fi
}

for chunk in $(seq 1 "$CHUNKS"); do
  build_and_run_chunk "$chunk"
done

if [[ "$DRY_RUN" -eq 0 && "${#pids[@]}" -gt 0 ]]; then
  for pid in "${pids[@]}"; do
    if ! wait "$pid"; then
      failures=$((failures + 1))
    fi
  done
fi

exit "$failures"
