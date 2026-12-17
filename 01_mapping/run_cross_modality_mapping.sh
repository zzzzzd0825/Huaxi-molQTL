#!/usr/bin/env bash
# Shell driver for cross-modality and leave-one-modality-out tensorQTL mapping.

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"
PATHS_LOCAL="$REPO_ROOT/config/paths.local.sh"

TISSUE="liver"
STAGE="all"
CHROM="all"
VAL_CHROM="29"
GPU_ID="0"
PYTHON_BIN="${PYTHON_BIN:-python3}"
DRY_RUN=0

usage() {
  cat <<'EOF'
Usage: bash 01_mapping/run_cross_modality_mapping.sh [options]

Options:
  --tissue <liver|muscle|all>                 Target tissue (default: liver)
  --stage <validate|primary|merge|conditional|finalize|all>
                                              Pipeline stage to run (default: all)
  --chrom <1..29|all>                         Autosome index or all (default: all)
  --val-chrom <1..29>                         Pilot validation chromosome (default: 29)
  --gpu <id>                                  CUDA device index (default: 0)
  --python <bin>                              Python executable with tensorqtl==1.0.10 (default: python3)
  --dry-run                                   Print resolved commands without executing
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
    --stage)
      [[ $# -ge 2 ]] || { echo "ERROR: --stage requires a value" >&2; exit 2; }
      STAGE="$2"
      shift 2
      ;;
    --chrom)
      [[ $# -ge 2 ]] || { echo "ERROR: --chrom requires a value" >&2; exit 2; }
      CHROM="$2"
      shift 2
      ;;
    --val-chrom)
      [[ $# -ge 2 ]] || { echo "ERROR: --val-chrom requires a value" >&2; exit 2; }
      VAL_CHROM="$2"
      shift 2
      ;;
    --gpu)
      [[ $# -ge 2 ]] || { echo "ERROR: --gpu requires a value" >&2; exit 2; }
      GPU_ID="$2"
      shift 2
      ;;
    --python)
      [[ $# -ge 2 ]] || { echo "ERROR: --python requires a value" >&2; exit 2; }
      PYTHON_BIN="$2"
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
  liver) TISSUES=(liver) ;;
  muscle) TISSUES=(muscle) ;;
  all) TISSUES=(liver muscle) ;;
  *) echo "ERROR: Invalid --tissue '$TISSUE' (expected liver, muscle, or all)" >&2; exit 2 ;;
esac

case "$STAGE" in
  validate|primary|merge|conditional|finalize|all) ;;
  *) echo "ERROR: Invalid --stage '$STAGE'" >&2; exit 2 ;;
esac

if [[ "$CHROM" == "all" ]]; then
  CHROMS=($(seq 1 29))
elif [[ "$CHROM" =~ ^[0-9]+$ ]] && [[ "$CHROM" -ge 1 && "$CHROM" -le 29 ]]; then
  CHROMS=("$CHROM")
else
  echo "ERROR: Invalid --chrom '$CHROM' (expected 1..29 or all)" >&2
  exit 2
fi

if ! [[ "$VAL_CHROM" =~ ^[0-9]+$ ]] || [[ "$VAL_CHROM" -lt 1 || "$VAL_CHROM" -gt 29 ]]; then
  echo "ERROR: Invalid --val-chrom '$VAL_CHROM' (expected 1..29)" >&2
  exit 2
fi

if [[ -f "$PATHS_LOCAL" ]] && [[ -z "${HUAXI_PROJECT_ROOT:-}" || -z "${HUAXI_MOLQTL_ROOT:-}" ]]; then
  set -a
  source "$PATHS_LOCAL"
  set +a
fi

if [[ "$DRY_RUN" -eq 1 ]]; then
  export HUAXI_PROJECT_ROOT="${HUAXI_PROJECT_ROOT:-/path/to/huaxi-molqtl}"
  export HUAXI_MOLQTL_ROOT="${HUAXI_MOLQTL_ROOT:-/path/to/molecular_qtl}"
  export HUAXI_OUTPUT_ROOT="${HUAXI_OUTPUT_ROOT:-results}"
else
  : "${HUAXI_PROJECT_ROOT:?Set HUAXI_PROJECT_ROOT (or configure config/paths.local.sh)}"
  : "${HUAXI_MOLQTL_ROOT:?Set HUAXI_MOLQTL_ROOT (or configure config/paths.local.sh)}"
  export HUAXI_OUTPUT_ROOT="${HUAXI_OUTPUT_ROOT:-results}"
  if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
    echo "ERROR: Python executable not found: $PYTHON_BIN" >&2
    exit 2
  fi
fi

run_cmd() {
  if [[ "$DRY_RUN" -eq 1 ]]; then
    printf '[DRY-RUN]'
    printf ' %q' "$@"
    printf '\n'
  else
    "$@"
  fi
}

run_tissue_optimized() {
  local tissue="$1"
  local chrom

  if [[ "$STAGE" == "validate" || "$STAGE" == "all" ]]; then
    run_cmd "$PYTHON_BIN" "$SCRIPT_DIR/leave_one_layer_out.py" validate --tissue "$tissue" --chrom "$VAL_CHROM" --gpu "$GPU_ID"
  fi
  if [[ "$STAGE" == "primary" || "$STAGE" == "all" ]]; then
    for chrom in "${CHROMS[@]}"; do
      run_cmd "$PYTHON_BIN" "$SCRIPT_DIR/leave_one_layer_out.py" primary --tissue "$tissue" --chrom "$chrom" --gpu "$GPU_ID"
    done
  fi
  if [[ "$STAGE" == "merge" || "$STAGE" == "all" ]]; then
    run_cmd "$PYTHON_BIN" "$SCRIPT_DIR/leave_one_layer_out.py" merge --tissue "$tissue"
  fi
  if [[ "$STAGE" == "conditional" || "$STAGE" == "all" ]]; then
    run_cmd "$PYTHON_BIN" "$SCRIPT_DIR/leave_one_layer_out.py" conditional --tissue "$tissue" --chrom "$VAL_CHROM" --mode full --gpu "$GPU_ID"
    run_cmd "$PYTHON_BIN" "$SCRIPT_DIR/cached_conditional.py" validate --tissue "$tissue" --chrom "$VAL_CHROM" --gpu "$GPU_ID"
    for chrom in "${CHROMS[@]}"; do
      run_cmd "$PYTHON_BIN" "$SCRIPT_DIR/cached_conditional.py" chromosome --tissue "$tissue" --chrom "$chrom" --gpu "$GPU_ID"
    done
  fi
  if [[ "$STAGE" == "finalize" || "$STAGE" == "all" ]]; then
    run_cmd "$PYTHON_BIN" "$SCRIPT_DIR/leave_one_layer_out.py" finalize --tissue "$tissue"
  fi
}

for t in "${TISSUES[@]}"; do
  run_tissue_optimized "$t"
done
