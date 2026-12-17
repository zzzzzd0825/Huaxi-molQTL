#!/usr/bin/env bash
# Batch runner for standalone figure subpanel scripts (Fig1a-Fig6g, FigS1a-FigS7g).

set -euo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd -- "$SCRIPT_DIR/.." && pwd)"
PATHS_LOCAL="$REPO_ROOT/config/paths.local.sh"

if [[ -f "$PATHS_LOCAL" ]]; then
  set -a
  source "$PATHS_LOCAL"
  set +a
fi

PANEL=""
FIGURE=""
GROUP="all"
RSCRIPT_BIN="${RSCRIPT_BIN:-Rscript}"
PYTHON_BIN="${PYTHON_BIN:-python3}"
DRY_RUN=0

usage() {
  cat <<'EOF'
Usage: bash 08_figures/run_all_figures.sh [options]

Options:
  --panel <PanelID>     Run a single subpanel (e.g., Fig1a, Fig4g, FigS2f)
  --figure <FigID>      Run all subpanels of one figure (e.g., Fig1..Fig6, FigS1..FigS7)
  --group <main|supp|all>
                        Filter figure group when --panel and --figure are unset (default: all)
  --out-dir <path>      Override HUAXI_FIG_OUT_DIR output directory
  --rscript <bin>       Rscript binary path or name (default: Rscript)
  --python <bin>        Python binary path or name (default: python3)
  --dry-run             Print planned execution commands without running scripts
  -h, --help            Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --panel)
      [[ $# -ge 2 ]] || { echo "ERROR: --panel requires a value" >&2; exit 2; }
      PANEL="$2"; shift 2 ;;
    --figure)
      [[ $# -ge 2 ]] || { echo "ERROR: --figure requires a value" >&2; exit 2; }
      FIGURE="$2"; shift 2 ;;
    --group)
      [[ $# -ge 2 ]] || { echo "ERROR: --group requires a value" >&2; exit 2; }
      GROUP="$2"; shift 2 ;;
    --out-dir)
      [[ $# -ge 2 ]] || { echo "ERROR: --out-dir requires a value" >&2; exit 2; }
      export HUAXI_FIG_OUT_DIR="$2"; shift 2 ;;
    --rscript)
      [[ $# -ge 2 ]] || { echo "ERROR: --rscript requires a value" >&2; exit 2; }
      RSCRIPT_BIN="$2"; shift 2 ;;
    --python)
      [[ $# -ge 2 ]] || { echo "ERROR: --python requires a value" >&2; exit 2; }
      PYTHON_BIN="$2"; shift 2 ;;
    --dry-run)
      DRY_RUN=1; shift ;;
    -h|--help)
      usage; exit 0 ;;
    *)
      echo "ERROR: Unknown option: $1" >&2; usage >&2; exit 2 ;;
  esac
done

case "$GROUP" in
  main|supp|all) ;;
  *) echo "ERROR: Invalid --group '$GROUP' (expected main, supp, or all)" >&2; exit 2 ;;
esac

export HUAXI_PROJECT_ROOT="${HUAXI_PROJECT_ROOT:-$REPO_ROOT}"
export HUAXI_FIGURE_AUX_DIR="${HUAXI_FIGURE_AUX_DIR:-$REPO_ROOT/results/figures/aux}"
export HUAXI_FIG_OUT_DIR="${HUAXI_FIG_OUT_DIR:-$HUAXI_PROJECT_ROOT/results/figures}"

declare -a SCRIPTS=()
while IFS= read -r f; do
  SCRIPTS+=("$f")
done < <(
  find "$SCRIPT_DIR" -maxdepth 2 -type f \( -name 'Fig*.R' -o -name 'Fig*.py' \) ! -name '*_common.R' | LC_ALL=C sort
)

declare -a SELECTED=()
for s in "${SCRIPTS[@]}"; do
  base_name="$(basename "$s")"
  panel_id="${base_name%.*}"
  fig_id="$(basename "$(dirname "$s")")"

  if [[ -n "$PANEL" ]]; then
    [[ "$panel_id" == "$PANEL" ]] || continue
  elif [[ -n "$FIGURE" ]]; then
    [[ "$fig_id" == "$FIGURE" ]] || continue
  else
    case "$GROUP" in
      main) [[ "$fig_id" =~ ^Fig[1-6]$ ]] || continue ;;
      supp) [[ "$fig_id" =~ ^FigS[1-7]$ ]] || continue ;;
      all) ;;
    esac
  fi
  SELECTED+=("$s")
done

if [[ "${#SELECTED[@]}" -eq 0 ]]; then
  echo "ERROR: No figure subpanel scripts matched the specified filters." >&2
  exit 2
fi

if [[ "$DRY_RUN" -eq 0 ]]; then
  mkdir -p "$HUAXI_FIG_OUT_DIR"
fi

failures=0
for s in "${SELECTED[@]}"; do
  if [[ "$s" == *.py ]]; then
    cmd=("$PYTHON_BIN" "$s")
  else
    cmd=("$RSCRIPT_BIN" --vanilla "$s")
  fi

  if [[ "$DRY_RUN" -eq 1 ]]; then
    printf '[DRY-RUN]'
    printf ' %q' "${cmd[@]}"
    printf '\n'
  else
    echo "[RUN] ${s#"$REPO_ROOT/"}"
    if ! "${cmd[@]}"; then
      echo "FAILED: ${s#"$REPO_ROOT/"}" >&2
      failures=$((failures + 1))
    fi
  fi
done

exit "$failures"
