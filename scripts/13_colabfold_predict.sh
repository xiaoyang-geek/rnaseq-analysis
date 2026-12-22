#!/usr/bin/env bash
# Optional protein structure prediction with ColabFold.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  13_colabfold_predict.sh --proteins FASTA --out-dir DIR [options]

Required:
  --proteins FASTA       Protein FASTA (e.g. TransDecoder .pep)
  --out-dir DIR          Output directory

Options:
  --num-models INT       Number of models per input (default: 1)
  --num-recycle INT      Number of recycles (default: 3)
  -h, --help             Show this help

Notes:
  - This step is optional and compute-intensive; a GPU is strongly recommended.
  - Predictions are structural hypotheses, not experimental evidence. Validate
    before drawing functional conclusions.
  - Increase --num-models for more confident/pluralistic predictions.
EOF
}

PROTEINS=""
OUT_DIR=""
NUM_MODELS=1
NUM_RECYCLE=3

while [[ $# -gt 0 ]]; do
  case "$1" in
    --proteins) PROTEINS="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --num-models) NUM_MODELS="$2"; shift 2 ;;
    --num-recycle) NUM_RECYCLE="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$PROTEINS" || -z "$OUT_DIR" ]]; then
  echo "ERROR: --proteins and --out-dir are required." >&2
  usage >&2
  exit 1
fi
if [[ ! -s "$PROTEINS" ]]; then
  echo "ERROR: protein FASTA not found or empty: $PROTEINS" >&2
  exit 1
fi
if ! command -v colabfold_batch >/dev/null 2>&1; then
  echo "ERROR: colabfold_batch was not found in PATH. Activate the ColabFold environment." >&2
  exit 1
fi

mkdir -p "$OUT_DIR"
MARKER="$OUT_DIR/.colabfold_done"
if [[ -f "$MARKER" ]]; then
  echo "[skip] ColabFold already finished in: $OUT_DIR"
  exit 0
fi

if ! command -v nvidia-smi >/dev/null 2>&1; then
  echo "[warn] nvidia-smi not found; ColabFold will be much slower without a GPU." >&2
fi

echo "[ColabFold] models=$NUM_MODELS recycles=$NUM_RECYCLE"
colabfold_batch \
  "$PROTEINS" "$OUT_DIR" \
  --num-models "$NUM_MODELS" \
  --num-recycle "$NUM_RECYCLE" \
  > "$OUT_DIR/colabfold.log" 2>&1

touch "$MARKER"
echo "Done. Structures are in: $OUT_DIR"
