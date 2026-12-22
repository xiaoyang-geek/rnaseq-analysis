#!/usr/bin/env bash
# Predict open reading frames and protein sequences with TransDecoder.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  04_transdecoder.sh --transcripts FASTA --out-dir DIR [options]

Required:
  --transcripts FASTA    Non-redundant transcript FASTA
  --out-dir DIR          Output directory

Options:
  --all-orfs             Report all ORFs instead of only the single best ORF
                         per transcript (default: --single_best_only)
  -h, --help             Show this help

Notes:
  Run this after 03_prepare_reference.sh. The protein FASTA
  (<input>.transdecoder.pep) is used by DIAMOND blastp, eggNOG-mapper and
  ColabFold. The transcript FASTA remains the input for DIAMOND blastx.
EOF
}

TRANSCRIPTS=""
OUT_DIR=""
SINGLE_BEST=1

while [[ $# -gt 0 ]]; do
  case "$1" in
    --transcripts) TRANSCRIPTS="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --all-orfs) SINGLE_BEST=0; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$TRANSCRIPTS" || -z "$OUT_DIR" ]]; then
  echo "ERROR: --transcripts and --out-dir are required." >&2
  usage >&2
  exit 1
fi
if [[ ! -s "$TRANSCRIPTS" ]]; then
  echo "ERROR: transcript FASTA not found or empty: $TRANSCRIPTS" >&2
  exit 1
fi
if ! command -v TransDecoder.LongOrfs >/dev/null 2>&1 || \
   ! command -v TransDecoder.Predict >/dev/null 2>&1; then
  echo "ERROR: TransDecoder commands were not found in PATH." >&2
  exit 1
fi

TRANSCRIPTS_ABS="$(realpath "$TRANSCRIPTS")"
BASE="$(basename "$TRANSCRIPTS_ABS")"
mkdir -p "$OUT_DIR/logs"
OUT_DIR_ABS="$(realpath "$OUT_DIR")"

PEP="$OUT_DIR_ABS/${BASE}.transdecoder.pep"
if [[ -s "$PEP" ]]; then
  echo "[skip] TransDecoder output already exists: $PEP"
  exit 0
fi

cd "$OUT_DIR_ABS"

echo "[TransDecoder.LongOrfs] $BASE"
TransDecoder.LongOrfs -t "$TRANSCRIPTS_ABS" \
  > "$OUT_DIR_ABS/logs/TransDecoder.LongOrfs.log" 2>&1

echo "[TransDecoder.Predict] $BASE"
if [[ "$SINGLE_BEST" -eq 1 ]]; then
  TransDecoder.Predict -t "$TRANSCRIPTS_ABS" --single_best_only \
    > "$OUT_DIR_ABS/logs/TransDecoder.Predict.log" 2>&1
else
  TransDecoder.Predict -t "$TRANSCRIPTS_ABS" \
    > "$OUT_DIR_ABS/logs/TransDecoder.Predict.log" 2>&1
fi

if [[ ! -s "$PEP" ]]; then
  echo "ERROR: TransDecoder did not produce $PEP" >&2
  exit 1
fi

echo "Done. Protein FASTA: $PEP"
