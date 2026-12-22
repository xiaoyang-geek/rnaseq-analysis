#!/usr/bin/env bash
# Optional assembly QC: sequence statistics and BUSCO completeness.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  05_assembly_qc.sh --transcripts FASTA --out-dir DIR [options]

Required:
  --transcripts FASTA    Non-redundant transcript FASTA
  --out-dir DIR          Output directory

Options:
  --threads INT          CPU threads for BUSCO (default: 8)
  --lineage STR          BUSCO lineage, e.g. eukaryota_odb10
                         If omitted, BUSCO --auto-lineage is used
  -h, --help             Show this help

Notes:
  seqkit stats is required. BUSCO is optional; if it is not installed the
  script still writes seqkit statistics and exits successfully.
EOF
}

TRANSCRIPTS=""
OUT_DIR=""
THREADS=8
LINEAGE=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --transcripts) TRANSCRIPTS="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --lineage) LINEAGE="$2"; shift 2 ;;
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
if ! command -v seqkit >/dev/null 2>&1; then
  echo "ERROR: seqkit was not found in PATH." >&2
  exit 1
fi

mkdir -p "$OUT_DIR"
echo "[seqkit stats]"
seqkit stats -T -a "$TRANSCRIPTS" > "$OUT_DIR/seqkit_stats.tsv"
cat "$OUT_DIR/seqkit_stats.tsv"

BASE="$(basename "$TRANSCRIPTS")"
if command -v busco >/dev/null 2>&1; then
  BUSCO_OUT="$OUT_DIR/busco_${BASE}"
  if [[ -d "$BUSCO_OUT" ]]; then
    echo "[skip] BUSCO output directory already exists: $BUSCO_OUT"
  else
    echo "[BUSCO] mode=transcriptome"
    if [[ -n "$LINEAGE" ]]; then
      busco -i "$TRANSCRIPTS" -m transcriptome -l "$LINEAGE" -c "$THREADS" \
        -o "busco_${BASE}" --out_path "$OUT_DIR" \
        > "$OUT_DIR/busco.log" 2>&1
    else
      busco -i "$TRANSCRIPTS" -m transcriptome --auto-lineage -c "$THREADS" \
        -o "busco_${BASE}" --out_path "$OUT_DIR" \
        > "$OUT_DIR/busco.log" 2>&1
    fi
    echo "BUSCO output: $BUSCO_OUT"
  fi
else
  echo "[warn] BUSCO was not found; skipped completeness evaluation." >&2
fi

echo "Done. QC output is in: $OUT_DIR"
