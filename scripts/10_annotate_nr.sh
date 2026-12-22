#!/usr/bin/env bash
# Functional annotation against a (taxon-restricted) NCBI NR DIAMOND database.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  10_annotate_nr.sh --nr-db PREFIX --out-dir DIR [query options]

Required:
  --nr-db PREFIX         DIAMOND NR database prefix (<prefix>.dmnd)
  --out-dir DIR          Output directory

Query options (at least one):
  --transcripts FASTA    Transcript FASTA; runs diamond blastx
  --proteins FASTA       Protein FASTA; runs diamond blastp

Options:
  --threads INT          DIAMOND threads (default: 8)
  --evalue FLOAT         E-value threshold (default: 1e-5)
  --chunks INT           Split transcript queries into N parts (default: 4)
  --more-sensitive       Use --more-sensitive instead of the default --sensitive
  -h, --help             Show this help

Notes:
  Query splitting is useful for very large transcript sets. The script does not
  build the NR database; use 09_prepare_nr_subset.sh first.
EOF
}

TRANSCRIPTS=""
PROTEINS=""
NR_DB=""
OUT_DIR=""
THREADS=8
EVALUE="1e-5"
CHUNKS=4
SENS_FLAG="--sensitive"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --transcripts) TRANSCRIPTS="$2"; shift 2 ;;
    --proteins) PROTEINS="$2"; shift 2 ;;
    --nr-db) NR_DB="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --evalue) EVALUE="$2"; shift 2 ;;
    --chunks) CHUNKS="$2"; shift 2 ;;
    --more-sensitive) SENS_FLAG="--more-sensitive"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$NR_DB" || -z "$OUT_DIR" ]]; then
  echo "ERROR: --nr-db and --out-dir are required." >&2
  usage >&2
  exit 1
fi
if [[ -z "$TRANSCRIPTS" && -z "$PROTEINS" ]]; then
  echo "ERROR: provide at least one of --transcripts or --proteins." >&2
  exit 1
fi
if [[ -n "$TRANSCRIPTS" && ! -s "$TRANSCRIPTS" ]]; then
  echo "ERROR: transcript FASTA not found or empty: $TRANSCRIPTS" >&2
  exit 1
fi
if [[ -n "$PROTEINS" && ! -s "$PROTEINS" ]]; then
  echo "ERROR: protein FASTA not found or empty: $PROTEINS" >&2
  exit 1
fi
if ! command -v diamond >/dev/null 2>&1; then
  echo "ERROR: diamond was not found in PATH." >&2
  exit 1
fi

NR_DB="${NR_DB%.dmnd}"
if [[ ! -s "${NR_DB}.dmnd" ]]; then
  echo "ERROR: NR DIAMOND database not found: ${NR_DB}.dmnd" >&2
  echo "       Build it with 09_prepare_nr_subset.sh or point --nr-db to an existing DB." >&2
  exit 1
fi

mkdir -p "$OUT_DIR/logs"

OUTFMT="6 qseqid sseqid pident length qlen slen evalue bitscore stitle"

if [[ -n "$TRANSCRIPTS" ]]; then
  if [[ "$CHUNKS" -gt 1 ]]; then
    if ! command -v seqkit >/dev/null 2>&1; then
      echo "ERROR: seqkit is required when --chunks > 1." >&2
      exit 1
    fi
    SPLIT_DIR="$OUT_DIR/split_${CHUNKS}"
    PART_DIR="$OUT_DIR/parts_${CHUNKS}"
    mkdir -p "$SPLIT_DIR" "$PART_DIR"

    if [[ -z "$(ls -A "$SPLIT_DIR" 2>/dev/null)" ]]; then
      echo "[seqkit split2] $TRANSCRIPTS -> $SPLIT_DIR"
      seqkit split2 -p "$CHUNKS" -O "$SPLIT_DIR" "$TRANSCRIPTS" \
        > "$OUT_DIR/logs/seqkit_split.log" 2>&1
    fi

    shopt -s nullglob
    split_parts=("$SPLIT_DIR"/*)
    if (( ${#split_parts[@]} == 0 )); then
      echo "ERROR: seqkit split2 produced no files in $SPLIT_DIR" >&2
      exit 1
    fi

    for part in "${split_parts[@]}"; do
      [[ -f "$part" ]] || continue
      part_name="$(basename "$part")"
      echo "[diamond blastx] $part_name"
      diamond blastx \
        -d "$NR_DB" -q "$part" \
        -o "$PART_DIR/${part_name}.nr.tsv" \
        $SENS_FLAG --max-target-seqs 1 --outfmt "$OUTFMT" \
        --evalue "$EVALUE" --threads "$THREADS" \
        > "$OUT_DIR/logs/${part_name}.blastx.log" 2>&1
    done

    cat "$PART_DIR"/*.nr.tsv > "$OUT_DIR/nr_transcripts.tsv"
  else
    echo "[diamond blastx] $TRANSCRIPTS"
    diamond blastx \
      -d "$NR_DB" -q "$TRANSCRIPTS" \
      -o "$OUT_DIR/nr_transcripts.tsv" \
      $SENS_FLAG --max-target-seqs 1 --outfmt "$OUTFMT" \
      --evalue "$EVALUE" --threads "$THREADS" \
      > "$OUT_DIR/logs/nr_blastx.log" 2>&1
  fi
fi

if [[ -n "$PROTEINS" ]]; then
  echo "[diamond blastp] $PROTEINS"
  diamond blastp \
    -d "$NR_DB" -q "$PROTEINS" \
    -o "$OUT_DIR/nr_proteins.tsv" \
    $SENS_FLAG --max-target-seqs 1 --outfmt "$OUTFMT" \
    --evalue "$EVALUE" --threads "$THREADS" \
    > "$OUT_DIR/logs/nr_blastp.log" 2>&1
fi

echo "Done. Outputs are in: $OUT_DIR"
if [[ -f "$OUT_DIR/nr_transcripts.tsv" ]]; then
  echo "  transcript hits: $(wc -l < "$OUT_DIR/nr_transcripts.tsv")"
fi
if [[ -f "$OUT_DIR/nr_proteins.tsv" ]]; then
  echo "  protein hits: $(wc -l < "$OUT_DIR/nr_proteins.tsv")"
fi
