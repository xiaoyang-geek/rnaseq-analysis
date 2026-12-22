#!/usr/bin/env bash
# Functional annotation against Swiss-Prot with DIAMOND.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  08_annotate_swissprot.sh --db PREFIX --out-dir DIR [query options]

Required:
  --db PREFIX            DIAMOND database prefix; <prefix>.dmnd must exist
                         or be buildable from --swissprot-fasta
  --out-dir DIR          Output directory

Query options (at least one):
  --transcripts FASTA    Transcript FASTA; runs diamond blastx
  --proteins FASTA       Protein FASTA; runs diamond blastp

Database build:
  --swissprot-fasta FASTA  Uncompressed Swiss-Prot FASTA used to build the DB
                           if <prefix>.dmnd is missing

Options:
  --threads INT          DIAMOND threads (default: 8)
  --evalue FLOAT         E-value threshold (default: 1e-5)
  -h, --help             Show this help

Example:
  bash scripts/08_annotate_swissprot.sh \
    --transcripts results/reference/all_cdhit.fasta \
    --proteins results/orf/all_cdhit.fasta.transdecoder.pep \
    --swissprot-fasta databases/swissprot/swissprot \
    --db databases/swissprot/swissprot \
    --out-dir results/annotation/swissprot
EOF
}

TRANSCRIPTS=""
PROTEINS=""
SWISSPROT_FASTA=""
DB=""
OUT_DIR=""
THREADS=8
EVALUE="1e-5"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --transcripts) TRANSCRIPTS="$2"; shift 2 ;;
    --proteins) PROTEINS="$2"; shift 2 ;;
    --swissprot-fasta) SWISSPROT_FASTA="$2"; shift 2 ;;
    --db) DB="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --evalue) EVALUE="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$DB" || -z "$OUT_DIR" ]]; then
  echo "ERROR: --db and --out-dir are required." >&2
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

DB="${DB%.dmnd}"
mkdir -p "$OUT_DIR/logs"

if [[ ! -s "${DB}.dmnd" ]]; then
  if [[ -z "$SWISSPROT_FASTA" || ! -s "$SWISSPROT_FASTA" ]]; then
    echo "ERROR: ${DB}.dmnd does not exist. Provide --swissprot-fasta to build it." >&2
    exit 1
  fi
  echo "[diamond makedb] $SWISSPROT_FASTA"
  diamond makedb --in "$SWISSPROT_FASTA" --db "$DB" --threads "$THREADS" \
    > "$OUT_DIR/logs/diamond_makedb.log" 2>&1
fi

OUTFMT="6 qseqid sseqid pident length qlen slen evalue bitscore stitle"

if [[ -n "$TRANSCRIPTS" ]]; then
  echo "[diamond blastx] Swiss-Prot"
  diamond blastx \
    -d "$DB" -q "$TRANSCRIPTS" \
    -o "$OUT_DIR/swissprot_transcripts.tsv" \
    --more-sensitive --max-target-seqs 1 --outfmt "$OUTFMT" \
    --evalue "$EVALUE" --threads "$THREADS" \
    > "$OUT_DIR/logs/swissprot_blastx.log" 2>&1
fi

if [[ -n "$PROTEINS" ]]; then
  echo "[diamond blastp] Swiss-Prot"
  diamond blastp \
    -d "$DB" -q "$PROTEINS" \
    -o "$OUT_DIR/swissprot_proteins.tsv" \
    --more-sensitive --max-target-seqs 1 --outfmt "$OUTFMT" \
    --evalue "$EVALUE" --threads "$THREADS" \
    > "$OUT_DIR/logs/swissprot_blastp.log" 2>&1
fi

echo "Done. Outputs are in: $OUT_DIR"
if [[ -f "$OUT_DIR/swissprot_transcripts.tsv" ]]; then
  echo "  transcripts hits: $(wc -l < "$OUT_DIR/swissprot_transcripts.tsv")"
fi
if [[ -f "$OUT_DIR/swissprot_proteins.tsv" ]]; then
  echo "  proteins hits: $(wc -l < "$OUT_DIR/swissprot_proteins.tsv")"
fi
