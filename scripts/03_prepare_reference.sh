#!/usr/bin/env bash
# Build a non-redundant de novo transcript reference:
# longest isoform per Trinity gene -> sample prefix -> cd-hit-est.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  03_prepare_reference.sh --assembly-dir DIR --out-dir DIR [options]

Required:
  --assembly-dir DIR     Directory with <sample>_trinity/Trinity.fasta
  --out-dir DIR          Output directory

Options:
  --threads INT          Threads for cd-hit-est (default: 16)
  --identity FLOAT       cd-hit-est identity threshold (default: 0.99)
  --min-coverage FLOAT   cd-hit-est -aS, shorter-sequence coverage (default: 0.9)
  --cdhit-memory INT     cd-hit-est -M in MB; 0 means unlimited (default: 0)
  --trinity-home DIR     Trinity installation directory, if not using $TRINITY_HOME
  -h, --help             Show this help

Notes:
  - The longest transcript per Trinity gene is extracted with Trinity's
    get_longest_isoform_seq_per_trinity_gene.pl utility.
  - Sample names are prefixed to transcript IDs BEFORE merging. Otherwise
    TRINITY_DN... IDs collide across samples and downstream tools see duplicate
    FASTA headers.
  - The merged FASTA is checked for duplicate first-word IDs before cd-hit-est.
EOF
}

ASSEMBLY_DIR=""
OUT_DIR=""
THREADS=16
IDENTITY=0.99
MIN_COVERAGE=0.9
CDHIT_MEMORY=0
TRINITY_HOME_OPT=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --assembly-dir) ASSEMBLY_DIR="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --identity) IDENTITY="$2"; shift 2 ;;
    --min-coverage) MIN_COVERAGE="$2"; shift 2 ;;
    --cdhit-memory) CDHIT_MEMORY="$2"; shift 2 ;;
    --trinity-home) TRINITY_HOME_OPT="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$ASSEMBLY_DIR" || -z "$OUT_DIR" ]]; then
  echo "ERROR: --assembly-dir and --out-dir are required." >&2
  usage >&2
  exit 1
fi
if [[ ! -d "$ASSEMBLY_DIR" ]]; then
  echo "ERROR: assembly directory not found: $ASSEMBLY_DIR" >&2
  exit 1
fi
if ! command -v cd-hit-est >/dev/null 2>&1; then
  echo "ERROR: cd-hit-est was not found in PATH." >&2
  exit 1
fi
if ! command -v perl >/dev/null 2>&1; then
  echo "ERROR: perl was not found in PATH." >&2
  exit 1
fi

find_longest_script() {
  local candidate=""
  if [[ -n "$TRINITY_HOME_OPT" ]]; then
    candidate="$TRINITY_HOME_OPT/util/misc/get_longest_isoform_seq_per_trinity_gene.pl"
    if [[ -f "$candidate" ]]; then printf '%s\n' "$candidate"; return 0; fi
  fi
  if [[ -n "${TRINITY_HOME:-}" ]]; then
    candidate="$TRINITY_HOME/util/misc/get_longest_isoform_seq_per_trinity_gene.pl"
    if [[ -f "$candidate" ]]; then printf '%s\n' "$candidate"; return 0; fi
  fi
  if command -v get_longest_isoform_seq_per_trinity_gene.pl >/dev/null 2>&1; then
    command -v get_longest_isoform_seq_per_trinity_gene.pl
    return 0
  fi
  if [[ -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}" ]]; then
    candidate="$(find "${CONDA_PREFIX}" -maxdepth 6 -type f \
      -name 'get_longest_isoform_seq_per_trinity_gene.pl' 2>/dev/null | head -n 1 || true)"
    if [[ -n "$candidate" ]]; then printf '%s\n' "$candidate"; return 0; fi
  fi
  return 1
}

LONGEST_SCRIPT="$(find_longest_script || true)"
if [[ -z "$LONGEST_SCRIPT" || ! -f "$LONGEST_SCRIPT" ]]; then
  echo "ERROR: could not locate get_longest_isoform_seq_per_trinity_gene.pl." >&2
  echo "       Set TRINITY_HOME, pass --trinity-home, or activate the Trinity environment." >&2
  exit 1
fi

mkdir -p "$OUT_DIR/longest_isoforms" "$OUT_DIR/prefixed" "$OUT_DIR/logs"
: > "$OUT_DIR/all_longest.fasta"

shopt -s nullglob
assembly_files=("$ASSEMBLY_DIR"/*_trinity/Trinity.fasta)
if (( ${#assembly_files[@]} == 0 )); then
  echo "ERROR: no assemblies matching '$ASSEMBLY_DIR'/*_trinity/Trinity.fasta." >&2
  exit 1
fi

for fasta in "${assembly_files[@]}"; do
  sample_dir="$(dirname "$fasta")"
  sample="$(basename "$sample_dir")"
  sample="${sample%_trinity}"
  longest="$OUT_DIR/longest_isoforms/${sample}.longest.fa"
  prefixed="$OUT_DIR/prefixed/${sample}.fasta"

  echo "[longest] $sample"
  perl "$LONGEST_SCRIPT" "$fasta" > "$longest"

  if [[ ! -s "$longest" ]]; then
    echo "ERROR: longest-isoform extraction produced an empty file for $sample" >&2
    exit 1
  fi

  # Keep only the first FASTA token after the prefix. This makes transcript IDs
  # unambiguous for RSEM, DIAMOND, TransDecoder, and downstream joins.
  awk -v prefix="$sample" '
    /^>/ {
      id = $1
      sub(/^>/, "", id)
      print ">" prefix "_" id
      next
    }
    { print }
  ' "$longest" > "$prefixed"

  cat "$prefixed" >> "$OUT_DIR/all_longest.fasta"
done

dup_headers="$(grep '^>' "$OUT_DIR/all_longest.fasta" | sort | uniq -d | head -n 5 || true)"
if [[ -n "$dup_headers" ]]; then
  echo "ERROR: duplicate FASTA headers remain after sample prefixing, e.g.:" >&2
  printf '%s\n' "$dup_headers" >&2
  exit 1
fi

echo "[cd-hit-est] identity=$IDENTITY coverage=$MIN_COVERAGE"
cd-hit-est \
  -i "$OUT_DIR/all_longest.fasta" \
  -o "$OUT_DIR/all_cdhit.fasta" \
  -c "$IDENTITY" \
  -G 0 \
  -aS "$MIN_COVERAGE" \
  -T "$THREADS" \
  -M "$CDHIT_MEMORY" \
  -d 0 \
  > "$OUT_DIR/logs/cdhit.log" 2>&1

if [[ ! -s "$OUT_DIR/all_cdhit.fasta" ]]; then
  echo "ERROR: cd-hit-est did not produce all_cdhit.fasta" >&2
  exit 1
fi

before="$(grep -c '^>' "$OUT_DIR/all_longest.fasta" || true)"
after="$(grep -c '^>' "$OUT_DIR/all_cdhit.fasta" || true)"
echo "Done."
echo "  longest-isoform transcripts: $before"
echo "  non-redundant transcripts:   $after"
echo "  reference: $OUT_DIR/all_cdhit.fasta"
