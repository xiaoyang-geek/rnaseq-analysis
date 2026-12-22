#!/usr/bin/env bash
# Build a Bowtie2/RSEM index and quantify all samples against the de novo
# transcriptome.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  06_rsem_quant.sh --clean-dir DIR --reference FASTA --out-dir DIR [options]

Required:
  --clean-dir DIR        Directory with <sample>_clean_1.fastq.gz and _clean_2.fastq.gz
  --reference FASTA      Non-redundant transcript FASTA (e.g. all_cdhit.fasta)
  --out-dir DIR          Output directory

Options:
  --threads INT          Threads for RSEM/Bowtie2 (default: 8)
  --r1-suffix STR        Read 1 suffix (default: _clean_1.fastq.gz)
  --r2-suffix STR        Read 2 suffix (default: _clean_2.fastq.gz)
  --forward-prob FLOAT   RSEM --forward-prob (default: 0.5, unstranded)
                         0 or 1 for strand-specific libraries
  --keep-bam             Keep BAM output (default: --no-bam-output is used)
  -h, --help             Show this help

Outputs:
  <out-dir>/index/transcripts.*
  <out-dir>/samples/<sample>.genes.results
  <out-dir>/samples/<sample>.isoforms.results
  <out-dir>/samples/<sample>.stat/
  <out-dir>/mapping_rates.tsv
EOF
}

CLEAN_DIR=""
REFERENCE=""
OUT_DIR=""
THREADS=8
R1_SUFFIX="_clean_1.fastq.gz"
R2_SUFFIX="_clean_2.fastq.gz"
FORWARD_PROB=0.5
KEEP_BAM=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --clean-dir) CLEAN_DIR="$2"; shift 2 ;;
    --reference) REFERENCE="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --r1-suffix) R1_SUFFIX="$2"; shift 2 ;;
    --r2-suffix) R2_SUFFIX="$2"; shift 2 ;;
    --forward-prob) FORWARD_PROB="$2"; shift 2 ;;
    --keep-bam) KEEP_BAM=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$CLEAN_DIR" || -z "$REFERENCE" || -z "$OUT_DIR" ]]; then
  echo "ERROR: --clean-dir, --reference, and --out-dir are required." >&2
  usage >&2
  exit 1
fi
if [[ ! -d "$CLEAN_DIR" ]]; then
  echo "ERROR: clean-read directory not found: $CLEAN_DIR" >&2
  exit 1
fi
if [[ ! -s "$REFERENCE" ]]; then
  echo "ERROR: reference FASTA not found or empty: $REFERENCE" >&2
  exit 1
fi
for cmd in rsem-prepare-reference rsem-calculate-expression; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "ERROR: $cmd was not found in PATH." >&2
    exit 1
  fi
done

REF_ABS="$(realpath "$REFERENCE")"
mkdir -p "$OUT_DIR/index" "$OUT_DIR/samples" "$OUT_DIR/logs"

INDEX_PREFIX="$OUT_DIR/index/transcripts"
if [[ ! -f "${INDEX_PREFIX}.1.bt2" && ! -f "${INDEX_PREFIX}.1.bt2l" ]]; then
  echo "[rsem-prepare-reference] $REF_ABS"
  rsem-prepare-reference --bowtie2 "$REF_ABS" "$INDEX_PREFIX" \
    > "$OUT_DIR/logs/rsem-prepare-reference.log" 2>&1
fi

shopt -s nullglob
r1_files=("$CLEAN_DIR"/*"$R1_SUFFIX")
if (( ${#r1_files[@]} == 0 )); then
  echo "ERROR: no R1 files matching '$CLEAN_DIR'/*'$R1_SUFFIX'." >&2
  exit 1
fi

bam_flag="--no-bam-output"
if [[ "$KEEP_BAM" -eq 1 ]]; then
  bam_flag=""
fi

for f1 in "${r1_files[@]}"; do
  sample="$(basename "$f1")"
  sample="${sample%"$R1_SUFFIX"}"
  f2="$CLEAN_DIR/${sample}${R2_SUFFIX}"
  sample_prefix="$OUT_DIR/samples/${sample}"

  if [[ ! -f "$f2" ]]; then
    echo "ERROR: missing R2 file for $sample: $f2" >&2
    exit 1
  fi
  if [[ -s "${sample_prefix}.genes.results" ]]; then
    echo "[skip] $sample: ${sample_prefix}.genes.results already exists"
    continue
  fi

  echo "[RSEM] $sample"
  if [[ -n "$bam_flag" ]]; then
    rsem-calculate-expression \
      --paired-end \
      --bowtie2 \
      --num-threads "$THREADS" \
      --estimate-rspd \
      --forward-prob "$FORWARD_PROB" \
      --no-bam-output \
      "$f1" "$f2" "$INDEX_PREFIX" "$sample_prefix" \
      > "$OUT_DIR/logs/${sample}.rsem.log" 2>&1
  else
    rsem-calculate-expression \
      --paired-end \
      --bowtie2 \
      --num-threads "$THREADS" \
      --estimate-rspd \
      --forward-prob "$FORWARD_PROB" \
      "$f1" "$f2" "$INDEX_PREFIX" "$sample_prefix" \
      > "$OUT_DIR/logs/${sample}.rsem.log" 2>&1
  fi

  if [[ ! -s "${sample_prefix}.genes.results" ]]; then
    echo "ERROR: RSEM did not produce ${sample_prefix}.genes.results" >&2
    exit 1
  fi
done

printf 'sample\toverall_alignment_rate\n' > "$OUT_DIR/mapping_rates.tsv"
for stat_dir in "$OUT_DIR"/samples/*.stat; do
  [[ -d "$stat_dir" ]] || continue
  sample="$(basename "$stat_dir" .stat)"
  line="$(grep 'overall alignment' "$stat_dir/${sample}.cnt" 2>/dev/null | head -n 1 || true)"
  printf '%s\t%s\n' "$sample" "$line" >> "$OUT_DIR/mapping_rates.tsv"
done

echo "Done. RSEM results are in: $OUT_DIR/samples"
echo "Mapping summary: $OUT_DIR/mapping_rates.tsv"
