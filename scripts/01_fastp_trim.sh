#!/usr/bin/env bash
# Quality control and adapter trimming for paired-end RNA-seq reads.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  01_fastp_trim.sh --raw-dir DIR --out-dir DIR [options]

Required:
  --raw-dir DIR          Directory with <sample>_1.fastq.gz and <sample>_2.fastq.gz
  --out-dir DIR          Output directory (clean/ and fastp/ will be created)

Options:
  --threads INT          Threads for fastp (default: 8)
  --r1-suffix STR        Read 1 suffix (default: _1.fastq.gz)
  --r2-suffix STR        Read 2 suffix (default: _2.fastq.gz)
  --min-len INT          Discard reads shorter than this length (default: 20)
  --qualified-quality INT  Minimum base quality (default: 20)
  --unqualified-percent-limit INT  Max percentage of low-quality bases (default: 30)
  --n-base-limit INT     Max number of N bases per read (default: 10)
  -h, --help             Show this help
EOF
}

RAW_DIR=""
OUT_DIR=""
THREADS=8
R1_SUFFIX="_1.fastq.gz"
R2_SUFFIX="_2.fastq.gz"
MIN_LEN=20
QUALITY=20
UNQUAL_PER=30
N_BASE=10

while [[ $# -gt 0 ]]; do
  case "$1" in
    --raw-dir) RAW_DIR="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --r1-suffix) R1_SUFFIX="$2"; shift 2 ;;
    --r2-suffix) R2_SUFFIX="$2"; shift 2 ;;
    --min-len) MIN_LEN="$2"; shift 2 ;;
    --qualified-quality) QUALITY="$2"; shift 2 ;;
    --unqualified-percent-limit) UNQUAL_PER="$2"; shift 2 ;;
    --n-base-limit) N_BASE="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$RAW_DIR" || -z "$OUT_DIR" ]]; then
  echo "ERROR: --raw-dir and --out-dir are required." >&2
  usage >&2
  exit 1
fi
if [[ ! -d "$RAW_DIR" ]]; then
  echo "ERROR: raw directory not found: $RAW_DIR" >&2
  exit 1
fi
if ! command -v fastp >/dev/null 2>&1; then
  echo "ERROR: fastp was not found in PATH. Activate the analysis environment first." >&2
  exit 1
fi

mkdir -p "$OUT_DIR/clean" "$OUT_DIR/fastp" "$OUT_DIR/logs"

shopt -s nullglob
r1_files=("$RAW_DIR"/*"$R1_SUFFIX")
if (( ${#r1_files[@]} == 0 )); then
  echo "ERROR: no R1 files matching '$RAW_DIR'/*'$R1_SUFFIX'." >&2
  exit 1
fi

for f1 in "${r1_files[@]}"; do
  sample="$(basename "$f1")"
  sample="${sample%"$R1_SUFFIX"}"
  f2="$RAW_DIR/${sample}${R2_SUFFIX}"

  if [[ ! -f "$f2" ]]; then
    echo "ERROR: missing R2 file for $sample: $f2" >&2
    exit 1
  fi

  echo "[fastp] $sample"
  fastp \
    -i "$f1" -I "$f2" \
    -o "$OUT_DIR/clean/${sample}_clean_1.fastq.gz" \
    -O "$OUT_DIR/clean/${sample}_clean_2.fastq.gz" \
    -w "$THREADS" -z 4 -l "$MIN_LEN" \
    -q "$QUALITY" -u "$UNQUAL_PER" -n "$N_BASE" \
    --detect_adapter_for_pe \
    -h "$OUT_DIR/fastp/${sample}.fastp.html" \
    -j "$OUT_DIR/fastp/${sample}.fastp.json" \
    > "$OUT_DIR/logs/${sample}.fastp.log" 2>&1

  if [[ ! -s "$OUT_DIR/clean/${sample}_clean_1.fastq.gz" || \
        ! -s "$OUT_DIR/clean/${sample}_clean_2.fastq.gz" ]]; then
    echo "ERROR: fastp did not produce clean reads for $sample" >&2
    exit 1
  fi
done

echo "Done. Clean reads are in: $OUT_DIR/clean"
