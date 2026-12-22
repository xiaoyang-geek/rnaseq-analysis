#!/usr/bin/env bash
# Per-sample de novo transcriptome assembly with Trinity.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  02_trinity_assembly.sh --clean-dir DIR --out-dir DIR [options]

Required:
  --clean-dir DIR        Directory with <sample>_clean_1.fastq.gz and _clean_2.fastq.gz
  --out-dir DIR          Output directory

Options:
  --threads INT          CPU threads for Trinity (default: 16)
  --max-memory STR       Maximum memory for Trinity, e.g. 100G (default: 100G)
  --min-contig-length INT  Minimum contig length (default: 300)
  --r1-suffix STR        Read 1 suffix (default: _clean_1.fastq.gz)
  --r2-suffix STR        Read 2 suffix (default: _clean_2.fastq.gz)
  -h, --help             Show this help

Notes:
  - Each sample is assembled independently, then merged and de-replicated by
    03_prepare_reference.sh. This keeps sample origin and sample-specific
    transcripts, at the cost of more total compute and redundancy.
  - Trinity refuses to reuse an existing output directory. The script skips
    samples that already have Trinity.fasta and stops on incomplete directories.
EOF
}

CLEAN_DIR=""
OUT_DIR=""
THREADS=16
MAX_MEMORY="100G"
MIN_CONTIG=300
R1_SUFFIX="_clean_1.fastq.gz"
R2_SUFFIX="_clean_2.fastq.gz"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --clean-dir) CLEAN_DIR="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --max-memory) MAX_MEMORY="$2"; shift 2 ;;
    --min-contig-length) MIN_CONTIG="$2"; shift 2 ;;
    --r1-suffix) R1_SUFFIX="$2"; shift 2 ;;
    --r2-suffix) R2_SUFFIX="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$CLEAN_DIR" || -z "$OUT_DIR" ]]; then
  echo "ERROR: --clean-dir and --out-dir are required." >&2
  usage >&2
  exit 1
fi
if [[ ! -d "$CLEAN_DIR" ]]; then
  echo "ERROR: clean-read directory not found: $CLEAN_DIR" >&2
  exit 1
fi
if ! command -v Trinity >/dev/null 2>&1; then
  echo "ERROR: Trinity was not found in PATH. Activate the Trinity environment first." >&2
  exit 1
fi

mkdir -p "$OUT_DIR/logs"

shopt -s nullglob
r1_files=("$CLEAN_DIR"/*"$R1_SUFFIX")
if (( ${#r1_files[@]} == 0 )); then
  echo "ERROR: no R1 files matching '$CLEAN_DIR'/*'$R1_SUFFIX'." >&2
  exit 1
fi

for f1 in "${r1_files[@]}"; do
  sample="$(basename "$f1")"
  sample="${sample%"$R1_SUFFIX"}"
  f2="$CLEAN_DIR/${sample}${R2_SUFFIX}"
  trinity_out="$OUT_DIR/${sample}_trinity"

  if [[ ! -f "$f2" ]]; then
    echo "ERROR: missing R2 file for $sample: $f2" >&2
    exit 1
  fi

  if [[ -f "$trinity_out/Trinity.fasta" ]]; then
    echo "[skip] $sample: $trinity_out/Trinity.fasta already exists"
    continue
  fi
  if [[ -d "$trinity_out" ]]; then
    echo "ERROR: incomplete Trinity output directory exists: $trinity_out" >&2
    echo "       Remove it manually or use a new --out-dir." >&2
    exit 1
  fi

  echo "[Trinity] $sample"
  Trinity \
    --seqType fq \
    --left "$f1" --right "$f2" \
    --CPU "$THREADS" \
    --max_memory "$MAX_MEMORY" \
    --min_contig_length "$MIN_CONTIG" \
    --output "$trinity_out" \
    > "$OUT_DIR/logs/${sample}.trinity.log" 2>&1

  if [[ ! -s "$trinity_out/Trinity.fasta" ]]; then
    echo "ERROR: Trinity did not produce $trinity_out/Trinity.fasta" >&2
    exit 1
  fi
done

echo "Done. Assemblies are in: $OUT_DIR"
