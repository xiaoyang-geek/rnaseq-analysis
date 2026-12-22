#!/usr/bin/env bash
# Orthology-based functional annotation with eggNOG-mapper.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  11_eggnog_annotate.sh --proteins FASTA --dmnd-db FILE --data-dir DIR \
    --out-dir DIR [options]

Required:
  --proteins FASTA       Protein FASTA (e.g. TransDecoder .pep)
  --dmnd-db FILE         eggNOG diamond database (eggnog_proteins.dmnd)
  --data-dir DIR         eggNOG data directory containing eggnog.db
  --out-dir DIR          Output directory

Options:
  --threads INT          CPU threads (default: 8)
  --evalue FLOAT         E-value threshold (default: 1e-5)
  --prefix STR           Output prefix (default: eggnog)
  -h, --help             Show this help

Example database:
  wget http://eggnog5.embl.de/download/emapperdb-5.0.2/eggnog_proteins.dmnd.gz
  wget http://eggnog5.embl.de/download/emapperdb-5.0.2/eggnog.db.gz
  gunzip eggnog_proteins.dmnd.gz eggnog.db.gz
EOF
}

PROTEINS=""
DMND_DB=""
DATA_DIR=""
OUT_DIR=""
THREADS=8
EVALUE="1e-5"
PREFIX="eggnog"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --proteins) PROTEINS="$2"; shift 2 ;;
    --dmnd-db) DMND_DB="$2"; shift 2 ;;
    --data-dir) DATA_DIR="$2"; shift 2 ;;
    --out-dir) OUT_DIR="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --evalue) EVALUE="$2"; shift 2 ;;
    --prefix) PREFIX="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$PROTEINS" || -z "$DMND_DB" || -z "$DATA_DIR" || -z "$OUT_DIR" ]]; then
  echo "ERROR: --proteins, --dmnd-db, --data-dir, and --out-dir are required." >&2
  usage >&2
  exit 1
fi
if [[ ! -s "$PROTEINS" ]]; then
  echo "ERROR: protein FASTA not found or empty: $PROTEINS" >&2
  exit 1
fi
if [[ ! -s "$DMND_DB" ]]; then
  echo "ERROR: eggNOG diamond database not found: $DMND_DB" >&2
  exit 1
fi
if [[ ! -f "$DATA_DIR/eggnog.db" ]]; then
  echo "ERROR: $DATA_DIR/eggnog.db not found." >&2
  exit 1
fi
if ! command -v emapper.py >/dev/null 2>&1; then
  echo "ERROR: emapper.py was not found in PATH." >&2
  exit 1
fi

mkdir -p "$OUT_DIR/logs"
ANN="$OUT_DIR/${PREFIX}.emapper.annotations"
if [[ -s "$ANN" ]]; then
  echo "[skip] eggNOG output already exists: $ANN"
  exit 0
fi

echo "[eggNOG-mapper] $PREFIX"
emapper.py \
  -i "$PROTEINS" \
  -o "$OUT_DIR/$PREFIX" \
  -m diamond \
  --dmnd_db "$DMND_DB" \
  --data_dir "$DATA_DIR" \
  --cpu "$THREADS" \
  --evalue "$EVALUE" \
  > "$OUT_DIR/logs/${PREFIX}.emapper.log" 2>&1

if [[ ! -s "$ANN" ]]; then
  echo "ERROR: eggNOG-mapper did not produce $ANN" >&2
  exit 1
fi

echo "Done."
echo "  annotations: $ANN"
echo "  hits:        $OUT_DIR/${PREFIX}.emapper.hits"
