#!/usr/bin/env bash
# Build a taxon-restricted NR subset and a DIAMOND database.
# The default taxid 7742 is Vertebrata; change --taxid for other taxa.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  09_prepare_nr_subset.sh --nr-fasta FILE --accession2taxid FILE \
    --db-dir DIR --taxid INT [options]

Required:
  --nr-fasta FILE        NCBI nr protein FASTA (plain or .gz)
  --accession2taxid FILE NCBI prot.accession2taxid file
  --db-dir DIR           Directory for the filtered FASTA and DIAMOND database
  --taxid INT            Taxonomy ID to retain (default example: 7742 Vertebrata)

Options:
  --threads INT          Threads for diamond makedb (default: 8)
  -h, --help             Show this help

Notes:
  - taxonkit, csvtk, seqtk and diamond must be in PATH.
  - taxonkit needs a local taxonomy database (taxdump). Set TAXONKIT_DB if the
    default location (~/.taxonkit) is not populated.
  - A full NR download is very large. Restricting to a taxon saves time and
    disk but can miss distant homologs; use a broader taxid or full NR if that
    matters for your question.
  - The output DIAMOND prefix is <db-dir>/nr_<taxid>.
EOF
}

NR_FASTA=""
ACC2TAXID=""
DB_DIR=""
TAXID="7742"
THREADS=8

while [[ $# -gt 0 ]]; do
  case "$1" in
    --nr-fasta) NR_FASTA="$2"; shift 2 ;;
    --accession2taxid) ACC2TAXID="$2"; shift 2 ;;
    --db-dir) DB_DIR="$2"; shift 2 ;;
    --taxid) TAXID="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unknown parameter: $1" >&2; usage >&2; exit 1 ;;
  esac
done

if [[ -z "$NR_FASTA" || -z "$ACC2TAXID" || -z "$DB_DIR" ]]; then
  echo "ERROR: --nr-fasta, --accession2taxid, and --db-dir are required." >&2
  usage >&2
  exit 1
fi
if [[ ! -s "$NR_FASTA" ]]; then
  echo "ERROR: NR FASTA not found or empty: $NR_FASTA" >&2
  exit 1
fi
if [[ ! -s "$ACC2TAXID" ]]; then
  echo "ERROR: accession2taxid file not found or empty: $ACC2TAXID" >&2
  exit 1
fi
for cmd in taxonkit csvtk seqtk diamond; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    echo "ERROR: $cmd was not found in PATH." >&2
    exit 1
  fi
done

DB_DIR="$(mkdir -p "$DB_DIR" && realpath "$DB_DIR")"
DB_PREFIX="$DB_DIR/nr_${TAXID}"

if [[ -s "${DB_PREFIX}.dmnd" ]]; then
  echo "[skip] DIAMOND database already exists: ${DB_PREFIX}.dmnd"
  exit 0
fi

TAXID_FILE="$DB_DIR/taxid_${TAXID}.txt"
ACC_FILE="$DB_DIR/acc_${TAXID}.txt"
SUB_FASTA="$DB_DIR/nr_${TAXID}.fa"

if [[ ! -s "$TAXID_FILE" ]]; then
  echo "[taxonkit] listing descendants of taxid $TAXID"
  taxonkit list --ids "$TAXID" --indent "" > "$TAXID_FILE" \
    2> "$DB_DIR/taxonkit_${TAXID}.log"
fi
if [[ ! -s "$TAXID_FILE" ]]; then
  echo "ERROR: taxonkit produced no taxids. Check TAXONKIT_DB." >&2
  exit 1
fi

if [[ ! -s "$ACC_FILE" ]]; then
  echo "[csvtk] selecting accession.version for taxid $TAXID"
  csvtk -t grep -f taxid -P "$TAXID_FILE" "$ACC2TAXID" \
    | csvtk -t cut -f accession.version > "$ACC_FILE"
fi
if [[ ! -s "$ACC_FILE" ]]; then
  echo "ERROR: no accessions matched taxid $TAXID." >&2
  exit 1
fi

if [[ ! -s "$SUB_FASTA" ]]; then
  echo "[seqtk] extracting taxid $TAXID sequences from NR"
  if [[ "$NR_FASTA" == *.gz ]]; then
    gzip -dc "$NR_FASTA" | seqtk subseq - "$ACC_FILE" > "$SUB_FASTA"
  else
    seqtk subseq "$NR_FASTA" "$ACC_FILE" > "$SUB_FASTA"
  fi
fi
if [[ ! -s "$SUB_FASTA" ]]; then
  echo "ERROR: filtered NR FASTA is empty: $SUB_FASTA" >&2
  exit 1
fi

echo "[diamond makedb] nr_${TAXID}"
diamond makedb --in "$SUB_FASTA" --db "$DB_PREFIX" --threads "$THREADS" \
  > "$DB_DIR/diamond_makedb_${TAXID}.log" 2>&1

echo "Done."
echo "  sequences: $(grep -c '^>' "$SUB_FASTA" || true)"
echo "  database:  ${DB_PREFIX}.dmnd"
