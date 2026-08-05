#!/bin/bash
# QC runner for the barcode extraction pipeline.
# Builds binaries, generates truth JSON, and validates production bitarrays
# against brute-force ground truth for all synthetic FASTA inputs.
set -euo pipefail

QC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$QC_DIR/.." && pwd)"

cd "$REPO_DIR"

# ── Build binaries ──────────────────────────────────────────────────────
echo "=== Building binaries ===" >&2
make 2>&1

mkdir -p qc/tmp

# ── Parameters ──────────────────────────────────────────────────────────
K="${1:-4}"
ENCODING="${2:-gc}"
FASTAS=(
    qc/data/synthetic_simple.fa
    qc/data/synthetic_homopolymer.fa
    qc/data/synthetic_multirecord.fa
)

PASS=0
FAIL=0

# ── Test loop ───────────────────────────────────────────────────────────
for FASTA in "${FASTAS[@]}"; do
    STEM=$(basename "$FASTA" .fa)
    TRUTH="qc/tmp/${STEM}_truth.json"
    BITARRAY="qc/tmp/${STEM}.bitarray"
    LOG="qc/tmp/${STEM}.log"

    echo "--- Testing ${STEM} k=${K} encoding=${ENCODING} ---" >&2

    # Generate ground truth
    python3 qc/bruteforce_kmer_truth.py \
        --fasta "$FASTA" \
        --k "$K" \
        --out "$TRUTH" \
        --encoding "$ENCODING" >&2

    # Build production bitarray
    echo "./bin/bdb-extract -k $K -l <(echo $FASTA) -o qc/tmp/${STEM} -t 1 --encoding ${ENCODING} --no-revcomp"
    # Create a temporary file list for barcodes
    echo "$FASTA" > "qc/tmp/${STEM}_list.txt"
    # --no-revcomp: bruteforce_kmer_truth.py predates reverse-complement marking
    # and lists only the k-mers literally present. The production default marks a
    # k-mer's reverse complement too, so the two only agree with RC disabled.
    ./bin/bdb-extract -k "$K" \
        -l "qc/tmp/${STEM}_list.txt" \
        -o "qc/tmp/${STEM}" \
        -t 1 \
        --encoding "$ENCODING" \
        --no-revcomp \
        > "$LOG" 2>&1

    if [ ! -f "$BITARRAY" ]; then
        echo "FAIL: ${STEM} — bitarray not produced" >&2
        echo "FAIL: $FASTA k=$K (no bitarray)"
        FAIL=$((FAIL + 1))
        continue
    fi

    # Validate against ground truth
    if python3 qc/bitarray_check.py \
        --bitarray "$BITARRAY" \
        --k "$K" \
        --truth-json "$TRUTH" \
        --encoding "$ENCODING"; then
        echo "QC PASS: ${STEM} k=${K}"
        PASS=$((PASS + 1))
    else
        echo "QC FAIL: ${STEM} k=${K}"
        FAIL=$((FAIL + 1))
    fi
done

# ── Summary ─────────────────────────────────────────────────────────────
echo ""
echo "=== Extraction QC Summary ==="
echo "  Passed: $PASS"
echo "  Failed: $FAIL"
if [ "$FAIL" -gt 0 ]; then
    exit 1
fi
