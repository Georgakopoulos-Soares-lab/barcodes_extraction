#!/bin/bash
# QC test for extract_barcodes.cpp inversion.
#
# Validates that extract_barcodes correctly inverts a presence bitarray
# (bit=1 = observed) into an absent bitarray (bit=1 = NOT observed).
set -euo pipefail

QC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$QC_DIR/.." && pwd)"

cd "$REPO_DIR"

echo "=== extract_barcodes inversion QC ===" >&2

K="${1:-4}"
ENCODING="${2:-gc}"
mkdir -p qc/tmp

FASTA="qc/data/synthetic_simple.fa"
PRESENCE_BITARRAY="qc/tmp/inversion_presence.bitarray"
ABSENT_BITARRAY="qc/tmp/inversion_absent.bitarray"
TRUTH_JSON="qc/tmp/inversion_truth.json"

# ── Check extract_barcodes exists ──────────────────────────────────────
if [ ! -f "bin/extract_barcodes" ]; then
    echo "WARNING: bin/extract_barcodes not found. Run 'make optional' first." >&2
    echo "SKIP: extract_barcodes not built"
    exit 0
fi

# ── Build presence bitarray ────────────────────────────────────────────
echo "Building presence bitarray..." >&2
echo "$FASTA" > "qc/tmp/inversion_list.txt"
./bin/barcodes -k "$K" \
    -l "qc/tmp/inversion_list.txt" \
    -o "qc/tmp/inversion_presence" \
    -t 1 \
    --encoding "$ENCODING" \
    > /dev/null 2>&1

if [ ! -f "$PRESENCE_BITARRAY" ]; then
    echo "FAIL: Presence bitarray not produced"
    exit 1
fi

# ── Generate ground truth ──────────────────────────────────────────────
python3 qc/bruteforce_kmer_truth.py \
    --fasta "$FASTA" \
    --k "$K" \
    --out "$TRUTH_JSON" \
    --encoding "$ENCODING" \
    > /dev/null 2>&1

# ── Run extract_barcodes ───────────────────────────────────────────────
echo "Running extract_barcodes to invert..." >&2
./bin/extract_barcodes -k "$K" \
    -i "$PRESENCE_BITARRAY" \
    -o "$ABSENT_BITARRAY" \
    --encoding "$ENCODING" \
    > /dev/null 2>&1

if [ ! -f "$ABSENT_BITARRAY" ]; then
    echo "FAIL: Absent bitarray not produced"
    exit 1
fi

# ── Validate absent bitarray using bitarray_check with inverted labels ─
# We create a special truth JSON where observed <-> absent for checking
# that the absent bitarray has exactly the opposite bits set.
python3 -c "
import json, sys

with open('$TRUTH_JSON') as f:
    t = json.load(f)

# The absent bitarray should have bits set for formerly-absent k-mers
# and bits clear for formerly-present k-mers
print(f'Presence file size: {len(open(\"$PRESENCE_BITARRAY\",\"rb\").read())} bytes')
print(f'Absent file size:   {len(open(\"$ABSENT_BITARRAY\",\"rb\").read())} bytes')

# Read both bitarrays and compare
with open('$PRESENCE_BITARRAY', 'rb') as f:
    pdata = f.read()
with open('$ABSENT_BITARRAY', 'rb') as f:
    adata = f.read()

if len(pdata) != len(adata):
    print(f'FAIL: Size mismatch presence={len(pdata)} absent={len(adata)}')
    sys.exit(1)

# Check bytewise complement (with last-byte mask for padding)
num_kmers = 1 << (2 * $K)
tail_bits = num_kmers & 7
tail_mask = (1 << tail_bits) - 1 if tail_bits else 0xFF

mismatches = 0
for i in range(len(pdata)):
    expected_absent = (~pdata[i]) & 0xFF
    if i == len(pdata) - 1:
        expected_absent &= tail_mask
        actual = adata[i] & tail_mask
    else:
        actual = adata[i]
    if actual != expected_absent:
        mismatches += 1
        if mismatches <= 5:
            print(f'  Byte {i}: presence={pdata[i]:02x} expected_absent={expected_absent:02x} actual={actual:02x}')

if mismatches > 0:
    print(f'FAIL: {mismatches} byte(s) with incorrect inversion')
    sys.exit(1)

# Count bits in presence and absent bitarrays
total_bits = num_kmers
present_count = sum(bin(b).count('1') for b in pdata)
absent_count = sum(bin(b).count('1') for b in adata)

print(f'presence_bit_count={present_count}')
print(f'absent_bit_count={absent_count}')
print(f'total_kmers={total_bits}')
print(f'present + absent = {present_count + absent_count}')

if present_count + absent_count != total_bits:
    print(f'FAIL: present_count ({present_count}) + absent_count ({absent_count}) != total_kmers ({total_bits})')
    sys.exit(1)

print('extract_barcodes correctly inverts the presence bitarray')
print('QC PASS: extract_barcodes inversion')
" 2>&1
