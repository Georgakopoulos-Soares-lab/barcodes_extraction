#!/bin/bash
# QC test for merge_bitarrays.cpp.
#
# Validates that merging partial bitarrays via bytewise OR produces an
# identical result to building a single bitarray from the combined input.
set -euo pipefail

QC_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$QC_DIR/.." && pwd)"

cd "$REPO_DIR"

echo "=== Merge bitarrays QC ===" >&2

K="${1:-4}"
ENCODING="${2:-gc}"
mkdir -p qc/tmp

# ── Create two separate FASTA files ────────────────────────────────────
PART1_FASTA="qc/tmp/merge_part1.fa"
PART2_FASTA="qc/tmp/merge_part2.fa"
COMBINED_FASTA="qc/tmp/merge_combined.fa"

cat > "$PART1_FASTA" << 'EOF'
>part1
ACGTACGT
EOF

cat > "$PART2_FASTA" << 'EOF'
>part2
TTTTGGGG
EOF

cat > "$COMBINED_FASTA" << 'EOF'
>part1
ACGTACGT
>part2
TTTTGGGG
EOF

PART1_BITARRAY="qc/tmp/merge_part1.bitarray"
PART2_BITARRAY="qc/tmp/merge_part2.bitarray"
COMBINED_BITARRAY="qc/tmp/merge_combined.bitarray"
MERGED_BITARRAY="qc/tmp/merge_merged.bitarray"

# ── Build individual bitarrays ─────────────────────────────────────────
echo "Building individual bitarrays..." >&2

echo "$PART1_FASTA" > "qc/tmp/merge_part1_list.txt"
./bin/bdb-extract -k "$K" \
    -l "qc/tmp/merge_part1_list.txt" \
    -o "qc/tmp/merge_part1" \
    -t 1 \
    --encoding "$ENCODING" \
    > /dev/null 2>&1

echo "$PART2_FASTA" > "qc/tmp/merge_part2_list.txt"
./bin/bdb-extract -k "$K" \
    -l "qc/tmp/merge_part2_list.txt" \
    -o "qc/tmp/merge_part2" \
    -t 1 \
    --encoding "$ENCODING" \
    > /dev/null 2>&1

# ── Build combined bitarray directly ───────────────────────────────────
echo "Building combined bitarray directly..." >&2

echo "$COMBINED_FASTA" > "qc/tmp/merge_combined_list.txt"
./bin/bdb-extract -k "$K" \
    -l "qc/tmp/merge_combined_list.txt" \
    -o "qc/tmp/merge_combined" \
    -t 1 \
    --encoding "$ENCODING" \
    > /dev/null 2>&1

# ── Merge the partial bitarrays ────────────────────────────────────────
echo "Merging partial bitarrays..." >&2

./bin/bdb-merge -k "$K" \
    -o "$MERGED_BITARRAY" \
    "$PART1_BITARRAY" \
    "$PART2_BITARRAY" \
    > /dev/null 2>&1

# ── Byte-for-byte comparison ───────────────────────────────────────────
echo "Comparing merged vs direct combined bitarray..." >&2

if [ ! -f "$MERGED_BITARRAY" ] || [ ! -f "$COMBINED_BITARRAY" ]; then
    echo "FAIL: Missing bitarray output"
    exit 1
fi

SIZE_MERGED=$(stat -c%s "$MERGED_BITARRAY" 2>/dev/null || stat -f%z "$MERGED_BITARRAY" 2>/dev/null)
SIZE_COMBINED=$(stat -c%s "$COMBINED_BITARRAY" 2>/dev/null || stat -f%z "$COMBINED_BITARRAY" 2>/dev/null)

if [ "$SIZE_MERGED" -ne "$SIZE_COMBINED" ]; then
    echo "FAIL: Size mismatch merged=$SIZE_MERGED combined=$SIZE_COMBINED"
    exit 1
fi

if cmp -s "$MERGED_BITARRAY" "$COMBINED_BITARRAY"; then
    echo "QC PASS: merge_bitarrays — merged output matches direct combined bitarray"
    exit 0
else
    echo "FAIL: merge_bitarrays — merged output differs from direct combined bitarray"
    echo "  Merged:  $(xxd "$MERGED_BITARRAY" | head -5)"
    echo "  Direct:  $(xxd "$COMBINED_BITARRAY" | head -5)"
    exit 1
fi
