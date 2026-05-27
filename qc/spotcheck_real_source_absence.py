#!/usr/bin/env python3
"""Optional real-source spot check: verify absent barcodes are truly absent.

Reads a list of "barcode" k-mers (absent according to the pipeline) and
re-scans the original source FASTA files to confirm they do NOT appear.
This provides an independent validation that the pipeline's absent calls
are correct.

Usage:
    python3 qc/spotcheck_real_source_absence.py \\
        --barcodes-file barcodes.txt \\
        --source-fasta-list sources.txt \\
        --k 18
"""

from __future__ import annotations

import argparse
import sys


def read_fasta_records(path: str):
    """Yield (header, sequence) tuples from a FASTA file (case-insensitive)."""
    header = None
    seq_parts: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n\r')
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(seq_parts).upper()
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line.upper())
        if header is not None:
            yield header, ''.join(seq_parts).upper()


def extract_kmers(seq: str, k: int) -> set[str]:
    """Extract all valid ACGT k-mers from a sequence."""
    kmers: set[str] = set()
    for i in range(len(seq) - k + 1):
        window = seq[i:i + k]
        if all(ch in 'ACGT' for ch in window):
            kmers.add(window)
    return kmers


def main():
    ap = argparse.ArgumentParser(description='Spot-check absent barcodes against source')
    ap.add_argument('--barcodes-file', required=True,
                    help='Path to a text file with one barcode k-mer per line')
    ap.add_argument('--source-fasta-list', required=True,
                    help='Path to a text file with FASTA file paths, one per line')
    ap.add_argument('--k', type=int, required=True,
                    help='k-mer length')
    ap.add_argument('--max-barcodes', type=int, default=100,
                    help='Maximum number of barcodes to check (default: 100)')
    args = ap.parse_args()

    # ── Read source FASTA list ────────────────────────────────────────
    try:
        with open(args.source_fasta_list) as fh:
            fasta_paths = [line.strip() for line in fh if line.strip() and not line.startswith('#')]
    except FileNotFoundError:
        print(f"Source FASTA list not found: {args.source_fasta_list}", file=sys.stderr)
        print("This is an optional QC check. Skipping.", file=sys.stderr)
        return 0

    if not fasta_paths:
        print("No source FASTA files listed. Skipping.", file=sys.stderr)
        return 0

    # ── Read barcodes ─────────────────────────────────────────────────
    try:
        with open(args.barcodes_file) as fh:
            barcodes = [line.strip() for line in fh if line.strip()]
    except FileNotFoundError:
        print(f"Barcodes file not found: {args.barcodes_file}", file=sys.stderr)
        return 1

    barcodes = [b.upper() for b in barcodes if len(b.strip()) == args.k]
    barcodes = barcodes[:args.max_barcodes]

    print(f"Spot-checking {len(barcodes)} barcodes across {len(fasta_paths)} source files...")

    # ── Build set of all k-mers in source ─────────────────────────────
    source_kmers: set[str] = set()
    for fpath in fasta_paths:
        try:
            for hdr, seq in read_fasta_records(fpath):
                source_kmers.update(extract_kmers(seq, args.k))
        except FileNotFoundError:
            print(f"  Warning: source file not found: {fpath}", file=sys.stderr)
            continue

    if not source_kmers:
        print("No source k-mers could be extracted. Check your files.", file=sys.stderr)
        return 1

    # ── Check barcodes against source ─────────────────────────────────
    found = 0
    not_found = 0
    for bc in barcodes:
        if bc in source_kmers:
            found += 1
            print(f"  FOUND in source: {bc}")
        else:
            not_found += 1

    print(f"\nBarcodes sampled: {len(barcodes)}")
    print(f"Found in source (false absent): {found}")
    print(f"Confirmed absent: {not_found}")

    if found > 0:
        print(f"WARNING: {found} supposedly absent barcode(s) were found in source data.")
        print("FAIL")
        return 1
    else:
        print("All sampled barcodes confirmed absent from source data.")
        print("PASS")
        return 0


if __name__ == '__main__':
    raise SystemExit(main())
