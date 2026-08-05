#!/usr/bin/env python3
"""Brute-force k-mer truth generator for the barcodes extraction pipeline.

Reads FASTA files and exhaustively enumerates all observed and absent k-mers
using the same GC%-first encoding as the production C++ GCEncoder.

For small k (4-6), this produces a complete ground-truth JSON that can be
compared against the production bitarray output.

Usage:
    python3 qc/bruteforce_kmer_truth.py \
        --fasta qc/data/synthetic_simple.fa \
        --k 4 \
        --out qc/tmp/synthetic_simple_truth.json \
        --encoding gc
"""

from __future__ import annotations

import argparse
import json
import sys


# ── GC%-first encoder (matches cpp/extract.cpp GCEncoder exactly) ───────────

class GCEncoder:
    """Reproduce the production GC%-first k-mer encoding.

    K-mers are ordered first by GC count, then lexicographically (A<C<G<T)
    within each GC bucket.  This matches the encoding in cpp/extract.cpp.
    """

    def __init__(self, k: int):
        self.k = k
        # Binomial coefficients C[n][r]
        C = [[0] * (k + 1) for _ in range(k + 1)]
        for n in range(k + 1):
            C[n][0] = C[n][n] = 1
            for r in range(1, n):
                C[n][r] = C[n - 1][r - 1] + C[n - 1][r]
        self.C = C
        # Powers of two: pow2[n] = 2^n
        self.pow2 = [1 << i for i in range(k + 1)]
        # Offsets: offset[g] = sum_{h=0}^{g-1} C[k][h] * 2^k
        twoK = self.pow2[k]
        self.offset = [0] * (k + 1)
        for g in range(1, k + 1):
            self.offset[g] = self.offset[g - 1] + C[k][g - 1] * twoK

    def encode(self, kmer: str) -> int:
        """Return GC%-first index for a k-mer, matching C++ GCEncoder::encode."""
        # Count GC and validate
        gc_count = 0
        for ch in kmer:
            if ch not in 'ACGT':
                raise ValueError(f"Invalid base '{ch}' in k-mer '{kmer}'")
            if ch in 'CG':
                gc_count += 1

        idx = self.offset[gc_count]
        r = gc_count  # remaining GC to place
        k = self.k

        for p, ch in enumerate(kmer):
            R = k - 1 - p  # positions remaining after p

            # A < ch
            if ch > 'A':
                need = r  # A consumes 0 GC
                if 0 <= need <= R:
                    idx += self.C[R][need] * self.pow2[R]
            # C < ch
            if ch > 'C':
                need = r - 1  # C consumes 1 GC
                if 0 <= need <= R:
                    idx += self.C[R][need] * self.pow2[R]
            # G < ch
            if ch > 'G':
                need = r - 1  # G consumes 1 GC
                if 0 <= need <= R:
                    idx += self.C[R][need] * self.pow2[R]
            # (nothing less than T beyond A,C,G, already handled)

            # Consume actual character
            if ch in 'CG':
                r -= 1

        return idx


def base4_encode(kmer: str, k: int) -> int:
    """Simple base-4 lexicographic encoding: A=0, C=1, G=2, T=3."""
    val = 0
    for ch in kmer:
        if ch not in 'ACGT':
            raise ValueError(f"Invalid base '{ch}' in k-mer '{kmer}'")
        val = (val << 2) | {'A': 0, 'C': 1, 'G': 2, 'T': 3}[ch]
    return val


# ── All k-mer generator ──────────────────────────────────────────────────

def all_kmers(k: int):
    """Generate all 4^k DNA k-mers in lexicographic order."""
    bases = ['A', 'C', 'G', 'T']
    if k == 0:
        yield ''
        return
    def _gen(prefix: str, depth: int):
        if depth == k:
            yield prefix
        else:
            for b in bases:
                yield from _gen(prefix + b, depth + 1)
    yield from _gen('', 0)


# ── Main ─────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description='Brute-force k-mer truth generator')
    ap.add_argument('--fasta', required=True, help='Input FASTA file')
    ap.add_argument('--k', type=int, required=True, help='k-mer length')
    ap.add_argument('--out', required=True, help='Output JSON path')
    ap.add_argument('--encoding', choices=['gc', 'lex'], default='gc',
                    help='K-mer encoding scheme (default: gc)')
    args = ap.parse_args()

    k = args.k
    if k > 10:
        print(f"Warning: k={k} may produce very large output. "
              f"Consider k<=6 for exhaustive validation.", file=sys.stderr)

    # ── Read FASTA ───────────────────────────────────────────────────
    observed = set()
    skipped = 0
    current_seq: list[str] = []

    def flush():
        nonlocal skipped
        seq = ''.join(current_seq)
        if len(seq) < k:
            return
        for i in range(len(seq) - k + 1):
            window = seq[i:i + k]
            # Skip windows containing non-ACGT (matching C++ behavior)
            valid = True
            for ch in window:
                if ch not in 'ACGT':
                    valid = False
                    break
            if not valid:
                skipped += 1
                continue
            observed.add(window)

    with open(args.fasta) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                flush()
                current_seq = []
            else:
                # Uppercase (C++ does case-insensitive with toupper)
                current_seq.append(line.upper())
        flush()

    # ── Select encoder ────────────────────────────────────────────────
    if args.encoding == 'lex':
        encode = lambda km: base4_encode(km, k)
    else:
        enc = GCEncoder(k)
        encode = enc.encode

    # ── Enumerate all possible and classify ───────────────────────────
    all_kmers_set = set()
    for km in all_kmers(k):
        all_kmers_set.add(km)

    absent = all_kmers_set - observed

    # ── Build sorted lists with indices ───────────────────────────────
    observed_list = sorted(observed, key=encode)
    absent_list = sorted(absent, key=encode)

    # ── Write truth JSON ──────────────────────────────────────────────
    truth = {
        'fasta': args.fasta,
        'k': k,
        'encoding': args.encoding,
        'total_possible': 4 ** k,
        'observed_unique': len(observed),
        'absent_unique': len(absent),
        'observed_kmers': observed_list,
        'absent_kmers': absent_list,
        'skipped_windows_due_to_non_acgt': skipped,
    }
    with open(args.out, 'w') as fh:
        json.dump(truth, fh, indent=2)

    print(f"Truth JSON written to {args.out}")
    print(f"  observed={len(observed)} absent={len(absent)} "
          f"skipped={skipped} k={k}")
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
