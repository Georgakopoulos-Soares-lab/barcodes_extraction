#!/usr/bin/env python3
"""Build a scheduler.json for the barcodes pipeline.

Given a directory containing many genome FASTA files, this script partitions
them into N buckets and writes a JSON mapping:

    "0": ["/abs/path/file1.fna.gz", "/abs/path/file2.fna.gz", ...],
    "1": [...],
    ...

The C++ `barcodes` program can then read this JSON and each Slurm task can take
its share via `--part-index/--part-count` (round-robin by bucket id).

Strategies:
  - size-balanced: LPT (Largest Processing Time first) greedy by file size.
  - round-robin: fast, no file size stat() required.

Example:
  python3 build_scheduler.py \
    --input-dir /path/to/genomes \
    --suffix .fna.gz \
    --buckets 400 \
    --strategy round-robin \
    --output scheduler.json
"""

from __future__ import annotations

import os
import sys
import json
import argparse
import heapq
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import List, Tuple


def iter_files(root: str, suffix: str):
    stack = [root]
    while stack:
        d = stack.pop()
        try:
            with os.scandir(d) as it:
                for entry in it:
                    if entry.is_dir(follow_symlinks=False):
                        stack.append(entry.path)
                    elif entry.is_file(follow_symlinks=False) and entry.name.endswith(suffix):
                        yield entry.path
        except PermissionError:
            continue


def file_size(path: str) -> int:
    try:
        return os.path.getsize(path)
    except OSError:
        return 0


def collect_files(root: str, suffix: str, jobs: int) -> List[Tuple[str, int]]:
    files = list(iter_files(root, suffix))
    if jobs <= 1:
        return [(p, file_size(p)) for p in files]
    out: List[Tuple[str, int]] = []
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        futs = {ex.submit(file_size, p): p for p in files}
        for fut in as_completed(futs):
            p = futs[fut]
            sz = fut.result()
            out.append((p, sz))
    return out


def build_buckets(pairs: List[Tuple[str, int]], buckets: int) -> List[List[str]]:
    pairs.sort(key=lambda x: x[1], reverse=True)
    heap = [(0, i) for i in range(buckets)]
    heapq.heapify(heap)
    assignments: List[List[str]] = [[] for _ in range(buckets)]
    for path, sz in pairs:
        total, idx = heapq.heappop(heap)
        assignments[idx].append(path)
        total += sz
        heapq.heappush(heap, (total, idx))
    return assignments


def write_scheduler(assignments: List[List[str]], output: str):
    data = {str(i): bucket for i, bucket in enumerate(assignments)}
    tmp = output + ".tmp"
    with open(tmp, "w") as f:
        json.dump(data, f, indent=2)
    os.replace(tmp, output)


def parse_args():
    ap = argparse.ArgumentParser(description="Build scheduler.json for barcodes")
    ap.add_argument("--input-dir", required=True, help="Root directory containing genome FASTA files")
    ap.add_argument("--suffix", default=".fna.gz", help="Filename suffix to include (default .fna.gz)")
    ap.add_argument("--buckets", type=int, default=400, help="Number of buckets (default 400)")
    ap.add_argument("--output", default="scheduler.json", help="Output JSON path")
    ap.add_argument(
        "--strategy",
        choices=["size-balanced", "round-robin"],
        default="size-balanced",
        help="Bucket assignment strategy (default size-balanced). round-robin is fastest.",
    )
    ap.add_argument("--jobs", type=int, default=8, help="Threads to stat() file sizes")
    ap.add_argument("--min-size", type=int, default=1, help="Skip files smaller than this (bytes)")
    return ap.parse_args()


def main() -> int:
    args = parse_args()
    root = os.path.abspath(args.input_dir)
    if not os.path.isdir(root):
        print(f"Input directory not found: {root}", file=sys.stderr)
        return 1

    if args.buckets <= 0:
        print("--buckets must be > 0", file=sys.stderr)
        return 2

    suffix = args.suffix
    if not suffix:
        print("--suffix must be non-empty", file=sys.stderr)
        return 2

    if args.strategy == "round-robin":
        if args.min_size > 1:
            print("--min-size filtering requires file sizes; use --strategy size-balanced for that.", file=sys.stderr)
            return 2
        files = list(iter_files(root, suffix))
        if not files:
            print(f"No input files found under {root} with suffix '{suffix}'", file=sys.stderr)
            return 2
        assignments = [[] for _ in range(args.buckets)]
        for i, p in enumerate(files):
            assignments[i % args.buckets].append(p)
    else:
        pairs = collect_files(root, suffix, args.jobs)
        if args.min_size > 1:
            pairs = [p for p in pairs if p[1] >= args.min_size]
        if not pairs:
            print(f"No input files found under {root} with suffix '{suffix}'", file=sys.stderr)
            return 2
        assignments = build_buckets(pairs, args.buckets)

    write_scheduler(assignments, args.output)

    if args.strategy == "size-balanced":
        bucket_sizes = [sum(file_size(p) for p in b) for b in assignments]
        mx = max(bucket_sizes)
        mn = min(bucket_sizes)
        avg = sum(bucket_sizes) / len(bucket_sizes)
        print(f"Strategy: {args.strategy}  Buckets: {len(assignments)} Files: {len(pairs)}")
        print(f"Min bucket bytes: {mn}  Max: {mx}  Avg: {avg:.2f}  Imbalance (max/avg): {mx/avg:.3f}")
    else:
        total = sum(len(b) for b in assignments)
        mn = min(len(b) for b in assignments)
        mx = max(len(b) for b in assignments)
        print(f"Strategy: {args.strategy}  Buckets: {len(assignments)} Files: {total}")
        print(f"Min bucket files: {mn}  Max: {mx}  Avg: {total/len(assignments):.2f}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
