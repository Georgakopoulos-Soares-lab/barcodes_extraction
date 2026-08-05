"""Input discovery and work balancing.

Finds sequence files under a directory and groups them into balanced buckets so
that a multi-node run splits evenly. This is the one piece of Python that touches
the input list, and it is I/O bound (a directory walk) rather than per-base work
-- ``os.scandir`` returns size information from the directory entry itself, so
building a list of 400k genomes costs one pass and no extra ``stat`` calls.
"""

from __future__ import annotations

import heapq
import json
import os
from pathlib import Path

#: Extensions treated as sequence input, with or without a .gz suffix.
SEQ_EXTENSIONS = (
    ".fna", ".fa", ".fasta", ".ffn", ".fas", ".fsa",
    ".fastq", ".fq",
)


def is_sequence_file(name: str) -> bool:
    low = name.lower()
    if low.endswith(".gz"):
        low = low[:-3]
    return low.endswith(SEQ_EXTENSIONS)


def find_inputs(roots: list[str | os.PathLike], recursive: bool = True) -> list[tuple[str, int]]:
    """Return ``(path, size_bytes)`` for every sequence file under *roots*."""
    out: list[tuple[str, int]] = []
    for root in roots:
        p = Path(root)
        if p.is_file():
            out.append((str(p.resolve()), p.stat().st_size))
            continue
        if not p.is_dir():
            raise FileNotFoundError(f"no such file or directory: {p}")
        stack = [str(p)]
        while stack:
            d = stack.pop()
            try:
                with os.scandir(d) as it:
                    for e in it:
                        if e.is_dir(follow_symlinks=False):
                            if recursive:
                                stack.append(e.path)
                        elif e.is_file(follow_symlinks=True) and is_sequence_file(e.name):
                            try:
                                out.append((os.path.abspath(e.path), e.stat().st_size))
                            except OSError:
                                pass
            except PermissionError:
                continue
    return out


def balance(items: list[tuple[str, int]], buckets: int) -> dict[str, list[str]]:
    """Distribute files across *buckets* by size, largest first (LPT greedy).

    Largest-first matters when read sets are mixed with genomes: a single 20 GB
    FASTQ placed last would leave one bucket far heavier than the rest, and one
    thread would still be working long after the others finished.
    """
    if buckets < 1:
        raise ValueError("buckets must be >= 1")
    ordered = sorted(items, key=lambda t: -t[1])
    heap = [(0, i) for i in range(buckets)]
    heapq.heapify(heap)
    out: dict[str, list[str]] = {str(i): [] for i in range(buckets)}
    for path, size in ordered:
        load, bi = heapq.heappop(heap)
        out[str(bi)].append(path)
        heapq.heappush(heap, (load + size, bi))
    return out


def write_scheduler(items: list[tuple[str, int]], buckets: int, out_path: str | os.PathLike) -> dict:
    """Write scheduler JSON and return a small summary dict."""
    groups = balance(items, buckets)
    with open(out_path, "w") as fh:
        json.dump(groups, fh)
    size_of = dict(items)
    bucket_loads = sorted(sum(size_of.get(p, 0) for p in g) for g in groups.values())
    total = sum(sz for _, sz in items)
    return {
        "files": len(items),
        "bytes": total,
        "buckets": buckets,
        "min_bucket_bytes": bucket_loads[0] if bucket_loads else 0,
        "max_bucket_bytes": bucket_loads[-1] if bucket_loads else 0,
    }


def write_list(items: list[tuple[str, int]], out_path: str | os.PathLike) -> int:
    with open(out_path, "w") as fh:
        for path, _ in items:
            fh.write(path + "\n")
    return len(items)
