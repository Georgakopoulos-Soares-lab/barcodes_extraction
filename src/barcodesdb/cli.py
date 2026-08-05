"""Command line interface for barcodesdb.

Each subcommand is a thin wrapper: argument parsing and input discovery happen
here, then control is handed to a compiled C++ program. No sequence data or
bitmap data is ever processed in Python.
"""

from __future__ import annotations

import argparse
import os
import sys
import tempfile
from pathlib import Path

from . import __version__
from . import binaries, scheduler

# --------------------------------------------------------------------------- ui


def _fmt_bytes(n: int) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or unit == "TB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{n} B"
        n /= 1024.0
    return f"{n:.1f} TB"


def _die(msg: str, code: int = 1) -> None:
    print(f"barcodesdb: error: {msg}", file=sys.stderr)
    raise SystemExit(code)


class _Fmt(argparse.RawDescriptionHelpFormatter):
    """Wider help column, so option descriptions stay on one line."""

    def __init__(self, prog):
        super().__init__(prog, max_help_position=34, width=100)


DESCRIPTION = """\
barcodesdb -- find DNA barcodes that are absent from a sequence database.

Point it at a collection of genomes, metagenomes or raw reads. It records every
k-mer that occurs anywhere in that collection, and the k-mers left over -- the
ones that never appear -- are your barcode candidates. Because they occur
nowhere in the database, they cannot be confused with real sequence from it.

Typical session:

  barcodesdb build -k 16,17,18 -i my_genomes/ -o mydb
  barcodesdb stats -d mydb_k18.bitarray
  barcodesdb dump  -d mydb_k18.bitarray --gc-min 40 --gc-max 60 -n 1000 > barcodes.txt
  barcodesdb query -d mydb_k18.bitarray GCTCCCTGTAAGACCCCA

The database is yours: absence is always relative to what you indexed, and
`barcodesdb info` will tell you exactly what a given bitmap covers.
"""

EPILOG = """\
Run `barcodesdb <command> --help` for details and examples on any command.
Docs and issues: https://github.com/Georgakopoulos-Soares-lab/barcodes_extraction
"""


# --------------------------------------------------------------------- commands


def cmd_build(a: argparse.Namespace) -> int:
    args: list[str] = ["-k", a.k, "-o", a.output, "-t", str(a.threads), "--encoding", a.encoding]
    if not a.revcomp:
        args.append("--no-revcomp")
    if a.resume:
        args += ["--resume", a.resume]
    if a.progress_minutes is not None:
        args += ["--progress-minutes", str(a.progress_minutes)]
    if a.part_index is not None or a.part_count is not None:
        if a.part_index is None or a.part_count is None:
            _die("--part-index and --part-count must be given together")
        args += ["--part-index", str(a.part_index), "--part-count", str(a.part_count)]

    if a.scheduler:
        args += ["-j", a.scheduler]
    elif a.list:
        args += ["-l", a.list]
    else:
        found = scheduler.find_inputs(a.input, recursive=not a.no_recursive)
        if not found:
            _die(
                f"no sequence files found under {', '.join(map(str, a.input))}\n"
                f"       looked for: {', '.join(scheduler.SEQ_EXTENSIONS)} (optionally .gz)"
            )
        total = sum(sz for _, sz in found)
        print(
            f"[barcodesdb] found {len(found)} input file(s), {_fmt_bytes(total)}",
            file=sys.stderr,
        )
        # Keep the generated list next to the output so a run is reproducible
        # and so --resume can be re-run against exactly the same input set.
        list_path = a.keep_list or (a.output + ".inputs.txt")
        scheduler.write_list(found, list_path)
        print(f"[barcodesdb] input list written to {list_path}", file=sys.stderr)
        args += ["-l", list_path]

    binaries.exec_replace("bdb-extract", args)
    return 0  # not reached


def cmd_dump(a: argparse.Namespace) -> int:
    args = ["-i", a.database, "-t", str(a.threads), "--encoding", a.encoding]
    if a.k:
        args += ["-k", str(a.k)]
    if a.count:
        args.append("--count")
    elif a.number:
        args += ["-n", str(a.number)]
    if a.gc_min is not None:
        args += ["--gc-min", str(a.gc_min)]
    if a.gc_max is not None:
        args += ["--gc-max", str(a.gc_max)]
    if a.max_homopolymer is not None:
        args += ["--max-homopolymer", str(a.max_homopolymer)]
    if a.min_entropy is not None:
        args += ["--min-entropy", str(a.min_entropy)]
    for s in a.contains or []:
        args += ["--contains", s]
    for s in a.not_contains or []:
        args += ["--not-contains", s]
    if a.one_strand:
        args.append("--one-strand")
    binaries.exec_replace("bdb-dump", args)
    return 0


def cmd_query(a: argparse.Namespace) -> int:
    args = ["-i", a.database, "--encoding", a.encoding]
    if a.k:
        args += ["-k", str(a.k)]
    if a.one_strand:
        args.append("--one-strand")
    if a.quiet:
        args.append("--quiet")
    for f in a.file or []:
        args += ["-f", f]
    args += list(a.sequences or [])
    if not (a.file or a.sequences):
        _die("give at least one sequence, or -f FILE (use -f - to read stdin)")
    return binaries.run("bdb-query", args).returncode


def cmd_stats(a: argparse.Namespace) -> int:
    path = Path(a.database)
    if not path.is_file():
        _die(f"no such bitmap: {path}")
    size = path.stat().st_size
    k = a.k or _infer_k(size)
    if not k:
        _die(f"cannot infer k from a {size}-byte bitmap; pass -k")

    res = binaries.run("bdb-dump", ["-i", str(path), "-k", str(k), "--count",
                                    "-t", str(a.threads), "--encoding", a.encoding],
                       capture=True)
    if res.returncode != 0:
        sys.stderr.write(res.stderr)
        return res.returncode
    absent = int(res.stdout.strip())
    total = 4 ** k
    present = total - absent
    print(f"database    {path}")
    print(f"k           {k}")
    print(f"encoding    {a.encoding}")
    print(f"size        {_fmt_bytes(size)}")
    print(f"k-mer space {total:,}")
    print(f"present     {present:,}  ({100.0 * present / total:.4f}%)")
    print(f"absent      {absent:,}  ({100.0 * absent / total:.4f}%)   <- barcode candidates")
    return 0


def _infer_k(size_bytes: int) -> int | None:
    for k in range(1, 32):
        if ((4 ** k) + 7) // 8 == size_bytes:
            return k
    return None


def cmd_merge(a: argparse.Namespace) -> int:
    if len(a.inputs) < 2:
        _die("give at least two bitmaps to merge")
    k = a.k or _infer_k(Path(a.inputs[0]).stat().st_size)
    if not k:
        _die("cannot infer k from the first bitmap; pass -k")
    args = ["-k", str(k), "-o", a.output, *a.inputs]
    return binaries.run("bdb-merge", args).returncode


def cmd_scheduler(a: argparse.Namespace) -> int:
    found = scheduler.find_inputs(a.input, recursive=not a.no_recursive)
    if not found:
        _die(f"no sequence files found under {', '.join(map(str, a.input))}")
    info = scheduler.write_scheduler(found, a.buckets, a.output)
    print(f"[barcodesdb] {info['files']} files, {_fmt_bytes(info['bytes'])}", file=sys.stderr)
    print(f"[barcodesdb] {info['buckets']} buckets  "
          f"min={_fmt_bytes(info['min_bucket_bytes'])}  "
          f"max={_fmt_bytes(info['max_bucket_bytes'])}", file=sys.stderr)
    print(f"[barcodesdb] wrote {a.output}", file=sys.stderr)
    return 0


def cmd_info(a: argparse.Namespace) -> int:
    print(f"barcodesdb {__version__}")
    print(f"python     {sys.version.split()[0]}")
    print(f"threads    {binaries.default_threads()} usable core(s) detected")
    print("programs:")
    for name, desc in binaries.PROGRAMS.items():
        p = binaries.available()[name]
        mark = str(p) if p else "MISSING"
        print(f"  {name:<14} {mark}")
        print(f"  {'':<14} {desc}")
    if a.database:
        print()
        return cmd_stats(argparse.Namespace(database=a.database, k=None,
                                            threads=binaries.default_threads(),
                                            encoding="gc"))
    return 0


def cmd_selftest(a: argparse.Namespace) -> int:
    """Verify the compiled programs against an independent ground truth."""
    from .selftest import run_selftest

    return run_selftest(verbose=not a.quiet, keep=a.keep)


# ----------------------------------------------------------------------- parser


def build_parser() -> argparse.ArgumentParser:
    nthreads = binaries.default_threads()

    p = argparse.ArgumentParser(
        prog="barcodesdb", description=DESCRIPTION, epilog=EPILOG, formatter_class=_Fmt
    )
    p.add_argument("--version", action="version", version=f"barcodesdb {__version__}")
    sub = p.add_subparsers(dest="command", metavar="<command>")

    def add_threads(sp):
        sp.add_argument("-t", "--threads", type=int, default=nthreads, metavar="N",
                        help=f"worker threads (default: {nthreads}, all cores available here)")

    def add_encoding(sp):
        sp.add_argument("--encoding", choices=("gc", "lex"), default="gc",
                        help="k-mer index encoding; must match across build/query/dump "
                             "(default: gc)")

    # ---------------------------------------------------------------- build
    sp = sub.add_parser(
        "build", help="scan a sequence collection and record which k-mers occur",
        formatter_class=_Fmt,
        description="Build k-mer presence bitmaps from genomes, metagenomes or raw reads.",
        epilog="""\
Accepts FASTA and FASTQ, plain or gzipped, mixed freely in one run.

Several k values are filled in a SINGLE pass over the data, so `-k 16,17,18`
reads the collection once rather than three times. Memory is 4^k bits per k:
k=16 is 512 MB, k=17 is 2 GB, k=18 is 8 GB, and all requested k are held at once.

By default a k-mer marks its reverse complement present too, so a reported
barcode is absent from BOTH strands. Use --no-revcomp for strand-specific work.

Examples:
  # every FASTA/FASTQ under a directory tree
  barcodesdb build -k 18 -i genomes/ -o mydb

  # genomes plus raw metagenomic reads, three k values in one pass
  barcodesdb build -k 16,17,18 -i genomes/ reads/ -o mydb

  # an explicit file list instead of a directory scan
  barcodesdb build -k 18 --list inputs.txt -o mydb

  # split across 4 nodes; each runs one part, then merge the parts
  barcodesdb build -k 18 -j sched.json -o part1 --part-index 0 --part-count 4
  barcodesdb merge -o mydb.bitarray part1.bitarray part2.bitarray ...

  # survive a walltime kill: rerun the identical command to continue
  barcodesdb build -k 18 -j sched.json -o mydb --resume mydb.journal
""")
    sp.add_argument("-i", "--input", nargs="+", metavar="PATH", default=None,
                    help="files or directories to scan (searched recursively)")
    sp.add_argument("-l", "--list", metavar="FILE",
                    help="file with one input path per line, instead of -i")
    sp.add_argument("-j", "--scheduler", metavar="FILE",
                    help="scheduler JSON from `barcodesdb scheduler`, instead of -i")
    sp.add_argument("-k", required=True, metavar="K",
                    help="k-mer length, or a comma-separated list (e.g. 16,17,18)")
    sp.add_argument("-o", "--output", required=True, metavar="PREFIX",
                    help="output prefix; writes PREFIX.bitarray, or PREFIX_k<K>.bitarray per k")
    add_threads(sp)
    add_encoding(sp)
    sp.add_argument("--no-revcomp", dest="revcomp", action="store_false",
                    help="do not mark the reverse complement of each observed k-mer")
    sp.add_argument("--resume", metavar="FILE",
                    help="journal completed work here; rerun to continue after an interruption")
    sp.add_argument("--part-index", type=int, metavar="I", help="this part's index (0-based)")
    sp.add_argument("--part-count", type=int, metavar="N", help="total number of parts")
    sp.add_argument("--progress-minutes", type=int, metavar="M",
                    help="progress report interval (default: 5)")
    sp.add_argument("--no-recursive", action="store_true",
                    help="with -i, do not descend into subdirectories")
    sp.add_argument("--keep-list", metavar="FILE",
                    help="where to write the discovered input list (default: PREFIX.inputs.txt)")
    sp.set_defaults(func=cmd_build, revcomp=True)

    # ----------------------------------------------------------------- dump
    sp = sub.add_parser(
        "dump", help="list the barcodes (absent k-mers) in a database",
        formatter_class=_Fmt,
        description="Emit k-mers that are absent from the database, optionally filtered.",
        epilog="""\
Filters are applied during the scan, in C++, so narrowing the output costs
almost nothing. Under the default `gc` encoding, GC bounds map to contiguous
regions of the index, so a GC-restricted dump skips most of the bitmap outright.

Examples:
  # how many barcodes exist at all
  barcodesdb dump -d mydb_k18.bitarray --count

  # 1000 barcodes with balanced GC, no long homopolymers, decent complexity
  barcodesdb dump -d mydb_k18.bitarray --gc-min 40 --gc-max 60 \\
                  --max-homopolymer 3 --min-entropy 1.8 -n 1000

  # avoid a restriction site, checked on both strands
  barcodesdb dump -d mydb_k18.bitarray --not-contains GAATTC -n 100

  # require a fixed prefix motif
  barcodesdb dump -d mydb_k18.bitarray --contains ACGTAC -n 50
""")
    sp.add_argument("-d", "--database", required=True, metavar="BITMAP",
                    help="bitmap produced by `barcodesdb build`")
    sp.add_argument("-k", type=int, metavar="K", help="k-mer length (default: infer from file size)")
    sp.add_argument("-n", "--number", type=int, metavar="N",
                    help="stop after N barcodes (default: emit all)")
    sp.add_argument("--count", action="store_true",
                    help="print how many barcodes pass the filters, emit none")
    sp.add_argument("--gc-min", type=int, metavar="PCT", help="minimum GC content, percent")
    sp.add_argument("--gc-max", type=int, metavar="PCT", help="maximum GC content, percent")
    sp.add_argument("--max-homopolymer", type=int, metavar="N",
                    help="reject runs longer than N identical bases (e.g. 3)")
    sp.add_argument("--min-entropy", type=float, metavar="BITS",
                    help="reject low-complexity k-mers; Shannon entropy over A/C/G/T, max 2.0")
    sp.add_argument("--contains", action="append", metavar="SEQ",
                    help="require this subsequence (repeatable)")
    sp.add_argument("--not-contains", action="append", metavar="SEQ",
                    help="reject this subsequence, e.g. a restriction site (repeatable)")
    sp.add_argument("--one-strand", action="store_true",
                    help="apply --contains/--not-contains to the forward strand only")
    add_threads(sp)
    add_encoding(sp)
    sp.set_defaults(func=cmd_dump)

    # ---------------------------------------------------------------- query
    sp = sub.add_parser(
        "query", help="check whether given sequences occur in the database",
        formatter_class=_Fmt,
        description="Report each sequence as PRESENT (it occurs) or ABSENT (a valid barcode).",
        epilog="""\
This is the command to verify someone else's barcode against your database, or
to re-check your own candidates after rebuilding.

A sequence counts as PRESENT if it occurs on either strand; the `matched_strand`
column says which. Use --one-strand to disable the reverse-complement check.

Examples:
  barcodesdb query -d mydb_k18.bitarray GCTCCCTGTAAGACCCCA
  barcodesdb query -d mydb_k18.bitarray -f candidates.txt
  barcodesdb dump -d mydb_k18.bitarray -n 100 | barcodesdb query -d other.bitarray -f -
""")
    sp.add_argument("-d", "--database", required=True, metavar="BITMAP",
                    help="bitmap produced by `barcodesdb build`")
    sp.add_argument("sequences", nargs="*", metavar="SEQ", help="sequences to check")
    sp.add_argument("-f", "--file", action="append", metavar="FILE",
                    help="read sequences from FILE, one per line ('-' for stdin, repeatable)")
    sp.add_argument("-k", type=int, metavar="K", help="k-mer length (default: infer from file size)")
    sp.add_argument("--one-strand", action="store_true",
                    help="check the forward strand only")
    sp.add_argument("--quiet", action="store_true", help="print only the verdict column")
    add_encoding(sp)
    sp.set_defaults(func=cmd_query)

    # ---------------------------------------------------------------- stats
    sp = sub.add_parser(
        "stats", help="summarise a database: how many k-mers occur, how many are free",
        formatter_class=_Fmt,
        description="Print present/absent counts for a bitmap.",
        epilog="Example:\n  barcodesdb stats -d mydb_k18.bitarray\n")
    sp.add_argument("-d", "--database", required=True, metavar="BITMAP")
    sp.add_argument("-k", type=int, metavar="K", help="k-mer length (default: infer from file size)")
    add_threads(sp)
    add_encoding(sp)
    sp.set_defaults(func=cmd_stats)

    # ---------------------------------------------------------------- merge
    sp = sub.add_parser(
        "merge", help="combine bitmaps from parallel runs into one",
        formatter_class=_Fmt,
        description="OR several bitmaps together. Use after splitting a build across nodes.",
        epilog="""\
Presence is a monotone OR, so merging partial runs is exact: a k-mer is present
in the result if it was present in any part.

Example:
  barcodesdb merge -o mydb.bitarray part1.bitarray part2.bitarray part3.bitarray
""")
    sp.add_argument("-o", "--output", required=True, metavar="FILE")
    sp.add_argument("inputs", nargs="+", metavar="BITMAP")
    sp.add_argument("-k", type=int, metavar="K", help="k-mer length (default: infer from file size)")
    sp.set_defaults(func=cmd_merge)

    # ------------------------------------------------------------ scheduler
    sp = sub.add_parser(
        "scheduler", help="plan a multi-node build by grouping inputs into balanced buckets",
        formatter_class=_Fmt,
        description="Write a scheduler JSON that splits inputs evenly by total size.",
        epilog="""\
Only needed for multi-node runs; a single-machine build can use -i directly.

Note on read sets: one gzipped FASTQ is one unit of work, because a gzip stream
cannot be decompressed from an arbitrary offset. A very large read file will
therefore occupy one thread for its whole duration. Split such files first
(on 4-line boundaries) if they dominate your input.

Example:
  barcodesdb scheduler -i genomes/ reads/ --buckets 4000 -o sched.json
  barcodesdb build -k 18 -j sched.json -o part1 --part-index 0 --part-count 2
""")
    sp.add_argument("-i", "--input", nargs="+", required=True, metavar="PATH")
    sp.add_argument("-o", "--output", required=True, metavar="FILE")
    sp.add_argument("--buckets", type=int, default=400, metavar="N",
                    help="number of buckets (default: 400)")
    sp.add_argument("--no-recursive", action="store_true")
    sp.set_defaults(func=cmd_scheduler)

    # ----------------------------------------------------------------- info
    sp = sub.add_parser(
        "info", help="show version, detected cores and installed programs",
        formatter_class=_Fmt)
    sp.add_argument("-d", "--database", metavar="BITMAP",
                    help="also summarise this bitmap")
    sp.set_defaults(func=cmd_info)

    # ------------------------------------------------------------- selftest
    sp = sub.add_parser(
        "selftest", help="verify this installation against an independent ground truth",
        formatter_class=_Fmt,
        description="Run the correctness suite. Takes a few seconds and needs no data.",
        epilog="""\
Checks the compiled programs against a Python re-implementation of the k-mer
encoding that shares no code with them, plus round-trip and equivalence tests
(reverse complement, FASTQ vs FASTA, sharded vs unified builds, gz vs plain).

Example:
  barcodesdb selftest
""")
    sp.add_argument("--quiet", action="store_true", help="only print the final summary")
    sp.add_argument("--keep", action="store_true", help="keep the temporary work directory")
    sp.set_defaults(func=cmd_selftest)

    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    a = parser.parse_args(argv)
    if not getattr(a, "command", None):
        parser.print_help()
        return 0
    if a.command == "build" and not (a.input or a.list or a.scheduler):
        _die("give inputs with -i/--input, or -l/--list, or -j/--scheduler")
    try:
        return a.func(a)
    except binaries.BinaryNotFound as e:
        _die(str(e))
    except BrokenPipeError:
        # e.g. `barcodesdb dump ... | head`
        try:
            sys.stdout.close()
        finally:
            os._exit(0)
    except KeyboardInterrupt:
        return 130
    return 0
