"""Correctness suite for an installed barcodesdb.

Every check compares the compiled programs against an independent Python
re-implementation of the k-mer encoding, or against the tool configured a
different way. The Python reference here shares no code with the C++ side, so a
mistake in the encoding cannot cancel itself out.

Runs in a few seconds at small k, needs no downloads, and exercises the same
code paths used at k=18 on hundreds of thousands of genomes -- the encoding is
purely combinatorial and parameterised only by k, with no data-dependent
branches, so correctness proven exhaustively at small k carries over.
"""

from __future__ import annotations

import gzip
import os
import random
import shutil
import subprocess
import sys
import tempfile
from math import comb

from . import binaries

COMP = str.maketrans("ACGTacgt", "TGCATGCA")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


class GCRef:
    """Independent reference for the `gc` encoding (GC count, then A<C<G<T)."""

    def __init__(self, k: int):
        self.k = k
        self.offset = [0] * (k + 1)
        for g in range(1, k + 1):
            self.offset[g] = self.offset[g - 1] + comb(k, g - 1) * (2 ** k)

    def encode(self, s: str):
        k = self.k
        s = s.upper()
        if len(s) != k or any(c not in "ACGT" for c in s):
            return None
        gc = sum(1 for c in s if c in "CG")
        idx = self.offset[gc]
        r = gc
        for p, c in enumerate(s):
            R = k - 1 - p
            for cand in "ACG":
                if cand < c:
                    need = r if cand == "A" else r - 1
                    if 0 <= need <= R:
                        idx += comb(R, need) * (2 ** R)
            if c in "CG":
                r -= 1
        return idx


class LexRef:
    """Independent reference for the `lex` encoding (base-4, A=0..T=3)."""

    def __init__(self, k: int):
        self.k = k

    def encode(self, s: str):
        s = s.upper()
        if len(s) != self.k or any(c not in "ACGT" for c in s):
            return None
        v = 0
        for c in s:
            v = (v << 2) | "ACGT".index(c)
        return v


def brute(seqs, k, rc, ref):
    out = set()
    e = ref(k)
    for s in seqs:
        for i in range(len(s) - k + 1):
            w = s[i:i + k]
            idx = e.encode(w)
            if idx is None:
                continue
            out.add(idx)
            if rc:
                out.add(e.encode(revcomp(w)))
    return out


def read_bitmap(path, k):
    want = (4 ** k + 7) // 8
    with open(path, "rb") as fh:
        data = fh.read()
    assert len(data) == want, f"{path}: {len(data)} bytes, expected {want}"
    return data


def set_bits(data):
    out = set()
    for bi, b in enumerate(data):
        if b:
            for j in range(8):
                if b >> j & 1:
                    out.add(bi * 8 + j)
    return out


class _Runner:
    def __init__(self, wd):
        self.wd = wd
        self.n = 0

    def fasta(self, name, records, gz=False, wrap=0):
        p = os.path.join(self.wd, name)
        op = gzip.open if gz else open
        with op(p, "wt") as fh:
            for h, s in records:
                fh.write(f">{h}\n")
                if wrap:
                    for i in range(0, len(s), wrap):
                        fh.write(s[i:i + wrap] + "\n")
                else:
                    fh.write(s + "\n")
        return p

    def fastq(self, name, records, gz=False):
        p = os.path.join(self.wd, name)
        op = gzip.open if gz else open
        with op(p, "wt") as fh:
            for h, s, q in records:
                fh.write(f"@{h}\n{s}\n+\n{q}\n")
        return p

    def build(self, inputs, k, rc=True, encoding="gc", extra=None, tag=None):
        self.n += 1
        tag = tag or f"r{self.n}"
        lst = os.path.join(self.wd, f"{tag}.list")
        with open(lst, "w") as fh:
            fh.write("\n".join(inputs) + "\n")
        pref = os.path.join(self.wd, tag)
        args = ["-k", str(k), "-l", lst, "-o", pref, "-t", "4",
                "--encoding", encoding, "--progress-minutes", "0"]
        if not rc:
            args.append("--no-revcomp")
        if extra:
            args += extra
        r = subprocess.run([str(binaries.binary_path("bdb-extract")), *args],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"bdb-extract failed ({r.returncode}):\n{r.stderr}")
        return pref


def run_selftest(verbose: bool = True, keep: bool = False) -> int:
    results: list[tuple[str, bool, str]] = []

    def check(name, cond, detail=""):
        ok = bool(cond)
        results.append((name, ok, detail))
        if verbose:
            line = f"  {'PASS' if ok else 'FAIL'}  {name}"
            if not ok and detail:
                line += f"   {detail}"
            print(line)
        return ok

    wd = tempfile.mkdtemp(prefix="barcodesdb_selftest_")
    if verbose:
        print(f"workdir: {wd}\n")
    R = _Runner(wd)
    rng = random.Random(20260805)

    def rseq(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    try:
        # -------------------------------------------------- exhaustive truth
        if verbose:
            print("encoding: exhaustive ground truth at small k")
        seqs = [rseq(400), rseq(150), "ACGTACGTACGTAAAACCCCGGGGTTTT", rseq(60)]
        fa = R.fasta("t1.fa", [(f"s{i}", s) for i, s in enumerate(seqs)])
        for enc, ref in (("gc", GCRef), ("lex", LexRef)):
            for k in (4, 6):
                for rc in (False, True):
                    pref = R.build([fa], k, rc=rc, encoding=enc, tag=f"t1_{enc}_{k}_{int(rc)}")
                    got = set_bits(read_bitmap(pref + ".bitarray", k))
                    want = brute(seqs, k, rc, ref)
                    check(f"encoding={enc} k={k} revcomp={rc}: all {4**k} bits match reference",
                          got == want,
                          f"missing={len(want - got)} extra={len(got - want)}")

        # -------------------------------------------------------- multi-k
        if verbose:
            print("multi-k: one pass equals separate passes")
        seqs2 = [rseq(4000), rseq(2500)]
        fa2 = R.fasta("t2.fa", [(f"c{i}", s) for i, s in enumerate(seqs2)])
        klist = [8, 9, 10]
        multi = R.build([fa2], ",".join(map(str, klist)), tag="t2_multi")
        for k in klist:
            single = R.build([fa2], k, tag=f"t2_single{k}")
            check(f"k={k}: multi-k pass identical to single-k pass",
                  read_bitmap(f"{multi}_k{k}.bitarray", k) == read_bitmap(single + ".bitarray", k))

        # ---------------------------------------------------------- FASTQ
        if verbose:
            print("FASTQ: quality lines excluded, reads not concatenated")
        k = 8
        reads = ["ACACACACACACACACAC", "CCAACCAACCAACCAACC", "AACCAACCAACCAACCAA"]
        quals = ["GGTTGGTTGGTTGGTTGG", "TTGGTTGGTTGGTTGGTT", "GTGTGTGTGTGTGTGTGT"]
        fq = R.fastq("t4.fq", [(f"r{i}", s, q) for i, (s, q) in enumerate(zip(reads, quals))])
        pref = R.build([fq], k, rc=False, tag="t4_fq")
        got = set_bits(read_bitmap(pref + ".bitarray", k))
        check("FASTQ bitmap contains exactly the read k-mers",
              got == brute(reads, k, False, GCRef))
        check("no k-mer from a quality line leaked in",
              not (got & brute(quals, k, False, GCRef)))
        junction = reads[0][-4:] + reads[1][:4]
        check("no chimeric k-mer spanning two reads",
              GCRef(k).encode(junction) not in got)
        fa4 = R.fasta("t4.fa", [(f"r{i}", s) for i, s in enumerate(reads)])
        check("FASTQ result identical to the same sequences as FASTA",
              read_bitmap(pref + ".bitarray", k)
              == read_bitmap(R.build([fa4], k, rc=False, tag="t4_fa") + ".bitarray", k))
        fqgz = R.fastq("t4gz.fq.gz",
                       [(f"r{i}", s, q) for i, (s, q) in enumerate(zip(reads, quals))], gz=True)
        check("gzipped FASTQ identical to plain FASTQ",
              read_bitmap(pref + ".bitarray", k)
              == read_bitmap(R.build([fqgz], k, rc=False, tag="t4_gz") + ".bitarray", k))

        # ------------------------------------------------- shard and merge
        if verbose:
            print("parallelism: sharded build merges back to the unified result")
        k = 9
        files = [R.fasta(f"t5_{i}.fa", [(f"g{i}", rseq(2000))]) for i in range(6)]
        uni = R.build(files, k, tag="t5_uni")
        parts = []
        for pi in range(3):
            p = R.build(files, k, extra=["--part-index", str(pi), "--part-count", "3"],
                        tag=f"t5_p{pi}")
            parts.append(p + ".bitarray")
        merged = os.path.join(wd, "t5_merged.bitarray")
        r = subprocess.run([str(binaries.binary_path("bdb-merge")),
                            "-k", str(k), "-o", merged, *parts],
                           capture_output=True, text=True)
        check("merge of 3 shards equals the unified build",
              r.returncode == 0 and read_bitmap(merged, k) == read_bitmap(uni + ".bitarray", k),
              r.stderr.strip()[:150])

        # ------------------------------------------------------- resume
        if verbose:
            print("resume: interrupted build continues correctly")
        journal = os.path.join(wd, "t6.journal")
        with open(journal, "w") as fh:
            fh.write("0\n1\n2\n")
        first3 = R.build(files[:3], k, tag="t6_first3")
        resumed = os.path.join(wd, "t6_resumed")
        shutil.copy(first3 + ".bitarray", resumed + ".bitarray")
        lst = os.path.join(wd, "t6.list")
        with open(lst, "w") as fh:
            fh.write("\n".join(files) + "\n")
        r = subprocess.run([str(binaries.binary_path("bdb-extract")),
                            "-k", str(k), "-l", lst, "-o", resumed, "-t", "2",
                            "--resume", journal, "--progress-minutes", "0"],
                           capture_output=True, text=True)
        check("resumed build equals the uninterrupted build",
              r.returncode == 0
              and read_bitmap(resumed + ".bitarray", k) == read_bitmap(uni + ".bitarray", k),
              r.stderr.strip()[:150])

        # ------------------------------------------------ input robustness
        if verbose:
            print("input handling: gz, lowercase, wrapping, ambiguity codes")
        k = 6
        base = rseq(300)
        flat = R.build([R.fasta("t7_flat.fa", [("w", base)])], k, tag="t7_flat")
        check("hard-wrapped FASTA equals unwrapped",
              read_bitmap(R.build([R.fasta("t7_wrap.fa", [("w", base)], wrap=37)], k,
                                  tag="t7_wrap") + ".bitarray", k)
              == read_bitmap(flat + ".bitarray", k))
        check("lowercase input equals uppercase",
              read_bitmap(R.build([R.fasta("t7_lc.fa", [("l", base.lower())])], k,
                                  tag="t7_lc") + ".bitarray", k)
              == read_bitmap(flat + ".bitarray", k))
        check("gzipped FASTA equals plain",
              read_bitmap(R.build([R.fasta("t7.fa.gz", [("w", base)], gz=True)], k,
                                  tag="t7_gz") + ".bitarray", k)
              == read_bitmap(flat + ".bitarray", k))
        withN = base[:100] + "NNN" + base[100:]
        check("windows containing N are skipped, the rest kept",
              set_bits(read_bitmap(R.build([R.fasta("t7_n.fa", [("n", withN)])], k,
                                           tag="t7_n") + ".bitarray", k))
              == brute([withN], k, True, GCRef))

        # ------------------------------------------- long-record boundary
        if verbose:
            print("streaming: k-mers spanning the internal flush boundary")
        k = 18
        markers = ["GTTCAGACCTGATTACGG", "CCATGGATCAGTTCAAGT", "TTGACCAGGATCCATTAC"]
        body = ("A" * 5_000_000 + markers[0] + "A" * 900_000
                + markers[1] + "A" * 300_000 + markers[2] + "A" * 50_000)
        big = R.fasta("t8.fa", [("big", body)], wrap=70)
        pref8 = R.build([big], k, tag="t8")
        data = read_bitmap(pref8 + ".bitarray", k)
        e18 = GCRef(k)

        def bit(i):
            return (data[i >> 3] >> (i & 7)) & 1

        ok = all(bit(e18.encode(p)) for m in markers for p in (m, revcomp(m)))
        check("markers straddling a 5 MB flush recorded on both strands", ok)
        check("an unrelated k-mer stays absent", not bit(e18.encode("GGGGCCCCGGGGCCCCGG")))

        # ----------------------------------------------- dump / query loop
        if verbose:
            print("end-to-end: dump emits real barcodes, query agrees")
        k = 8
        small = R.fasta("t9.fa", [("s", rseq(600))])
        db = R.build([small], k, tag="t9") + ".bitarray"
        d = subprocess.run([str(binaries.binary_path("bdb-dump")),
                            "-i", db, "-k", str(k), "-n", "20", "-t", "2"],
                           capture_output=True, text=True)
        dumped = [x for x in d.stdout.split() if x]
        check("dump emits barcodes", d.returncode == 0 and len(dumped) == 20,
              d.stderr.strip()[:150])
        present_bits = set_bits(read_bitmap(db, k))
        ref8 = GCRef(k)
        check("every dumped barcode is genuinely absent from the bitmap",
              all(ref8.encode(s) not in present_bits for s in dumped))
        q = subprocess.run([str(binaries.binary_path("bdb-query")),
                            "-i", db, "-k", str(k), "--quiet", *dumped],
                           capture_output=True, text=True)
        verdicts = [x for x in q.stdout.split() if x]
        check("query reports every dumped barcode as ABSENT",
              q.returncode == 0 and verdicts == ["ABSENT"] * len(dumped),
              f"got {verdicts[:5]}")
        cnt = subprocess.run([str(binaries.binary_path("bdb-dump")),
                              "-i", db, "-k", str(k), "--count", "-t", "2"],
                             capture_output=True, text=True)
        expected_absent = 4 ** k - len(present_bits)
        check("dump --count matches the bitmap's zero-bit count",
              cnt.returncode == 0 and int(cnt.stdout.strip()) == expected_absent,
              f"got {cnt.stdout.strip()!r}, expected {expected_absent}")

    finally:
        if keep:
            print(f"\nworkdir kept: {wd}")
        else:
            shutil.rmtree(wd, ignore_errors=True)

    npass = sum(1 for _, ok, _ in results if ok)
    failed = [n for n, ok, _ in results if not ok]
    print(f"\n{'=' * 62}")
    print(f"{npass}/{len(results)} checks passed")
    if failed:
        print("FAILED:")
        for n in failed:
            print(f"  - {n}")
        return 1
    print("This installation reproduces the reference encoding exactly.")
    return 0
