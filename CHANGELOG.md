# Changelog

## 1.0.0

First release as an installable package (`pip install barcodesdb`) with a
unified `barcodesdb` command line interface.

### New

- **Reverse complement handled in-line.** Observing a k-mer now marks its reverse
  complement present in the same pass, so a reported barcode is absent from both
  strands. Previously this required a separate post-processing pass over the
  finished bitmap. Verified bit-for-bit identical to that older two-step result.
- **FASTQ support.** Raw reads can now be indexed alongside assemblies. The
  previous version understood only FASTA, so feeding it a FASTQ file would have
  silently indexed the quality-score line as sequence. Reads are also scanned
  individually, so a k-mer can never span two reads.
- **Several k values in one pass.** `-k 16,17,18` reads the collection once
  instead of once per k.
- **Resumable builds.** `--resume` journals completed work; rerunning the same
  command after an interruption continues rather than starting over, keeping the
  existing bitmap bits instead of zeroing them.
- **`dump`** — list absent k-mers with GC, homopolymer, entropy and subsequence
  filters applied inside the C++ scan. Under the default encoding, GC bounds map
  to contiguous index ranges, so filtered dumps skip most of the bitmap.
- **`query`** — check whether given sequences occur in a database, on either
  strand, in one process.
- **`stats`**, **`scheduler`**, **`info`**, **`selftest`** subcommands.
- **`barcodesdb selftest`** — 28 checks against an independent Python
  re-implementation of the encoding, runnable in seconds with no data.

### Changed

- Thread count now defaults to the process CPU affinity mask rather than the
  machine's core count, so it is correct inside a Slurm allocation, cgroup or
  container instead of oversubscribing by a large factor.
- The C++ runtime is statically linked where the toolchain supports it. Without
  this the binaries picked up the build host's libstdc++ and failed with a
  GLIBCXX version error when used from a different environment on the same
  machine.
- Scheduler bucketing places the largest inputs first, so one very large read set
  cannot leave a single bucket far heavier than the rest.
- The `--encoding gc|lex` choice is preserved and now applies to `dump` and
  `query` as well as `build`.
