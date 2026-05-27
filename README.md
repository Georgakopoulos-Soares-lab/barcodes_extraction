# Barcodes pipeline (replication directory)

This directory contains a minimal, self-contained pipeline for computing a DNA k-mer **presence bitarray** from a large genome FASTA collection, and merging partial results produced across multiple Slurm tasks.

The core idea is to represent all possible DNA k-mers as a dense bitarray of size $4^k$ bits. While scanning input sequences, we set the bit for every observed k-mer (A/C/G/T only). The complement (bits that remain 0) represents k-mers **not observed** in the dataset.

## Files

- Makefile
  - Build entrypoint. Run `make` first to compile the core binaries into `bin/`.
  - Automatically downloads the [nlohmann/json](https://github.com/nlohmann/json) single-header dependency if missing (via `curl` or `wget`).
  - Additional targets: `make deps` (download deps only), `make optional` (includes `extract_barcodes`), `make clean` (remove artifacts), `make clean-deps` (remove downloaded headers), `make distclean` (remove everything).
  - Option: `make ZLIB=0` to build without `.gz` support.

- build_scheduler.py
  - Recursively scans an input directory and produces `scheduler.json`: a JSON object mapping bucket ids to lists of genome file paths.
  - This is used for load balancing and for splitting work across Slurm tasks via `--part-index/--part-count`.

- barcodes.cpp
  - Multi-threaded scanner supporting two k-mer encoding schemes (selectable via `--encoding gc|lex`):
    - **`gc` (default)** — GC%-first ordering with lexicographic tie-break (A<C<G<T) within each GC bucket.
    - **`lex`** — Simple base-4 lexicographic order: 0=AAA...A, 1=AAA...C, ..., 4^k-1=TTT...T.
  - Reads either `-j scheduler.json` (recommended for Slurm runs) or `-l genomes.txt` (newline-delimited file paths).
  - Produces `<output_prefix>.bitarray` (mmap-backed) and prints simple stats.
  - Valid bases are **A/C/G/T** (case-insensitive). Any k-mer window containing a non-ACGT character is skipped.
  - Supports `.gz` inputs when compiled/linked with zlib (`-lz`).

- merge_bitarrays.cpp
  - Merges any number of `.bitarray` files with a bytewise OR using mmap + threads.

- extract_barcodes.cpp
  - OPTIONAL utility.
  - Validates a bitarray file is the correct size for a given `k`, and can invert a **presence** bitarray (bit=1 observed) into an **absent** bitarray (bit=1 NOT observed).
  - Encoding-agnostic; accepts `--encoding gc|lex` for provenance tracking in output.

- run_pipeline_slurm.sh
  - Orchestration script intended to be run inside a Slurm allocation.
  - Steps: compile → `srun` parts → merge.
  - Assumes you already created `scheduler.json` with `build_scheduler.py`.

## Recommended order

1) Build the binaries

From the repository root (or from this directory):

- `make`

This will automatically download the [nlohmann/json](https://github.com/nlohmann/json) header (if missing) and compile the core pipeline binaries:
- `bin/barcodes`
- `bin/merge_bitarrays`

To also build the optional `extract_barcodes`:
- `make optional`

2) Create a scheduler.json

Given a directory containing your genome FASTA files:

- `python3 build_scheduler.py --input-dir /path/to/genomes --suffix .fna.gz --buckets 400 --strategy round-robin --output /path/to/scheduler.json`

3) Run the orchestration on Slurm (produces the presence array)

Submit a job that requests the nodes/cores you want, and pass `--scheduler-json` and `--output-dir`:

- `sbatch -A <project> -p <partition> -N 2 -n 2 --ntasks-per-node=1 --cpus-per-task=<cores_per_node> -t 48:00:00 \
    ./run_pipeline_slurm.sh --k 18 --scheduler-json /path/to/scheduler.json --output-dir /scratch/$USER/barcodes_k18 --parts 2 --threads <cores_per_node>`

Expected outputs in `--output-dir`:
- `bitarray_part1_k18.bitarray`, `bitarray_part2_k18.bitarray`, ...
- `merged_k18.bitarray` (presence bitarray)

### How nodes/cores are used

- Multi-node splitting is done by scheduler bucket id.
  - The scheduler JSON keys are integer bucket ids (`"0"`, `"1"`, ...).
  - Each Slurm task receives a disjoint subset of buckets using round-robin: bucket `id` is processed by task `id % PARTS`.

- One output array per Slurm task.
  - `run_pipeline_slurm.sh` launches `PARTS` tasks via `srun`.
  - Each task writes one file: `bitarray_part<LABEL>_k<K>.bitarray`.
  - If you request 2 nodes and use `--ntasks-per-node=1` with `--parts 2` (or leave default), you will get 2 part arrays.

- CPU usage is per task, via threads.
  - `--threads` controls the size of a thread pool inside each task.
  - Threads dynamically pull scheduler buckets/files from a shared queue (it is not “one CPU core per key”).
  - Usual practice: set `--threads` equal to `--cpus-per-task`.

## Optional: build/use extract_barcodes

Build it:
- `make optional`

Invert a merged presence bitarray into an absent-kmer bitarray:
- `./bin/extract_barcodes -k 18 -i /scratch/$USER/barcodes_k18/merged_k18.bitarray -o /scratch/$USER/barcodes_k18/barcodes_k18.bitarray --encoding gc`

## K-mer encoding

The scanner supports two encoding schemes, selectable via `--encoding gc|lex`:

| Mode | Encoder | Ordering | Precomputation |
|------|---------|----------|----------------|
| `gc` (default) | `GCEncoder` | GC%-first, then A<C<G<T | Binomial coefficients (O(k²)) |
| `lex` | `LexEncoder` | Pure base-4 lexicographic: 0=AAA...A, 1=AAA...C, ..., 4ᵏ‑1=TTT...T | None (O(k) per k-mer) |

Both produce a bitarray of the same size (`4ᵏ/8` bytes). Bitarrays produced with different encodings are **not interchangeable** — use the same encoding throughout the pipeline.

## Build options

If your environment does not have zlib available and you do not need `.gz` support:

- `make ZLIB=0`

To use a specific version of the nlohmann/json dependency:

- `make JSON_VERSION=v3.11.2`

Other Makefile targets:

| Target | Description |
|--------|-------------|
| `make` | Download deps + build core binaries (`barcodes`, `merge_bitarrays`) |
| `make optional` | Also build `extract_barcodes` |
| `make deps` | Download dependencies only (no build) |
| `make clean` | Remove build artifacts (keep downloaded headers) |
| `make clean-deps` | Remove downloaded headers only |
| `make distclean` | Remove everything (artifacts + headers) |

## Build (manual g++)

From this directory:

```bash
# Download nlohmann/json.hpp first if needed, then compile:
curl -fsSL https://github.com/nlohmann/json/releases/download/v3.11.3/json.hpp \
  -o ../include/nlohmann/json.hpp
mkdir -p ../include/nlohmann

g++ -O3 -march=native -DNDEBUG -std=c++17 -pthread -I../include \
  -o bin/barcodes barcodes.cpp -lz

g++ -O3 -march=native -DNDEBUG -std=c++17 -pthread \
  -o bin/merge_bitarrays merge_bitarrays.cpp

g++ -O3 -march=native -DNDEBUG -std=c++17 -pthread \
  -o bin/extract_barcodes extract_barcodes.cpp
```

Notes:
- `-lz` is required if you want to read `.gz` inputs.
- If you use `make`, the nlohmann/json dependency is downloaded automatically.

## Run (Slurm)
This repo includes [run_pipeline_slurm.sh](run_pipeline_slurm.sh) to run the pipeline on Slurm.

## Implementation QC

A QC suite is provided in `qc/` to validate the correctness of the extraction pipeline using synthetic ground-truth data.

### Synthetic ground-truth validation

Three FASTA files with known k-mer content (`qc/data/synthetic_simple.fa`, `synthetic_homopolymer.fa`, `synthetic_multirecord.fa`) are processed through the production pipeline. A brute-force Python validator (`qc/bruteforce_kmer_truth.py`) independently enumerates all observed and absent k-mers for small k using the same GC%-first encoding. The bitarray checker (`qc/bitarray_check.py`) compares every bit in the production output against the ground truth.

Run:
```bash
bash qc/run_extraction_qc.sh            # k=4, encoding=gc (default)
bash qc/run_extraction_qc.sh 5 lex      # k=5, encoding=lex (optional)
```

### Merge validation

`qc/test_merge_bitarrays.sh` builds separate bitarrays from two FASTA records, merges them with `bin/merge_bitarrays`, and compares byte-for-byte against a single bitarray built from the combined sequence.

Run:
```bash
bash qc/test_merge_bitarrays.sh
```

### Absent-bitarray inversion validation

`qc/test_extract_barcodes_inversion.sh` builds a presence bitarray, inverts it with `bin/extract_barcodes`, and confirms that every bit is correctly flipped and that `present + absent = 4^k`.

Run:
```bash
make optional
bash qc/test_extract_barcodes_inversion.sh
```

### Optional real-source spot check

`qc/spotcheck_real_source_absence.py` independently re-scans original source FASTA files to confirm that sampled barcodes are truly absent.

Run:
```bash
python3 qc/spotcheck_real_source_absence.py \
    --barcodes-file <barcodes.txt> \
    --source-fasta-list <sources.txt> \
    --k <k>
```

## Tips

- Memory: bitarray size is $4^k$ bits = $4^k/8$ bytes.
  - Example: $k=18$ → $4^{18}$ bits = $2^{36}$ bits = 8 GiB.
- Performance: choose `--strategy size-balanced` for better load balance if file sizes vary widely (requires `stat()` calls).
- Splitting: keep `--parts` equal to the number of tasks launched by `srun` (usually equals your total nodes when `--ntasks-per-node=1`).
- Encoding: use `--encoding gc` (default) or `--encoding lex` with both `barcodes` and `extract_barcodes`. Bitarrays from different encodings are **not interchangeable**.
- `LexEncoder` is slightly faster than `GCEncoder` (no binomial lookups), but both are O(k) per k-mer.
