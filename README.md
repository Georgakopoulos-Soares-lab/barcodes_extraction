# Barcodes pipeline (replication directory)

This directory contains a minimal, self-contained pipeline for computing a DNA k-mer **presence bitarray** from a large genome FASTA collection, and merging partial results produced across multiple Slurm tasks.

The core idea is to represent all possible DNA k-mers as a dense bitarray of size $4^k$ bits. While scanning input sequences, we set the bit for every observed k-mer (A/C/G/T only). The complement (bits that remain 0) represents k-mers **not observed** in the dataset.

## Files

- Makefile
  - Build entrypoint. Run `make` first to compile the core binaries into `barcodes/bin/`.

- build_scheduler.py
  - Recursively scans an input directory and produces `scheduler.json`: a JSON object mapping bucket ids to lists of genome file paths.
  - This is used for load balancing and for splitting work across Slurm tasks via `--part-index/--part-count`.

- barcodes.cpp
  - Multi-threaded scanner that reads either:
    - `-j scheduler.json` (recommended for Slurm runs), or
    - `-l genomes.txt` (newline-delimited file paths).
  - Produces `<output_prefix>.bitarray` (mmap-backed) and prints simple stats.
  - Valid bases are **A/C/G/T** (case-insensitive). Any k-mer window containing a non-ACGT character is skipped.
  - Supports `.gz` inputs when compiled/linked with zlib (`-lz`).

- merge_bitarrays.cpp
  - Merges any number of `.bitarray` files with a bytewise OR using mmap + threads.

- extract_barcodes.cpp
  - OPTIONAL utility.
  - Validates a bitarray file is the correct size for a given `k`, and can invert a **presence** bitarray (bit=1 observed) into an **absent** bitarray (bit=1 NOT observed).
  - Not used by the orchestration script.

- run_pipeline_slurm.sh
  - Orchestration script intended to be run inside a Slurm allocation.
  - Steps: compile → `srun` parts → merge.
  - Assumes you already created `scheduler.json` with `build_scheduler.py`.

## Recommended order

1) Build the binaries

From the repository root (or from this directory):

- `cd barcodes && make`

This builds the core pipeline binaries:
- `barcodes/bin/barcodes`
- `barcodes/bin/merge_bitarrays`

2) Create a scheduler.json

Given a directory containing your genome FASTA files:

- `cd barcodes && python3 build_scheduler.py --input-dir /path/to/genomes --suffix .fna.gz --buckets 400 --strategy round-robin --output /path/to/scheduler.json`

3) Run the orchestration on Slurm (produces the presence array)

Submit a job that requests the nodes/cores you want, and pass `--scheduler-json` and `--output-dir`:

- `sbatch -A <project> -p <partition> -N 2 -n 2 --ntasks-per-node=1 --cpus-per-task=<cores_per_node> -t 48:00:00 \
    barcodes/run_pipeline_slurm.sh --k 18 --scheduler-json /path/to/scheduler.json --output-dir /scratch/$USER/barcodes_k18 --parts 2 --threads <cores_per_node>`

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
- `cd barcodes && make optional`

Invert a merged presence bitarray into an absent-kmer bitarray:
- `./barcodes/bin/extract_barcodes -k 18 -i /scratch/$USER/barcodes_k18/merged_k18.bitarray -o /scratch/$USER/barcodes_k18/barcodes_k18.bitarray`

## Build options

If your environment does not have zlib available and you do not need `.gz` support:

- `cd barcodes && make ZLIB=0`

## Build (manual g++)

From this directory:

- Compile `barcodes`:
  - `g++ -O3 -march=native -DNDEBUG -std=c++17 -pthread -I../include -o barcodes barcodes.cpp -lz`

- Compile `merge_bitarrays`:
  - `g++ -O3 -march=native -DNDEBUG -std=c++17 -pthread -o merge_bitarrays merge_bitarrays.cpp`

Notes:
- `-lz` is required if you want to read `.gz` inputs.
- The JSON header is expected at `../include/nlohmann/json.hpp`.

## Run (Slurm)
This repo includes [barcodes/run_pipeline_slurm.sh](barcodes/run_pipeline_slurm.sh) to run the pipeline on Slurm.

## Tips

- Memory: bitarray size is $4^k$ bits = $4^k/8$ bytes.
  - Example: $k=18$ → $4^{18}$ bits = $2^{36}$ bits = 8 GiB.
- Performance: choose `--strategy size-balanced` for better load balance if file sizes vary widely (requires `stat()` calls).
- Splitting: keep `--parts` equal to the number of tasks launched by `srun` (usually equals your total nodes when `--ntasks-per-node=1`).
