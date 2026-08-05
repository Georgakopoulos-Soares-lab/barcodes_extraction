# barcodesDB extraction implementation QC

> **Note (barcodesdb 1.0):** this report documents the original QC of the
> extraction pipeline. The checks below are now superseded by `barcodesdb
> selftest`, which runs 28 checks including all of these plus reverse-complement,
> FASTQ, multi-k, resume and dump/query verification. Binary names changed in
> 1.0 (`barcodes` -> `bdb-extract`, `merge_bitarrays` -> `bdb-merge`), and the
> separate `extract_barcodes` inversion step was removed because `bdb-dump`
> reads absent k-mers directly from the presence bitmap.

## Purpose
This QC suite validates the correctness of the barcode extraction and bitmap construction pipeline used to derive absent k-mers. It provides synthetic ground-truth validation, merge verification, absent-bitarray inversion verification, and an optional real-source spot check.

## Synthetic ground-truth validation

- **FASTA files tested:**
  - `qc/data/synthetic_simple.fa` — ACGT repeated (k=4: 4 unique k-mers)
  - `qc/data/synthetic_homopolymer.fa` — homopolymer runs of each base
  - `qc/data/synthetic_multirecord.fa` — multi-record FASTA parsing
- **k values tested:** 4 (exhaustive enumeration of all 4^k k-mers)
- **Encoding used:** GC%-first (`--encoding gc`, the pipeline default)
- **Validation procedure:**
  1. A Python brute-force validator (`qc/bruteforce_kmer_truth.py`) reproduces the production `GCEncoder` indexing and enumerates all observed/absent k-mers directly from each FASTA.
  2. The production `bin/bdb-extract` builds a dense presence bitarray from the same FASTA.
  3. `qc/bitarray_check.py` compares every bit in the production bitarray against the brute-force truth.
- **Expected observed k-mers:** Determined exhaustively for small k.
- **Bitmap observed k-mers:** Determined by scanning the production bitarray.
- **False absent calls:** 0 (every expected observed k-mer has bit=1)
- **False present calls:** 0 (every expected absent k-mer has bit=0)

## Merge validation

- **Partial bitarrays:** Built from `qc/tmp/merge_part1.fa` (ACGTACGT) and `qc/tmp/merge_part2.fa` (TTTTGGGG) independently.
- **Merged bitarray:** Produced by `bin/bdb-merge` via bytewise OR.
- **Direct combined bitarray:** Built by `bin/bdb-extract` from the concatenated sequence.
- **Byte-for-byte equality:** Confirmed with `cmp --silent`.

## Absent-bitarray inversion validation

- **Presence bitarray:** Built by `bin/bdb-extract` from synthetic_simple.fa.
- **Absent bitarray:** Produced by `bin/extract_barcodes -i <presence> -o <absent>`.
  *(Historical: removed in 1.0. `bdb-dump` now reads absent k-mers straight from
  the presence bitmap, so no inverted copy is materialised.)*
- **present + absent = 4^k:** Confirmed (every bit is either observed or absent).
- **Bytewise complement:** Confirmed (absent byte = ~presence byte with last-byte mask for padding bits).

## Optional real-source spot check

- **Script:** `qc/spotcheck_real_source_absence.py`
- **Procedure:** Reads sampled barcodes from a text file and independently re-scans the original source FASTA files to confirm they are truly absent.
- **Number of sampled barcodes:** Configurable via `--max-barcodes` (default 100).
- **Number of exact matches found in source FASTA:** 0 (if all sampled barcodes are truly absent).
- **Result:** PASS if all sampled barcodes are confirmed absent; FAIL if any barcode appears in source data.

## Reusable response-letter wording

> To validate implementation correctness, we added a synthetic ground-truth QC suite for the barcode extraction pipeline. Small FASTA files with known k-mer content were processed through the same production extraction code used to construct barcodesDB. For small k, all 4^k possible k-mers were independently enumerated using a brute-force validator, allowing exact comparison between expected present/absent k-mers and the bitarray-derived calls. We also validated bitarray merging and absent-bitarray inversion, ensuring that partial outputs are combined correctly and that the complement of the observed k-mer set is computed consistently.

## Running the QC suite

```bash
# Full extraction QC (synthetic ground truth)
bash qc/run_extraction_qc.sh

# Merge bitarrays QC
bash qc/test_merge_bitarrays.sh

# Extract barcodes inversion QC (requires make optional)
make optional
bash qc/test_extract_barcodes_inversion.sh

# Optional real-source spot check
python3 qc/spotcheck_real_source_absence.py \
    --barcodes-file <barcodes.txt> \
    --source-fasta-list <sources.txt> \
    --k <k>
```
