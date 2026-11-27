# Memory on deep 3′ run-on libraries

The earlier benchmarks (`bench/pr/*.md`) showed 1.3.0 using 38–85% less peak memory than `main` (1.2.x). Those
were all TSS assays (PRO-cap, GRO-cap), with default options. On deep PRO-seq, with or without `--debug`, 1.3.0's
peak is far higher. This kit measures it, compares it with 1.2.31, and checks the fixes in `pr/24-memory`.

## What was seen

On pydreg-pints-bench (https://github.com/adamyhe/pydreg-pints-bench), PINTS 1.3.0 ran at 16 threads on bigWigs.
Peak footprint is PSS summed over the process tree, sampled every second:

| Library | candidates (pl + mn) | `--debug` | default |
|---|---|---|---|
| K562 PRO-seq G1, ~190M reads/strand | 26.5M | 80 GB | 42 GB |
| K562 PRO-seq G7, ~14M reads/strand | 12.4M | 30 GB | 18 GB |

The earlier benchmark sets have about 1–2M candidates per strand (K562 PRO-cap 1.1M, HCT116 PRO-cap 1.9M). Deep
run-on libraries have 6–13M per strand, and memory that scales with candidates outweighs the coverage savings.

## Where the memory goes (1.3.0)

Timings come from matching the memory trace against the PINTS log.

1. **Window-test results come back as Python tuples.**
   * `_check_window_block` returns a 17-field tuple per candidate.
   * `evaluate_strand_jobs` keeps them for both strands at once, then builds frames with `_bins_to_df`.
   * Measured on real G1 rows: 0.55 kB per row as tuples against 0.22 kB as a frame. That is about 15 GB of
     tuples for G1, and about 20 GB at peak while the frames are built.
   * This is the main process's steady rise to about 24 GB during phase 2, with or without `--debug`.
   * 1.2.x built a frame per chromosome in the worker, one strand at a time.
   * Introduced in `23b11fc` (chunked window tests).
2. **`--debug`: the GTF is sorted in Python.** This is the spike from 58 to 80 GB at the end of the run.
   * `index_bed_file` now reads the whole file and sorts it with `bed_ops.sort_lines`, which splits every record
     into a list of fields. 1.2.x used `BedTool.bgzip`, an external process.
   * G1's `_peaks.gtf` has 26.5M records (6.6 GB). Sorting a 2M-record sample took 1.7 GB on top of the input,
     which scales to about 22 GB.
   * `peak_bed_to_gtf` also builds every attribute string at once and copies them through the sort, and its
     table is still alive while the file is sorted.
   * Introduced in `254cf79` (no bedtools).
3. **Worker heaps stay mapped.**
   * With one persistent pool, each worker keeps its largest task's heap until the run ends: about 20 GB over
     16 workers at G1's peaks.
   * 1.2.x started a fresh pool per strand.
   * `_release_free_heap` (malloc_trim) existed, but only element definition called it.

## Fixes (`pr/24-memory`)

Every output stays byte-identical.

* `sort_lines` keeps only each record's line number and start, 16 bytes a record. Same order, ties included.
* `peak_bed_to_gtf` keeps only the columns it writes, sorts first, formats and writes in blocks of 1M rows, and
  frees its table before `index_bed_file`.
* Window-test workers return `_bins_to_df` frames instead of tuples. Each unit's chunks are concatenated
  (`_concat_unit_frames`), and the results list is dropped as soon as it has been consumed.
* `_indexed_call` calls `_release_free_heap` after every pool task.
* `peaks_single_strand` clears the per-chromosome frames once they have been concatenated into a strand's table.
* `peak_calling` stops holding the last strand's candidate table once the pool has it. Without this, it stayed
  alive through pairing, QC and the GTF. An independent review flagged it; it predates these changes.

Measured on samples (`tests/unit/test_memory_fixes.py` checks the outputs are identical):

| Step | Before | After |
|---|---|---|
| `sort_lines`, 2M shuffled real GTF records, memory above the input | 1.67 GB | 0.20 GB |
| `peak_bed_to_gtf` + index, 1M real rows, memory above the input | 1.36 GB | 0.62 GB |

Tests: the differential suite (`tests/diff`, against frozen `pints_ref`, bitwise) and `tests/unit` pass on
`pr/24-memory`: 446 passed. The exceptions are four `test_adjust_pvalues` cases that also fail on `main` with
statsmodels 0.14.x. The suite needs numpy < 2.3, because `pints_ref` calls the 2-D `np.cross` that numpy 2.5 removed.

## Running

```bash
bash bench/memprof/setup.sh 1.2.31 1.3.0 pr/24-memory     # one venv per variant under bench_work/memprof/
bash bench/memprof/submit.sh 1.2.31 1.3.0 pr/24-memory    # 6 Slurm tasks per variant
```

* Tasks: {K562 PRO-seq G1, K562 PRO-seq G7, K562 PRO-cap} × {`--debug`, default}, 16 threads.
* Results: `bench/memprof/results/<variant>/<lib>.<cfg>.mem.{json,tsv}` (peaks and timeline), plus the md5 of
  the peak files.
* A git-ref variant's `pints.__version__` comes from `git describe` of this repository, e.g. `1.1.110`. The exact
  commit is in `bench_work/memprof/venv-<variant>/VARIANT`, and every job log prints it.
* Settings go in `bench_work/memprof/site.env`: `MEMPROF_SBATCH_ARGS` (cluster, account) and `MEMPROF_DATA`
  (directory with `<lib>.pl.bw` / `<lib>.mn.bw`, from pydreg-pints-bench `scripts/00_fetch_all.sh`).
* 1.2.x calls bedtools through pybedtools. The job puts `$BEDTOOLS_BIN` on `PATH` (default
  `/programs/bedtools2-2.29.2/bin`).

## Results

Pending.
