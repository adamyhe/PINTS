## Memory on deep 3′ run-on libraries: window-test results as frames, the --debug GTF written in sort order

Based on `main` (1.3.0). Seven commits change code (`e8c17f4`, `b85dbd2`, `cee4d02`, `c48d503`, `b87f6ec`, `4bb7289`,
`d7ed2cc`); `3883ba7` adds tests.

**The output is byte-identical to `main`.** Peak files, `--debug` CSVs, the GTF and its index are unchanged. Only
how intermediate results are held, and when they are freed, changes.

**1.3.0 needs more memory than 1.2.31 on deep PRO-seq.** Our earlier benchmarks showed 1.3.0 using 38–85% less
peak memory than 1.2.x, but every dataset in them was a TSS assay (PRO-cap, GRO-cap) with 1–2M candidate peaks
per strand. Deep run-on libraries have 6–13M per strand. Memory that grows with the number of candidates then
outweighs the coverage savings. On K562 PRO-seq G1 (about 190M reads per strand), 1.3.0's peak is 43 GB with
default options and 80 GB with `--debug`, against 27.5 and 39.7 GB for 1.2.31. This PR brings it to 20.6 and
21.3 GB.

### What changes for users

- Lower peak memory, most of all on deep run-on libraries and with `--debug`; see Memory.
- No new options and no change to output. Run time is the same or shorter (G1: 61 → 55 min with default options,
  72 → 56 min with `--debug`, where writing the GTF now takes 2.8 min instead of 7.6).

### Why

Peak memory is PSS summed over the process tree, sampled every second. Timings come from matching the memory trace
against the PINTS log. In 1.3.0 the memory goes to three places:

1. **Window-test results come back to the main process as tuples.** `_check_window_block` returns a 17-field
   tuple per candidate, and `evaluate_strand_jobs` holds them for every strand at once before building frames with
   `_bins_to_df`. On real G1 rows that is 0.55 kB per row as tuples against 0.22 kB as a frame: about 15 GB of
   tuples for G1, and 20 GB while the frames are built. 1.2.x built a frame per chromosome in the worker, one
   strand at a time. Introduced in `23b11fc` (chunked window tests).
2. **`--debug`: the GTF is held several times over.** `peak_bed_to_gtf` built every attribute string at once and
   copied them through the sort. `index_bed_file` then read the whole file back and sorted it with
   `bed_ops.sort_lines`, which split every record into a list of fields. G1's GTF has 26.5M records (6.6 GB):
   this is the 58 → 80 GB spike at the end of the run. 1.2.x sorted with `BedTool.bgzip`, an external process.
   Introduced in `254cf79` (no bedtools).
3. **Worker heaps and finished tables stay alive.** With one persistent pool, each worker kept its largest task's
   heap until the end of the run; `_release_free_heap` (malloc_trim) was called only after element definition.
   Per-chromosome frames and the last strand's candidate table stayed referenced after they had been copied
   elsewhere.

### What changes

**Window tests (`calling_engine`)**
- Workers return each chunk as a frame (`_check_window_frame`, the same `_bins_to_df` as before) instead of a list
  of tuples. Each unit's chunks are joined with `_concat_unit_frames`, which leaves out empty chunks the way
  `_concat_result_frames` does, so dtypes are unchanged. The results list is dropped as soon as it is consumed.
- `_indexed_call` calls `_release_free_heap` before and after every pool task (`b87f6ec`: before as well).
- The filtering, BED-writing, indexing and pairing tasks, submitted with `apply_async` / `starmap_async`, go
  through `_released_call`, which calls `_release_free_heap` before and after each task (`c48d503`). Without it,
  each G1 worker kept 0.7–0.8 GB after filtering, about 8 GB across 16 workers, through pairing.
- `peaks_single_strand` releases the per-chromosome frames once they are joined into the strand's table, and
  `peak_calling` stops holding the last strand's candidate table once the pool has it. Without the latter, the
  table stayed alive through pairing, QC and the GTF.

**`--debug` GTF (`io_engine`, `bed_ops`)**
- `peak_bed_to_gtf` computes the final row order on the keys alone (chromosome and start), then writes blocks of 1M
  rows taken straight from the two strands' frames in that order, cast to the dtypes the concatenated columns had
  (`4bb7289`). The table is no longer concatenated or sorted, and no attribute strings exist beyond one block.
- The order is `bedtools sort` order, computed on the rows themselves (`bed_ops.sort_order_codes`): chromosomes in
  byte order, starts ordered with the replayed `std::sort`. It is taken from the rows in the order that
  `sort_lines` saw them as lines, so tied starts come out the same (`cee4d02`).
- With plain column dtypes (int, bool, float64, str without missing values), each line is formatted directly from
  the block's values, the text `to_csv` and `map(str)` wrote; other dtypes keep the DataFrame path. The text is
  compressed to BGZF as it is formatted, in `--thread` threads, at the block offsets `pysam.tabix_compress` uses,
  so the bytes are the same and no uncompressed GTF is written and read back (`d7ed2cc`). `bgzf_compress` moves
  from `calling_engine` to `io_engine`.
- `sort_lines` keeps only each record's line number and start (16 bytes a record) instead of every field. Its
  other callers get the same order with less memory.

### Memory

Peak PSS over the process tree, 16 threads, `--chromosome-start-with chr -f chrM _ EBV`, bigWig input. Without
numba (no `[fast]` extra), so `ZIP.fit` runs its fallback loop: run times are longer than with `pyPINTS[fast]`
(1.3.0 on G1, default options: 38.2 min with numba in a separate run), and peak memory is about the same. All runs
are on AMD EPYC 9554 nodes, because unidirectional peaks can differ between CPU types (see Testing): `main` on one
node, this PR on another (`4bb7289` for the default column, `d7ed2cc` for `--debug`; they differ only in the GTF
writer), and 1.2.31's G1 and G7 runs on that second node too. The peak files of all `main` and PR runs are
byte-identical. `main` and the PR ran on different days and nodes, so their times compare only roughly.

| Library | candidates (pl + mn) | options | 1.2.31 | `main` (1.3.0) | this PR |
|---|---|---|---|---|---|
| K562 PRO-seq G1 | 26.5M | `--debug` | 39.7 GB | 79.8 GB, 72 min | 21.3 GB, 56 min |
| K562 PRO-seq G1 | 26.5M | default | 27.5 GB | 43.1 GB, 61 min | 20.6 GB, 55 min |
| K562 PRO-seq G7 | 12.4M | `--debug` | 18.4 GB | 30.6 GB, 33 min | 9.3 GB, 24 min |
| K562 PRO-seq G7 | 12.4M | default | 12.7 GB | 18.6 GB, 28 min | 10.2 GB, 23 min |
| K562 PRO-cap | 2.2M | `--debug` | 5.8 GB | 6.7 GB, 4.4 min | 3.1 GB, 2.7 min |
| K562 PRO-cap | 2.2M | default | 5.7 GB | 3.6 GB, 3.3 min | 2.3 GB, 1.9 min |

- 1.2.31 takes 4.4 h on G1 and 2.9 h on G7.
- With this PR, the `--debug` peaks no longer come from the GTF: on all three libraries, the peak is reached before
  QC and the GTF, and the GTF step stays below it (G1: 16.0 GB during the step against 21.3 GB before it; G7: 7.7
  against 9.3 GB). The step's duration in the same runs, `4bb7289` → `d7ed2cc`: G1 453 → 169 s, G7 180 → 68 s,
  PRO-cap 32 → 15 s.
- The peak before the GTF varies from run to run, mostly on G1, where it comes either late in the window tests or
  in the filtering tasks, depending on whether the main process and a worker spike together: `4bb7289` and
  `d7ed2cc`, the same code up to the GTF, peaked at 28.0 and 21.3 GB on G1 with `--debug`, and at 2.5 and 3.1 GB on
  PRO-cap. Four earlier G1 runs of `cee4d02` with default options peaked at 22.2–24.8 GB.
- `peak_bed_to_gtf` alone on G7's full table (12.2M rows), memory above its input and time:

  | | `3883ba7` | `cee4d02` | `4bb7289` | `d7ed2cc` |
  |---|---|---|---|---|
  | peak | 3.17 GB | 3.26 GB | 0.73 GB | 0.83 GB |
  | time (1 thread) | 381 s | 426 s | 461 s | 152 s |

  The `3883ba7`, `cee4d02` and `4bb7289` times are single runs on a shared login node; on 2M real rows,
  repeated, `4bb7289` is not slower (53–54 s against 59–64 s), and `d7ed2cc` takes 34 s on 1 thread and 26 s on 8.
- `c48d503` (heap release around the filtering and pairing tasks) was measured separately, with numba, in two
  pairs of G1 runs started together on one node, default options: the peak went from 27.1 and 26.2 GB to 21.4
  and 21.2 GB (memory-limit peaks 31.0/32.4 → 23.6/24.7 GB), and the workers' median PSS in the last minute
  from 0.72–0.79 to 0.32 GB. Same run time (35.6 → 35.0 min) and peak files.
- Measured on samples of real G1 rows, memory above the input:

  | Step | `main` | this PR |
  |---|---|---|
  | `sort_lines`, 2M shuffled GTF records | 1.67 GB | 0.20 GB |
  | `peak_bed_to_gtf` + index, 1M rows | 1.36 GB | 0.62 GB at `3883ba7` |
  | `index_bed_file` alone, 2M rows (Python allocations) | 0.74 GB at `3883ba7` | 0 |

**Raw data:** [`results/PR-memory.md`](https://github.com/adamyhe/PINTS/blob/4745dee0f9f6b949939b1550aee609860bc9e7c6/bench/memprof/results/PR-memory.md) gives the results folder behind each number above
(every run's command, peak, wall time, memory timeline and peak-file checksums). The kit is
[`bench/memprof`](https://github.com/adamyhe/PINTS/tree/4745dee0f9f6b949939b1550aee609860bc9e7c6/bench/memprof) on the fork's `bench/memprof` branch: one virtual environment per variant, six Slurm tasks
each.

### Testing

- `tests/unit/test_memory_fixes.py` (new, 37 tests):
  - `sort_lines` against the field-splitting version, on random BED and GTF records with many tied starts, below,
    at and above the insertion-sort threshold, and on malformed input;
  - `sort_order_codes` against `sort_lines` on the same kind of records;
  - `index_bed_file(presorted=True)` against the sorting path: same compressed file and index;
  - the GTF writer against the whole-table version (same compressed GTF and index, the callers' tables left
    unchanged): blocks of 1 row up to 2^20 and empty strands; columns that concatenate to other dtypes (int and
    float, all-NA, object), shuffled overlapping index labels and many tied starts; the direct line formatting
    with missing scores, special floats (inf, -0.0, 5e-324, 1e22) and large integers, in str and object columns,
    compressed in 1–4 threads; and the dtypes that must keep the DataFrame path (missing names, float32, object
    numbers, nullable integers);
  - `_write_bgzf` against `pysam.tabix_compress` on text split at any offset, including inside a BGZF block and
    inside multi-byte characters' pieces;
  - `_released_call`, `_apply_released` and `_indexed_call` release the heap around a task;
  - chunk frames joined against the frame of the whole list, with numpy and Python scalars and the early-return
    rows mixed in.
- At `d7ed2cc`, `tests/unit` and the engine, extra, filtering-write, pairing and serial-steps differential tests:
  341 passed, 13 failed, the same 13 as at `4bb7289`, all of them test-harness failures that also occur on `main`
  and that [hyulab/PINTS#37](https://github.com/hyulab/PINTS/pull/37) fixes. Four are `test_adjust_pvalues` cases
  that compare with statsmodels, which since 0.15 no longer raises on empty input. Nine are differential tests: the
  frozen `pints_ref` calls the 2-D `np.cross` that NumPy 2.5 removed, and with NumPy 2.3 or later the numba fit no
  longer matches `pints_ref`'s NumPy loop bit for bit; all nine pass with NumPy 2.2.6.
- chr22 test data, 4 threads, with and without `--debug`: the peak files, `--debug` CSVs, GTF and its index are
  byte-identical to `3883ba7`'s, and at `d7ed2cc` to `4bb7289`'s. The GTF has 104 tied starts.
- 1M and 2M real G1 rows, and G7's full table (12.2M rows), through `peak_bed_to_gtf`: byte-identical GTF and
  index.
- Profiling runs above: the peak files are byte-identical to `main`'s on the same node, for all three libraries,
  with and without `--debug`.
- **Unidirectional peaks depend on the CPU, on `main` and on 1.2.31 too.** On AMD EPYC 7702 and Intel Xeon
  E7-4830 v4 nodes (AVX2, no AVX-512), 1.2.31, `main` and this PR write unidirectional files that differ from those
  written on the EPYC 9554 (AVX-512); on each node, the three versions agree. Bidirectional and divergent peaks are
  the same everywhere. `main` on the EPYC 9554 with NumPy's AVX-512 code disabled (`NPY_DISABLE_CPU_FEATURES="X86_V4
  AVX512_ICL AVX512_SPR"`) writes the AVX2 nodes' file, so the cause is NumPy's CPU-specific code (NumPy 2.5.5,
  without numba: `ZIP.fit`'s fallback loop). The same loop also gives different p-values on NumPy 2.2.6 and 2.5.5
  (chr22, one machine), while the numba path gives the same output on both. Not changed by this PR.

### Not in this PR

- A fresh pool for filtering and pairing (tried and dropped). New workers fork from a parent that
  holds the window-test results, and the pages they and the parent then write are copied. G7's peak doubled:
  9.6 → 19.3 GB (default), 13.2 → 26.0 GB (`--debug`).
- Remaining peaks: on G1 the peak (21–28 GB) comes either late in the window tests or in the filtering tasks at
  the end of the run, where each strand's table is sent to a worker, back, out in chunks, and re-read for pairing,
  with both strands at once.
- Speed: the faster ZIP fits (the trimmed fit loop and `--fast-math`) and making numba a requirement are proposed
  separately, on top of this PR.
- `index_bed_file` chooses the tabix preset by searching the whole path for "bed", so an output directory with
  "bed" in its name indexes the GTF as BED. This predates 1.3.0.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
