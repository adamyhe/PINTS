## Memory on deep 3′ run-on libraries: window-test results as frames, the --debug GTF written in sort order

Based on `main` (1.3.0). Four commits change code (`e8c17f4`, `b85dbd2`, `cee4d02`, `c48d503`); `3883ba7` adds tests.

**The output is byte-identical to `main`.** Peak files, `--debug` CSVs, the GTF and its index are unchanged. Only
how intermediate results are held, and when they are freed, changes.

**1.3.0 needs more memory than 1.2.31 on deep PRO-seq.** Our earlier benchmarks showed 1.3.0 using 38–85% less
peak memory than 1.2.x, but every dataset in them was a TSS assay (PRO-cap, GRO-cap) with 1–2M candidate peaks
per strand. Deep run-on libraries have 6–13M per strand. Memory that grows with the number of candidates then
outweighs the coverage savings. On K562 PRO-seq G1 (about 190M reads per strand), 1.3.0's peak is 43 GB with
default options and 80 GB with `--debug`, against 27.5 and 39.7 GB for 1.2.31. This PR brings it to 23.6 and
27.4 GB.

### What changes for users

- Lower peak memory, most of all on deep run-on libraries and with `--debug`; see Memory.
- No new options and no change to output. Run time is the same or slightly shorter (G1: 61 → 58 min).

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
- `_indexed_call` calls `_release_free_heap` after every pool task.
- The filtering, BED-writing, indexing and pairing tasks, submitted with `apply_async` / `starmap_async`, go
  through `_released_call`, which calls `_release_free_heap` before and after each task (`c48d503`). Without it,
  each G1 worker kept 0.7–0.8 GB after filtering, about 8 GB across 16 workers, through pairing.
- `peaks_single_strand` releases the per-chromosome frames once they are joined into the strand's table, and
  `peak_calling` stops holding the last strand's candidate table once the pool has it. Without the latter, the
  table stayed alive through pairing, QC and the GTF.

**`--debug` GTF (`io_engine`, `bed_ops`)**
- `peak_bed_to_gtf` keeps only the 16 columns it writes, sorts them, then formats and writes the attribute
  strings in blocks of 1M rows.
- The rows are written in `bedtools sort` order, computed on the rows themselves (`bed_ops.sort_order_codes`):
  chromosomes in byte order, starts ordered with the replayed `std::sort`. The order is taken from the rows in the
  order that `sort_lines` saw them as lines, so tied starts come out the same.
  `index_bed_file(presorted=True)` then compresses the file as it is, without reading it back.
- `sort_lines` keeps only each record's line number and start (16 bytes a record) instead of every field. Its
  other callers get the same order with less memory.

### Memory

Peak PSS over the process tree, 16 threads, `--chromosome-start-with chr -f chrM _ EBV`, bigWig input. Without
numba (no `[fast]` extra), so `ZIP.fit` runs its fallback loop: run times are longer than with `pyPINTS[fast]`
(1.3.0 on G1, default options: 37.7 min with numba in a separate run), and peak memory is about the same. All `main`
and PR runs are on one node (AMD EPYC 9554), because unidirectional peaks can differ between CPU types; see
Testing.

| Library | candidates (pl + mn) | options | 1.2.31 | `main` (1.3.0) | this PR |
|---|---|---|---|---|---|
| K562 PRO-seq G1 | 26.5M | `--debug` | 39.7 GB | 79.8 GB, 72 min | 27.4 GB, 62 min |
| K562 PRO-seq G1 | 26.5M | default | 27.5 GB | 43.1 GB, 61 min | 23.6 GB, 58 min |
| K562 PRO-seq G7 | 12.4M | `--debug` | 18.4 GB | 30.6 GB, 33 min | 14.2 GB, 28 min |
| K562 PRO-seq G7 | 12.4M | default | 12.7 GB | 18.6 GB, 28 min | 9.6 GB, 25 min |
| K562 PRO-cap | 2.2M | `--debug` | 5.8 GB | 6.7 GB, 4.4 min | 3.4 GB, 3.0 min |
| K562 PRO-cap | 2.2M | default | 5.7 GB | 3.6 GB, 3.3 min | 2.2 GB, 2.1 min |

- 1.2.31 ran on another node of the same CPU type (G1, G7: AMD EPYC 9554); it takes 4.4 h on G1 and 2.9 h on G7.
- Writing the GTF in sort order (`cee4d02`) is the last step of the `--debug` column: at `3883ba7`, before it, the
  `--debug` peaks were 37.6 GB (G1), 13.2 GB (G7) and 3.9 GB (PRO-cap).
- In isolation, on G7's full table (12.2M rows), `peak_bed_to_gtf`'s peak is the same before and after `cee4d02`:
  3.17 GB above its input, while the two strands' columns are concatenated and sorted. The read-back that
  `cee4d02` removes took 1.45 GB there, since a fresh process reuses the table's freed memory. In the full runs it
  matters more on G1 (37.6 → 27.4 GB) and not on G7 (13.2 → 14.2 GB); a likely reason, not verified, is that the
  6.6 GB of G1 line strings could not reuse the fragmented heap at the end of a long run.
- `c48d503` (heap release around the filtering and pairing tasks) was measured separately, with numba, in two
  pairs of G1 runs started together on one node, default options: the peak went from 27.1 and 26.2 GB to 21.4
  and 21.2 GB (memory-limit peaks 31.0/32.4 → 23.6/24.7 GB), and the workers' median PSS in the last minute
  from 0.72–0.79 to 0.32 GB. Same run time (35.6 → 35.0 min) and peak files. The end-phase peak varies from
  run to run: four earlier runs of `cee4d02` peaked at 22.2–24.8 GB.
- Measured on samples of real G1 rows, memory above the input:

  | Step | `main` | this PR |
  |---|---|---|
  | `sort_lines`, 2M shuffled GTF records | 1.67 GB | 0.20 GB |
  | `peak_bed_to_gtf` + index, 1M rows | 1.36 GB | 0.62 GB at `3883ba7` |
  | `index_bed_file` alone, 2M rows (Python allocations) | 0.74 GB at `3883ba7` | 0 |

The kit is [`bench/memprof`](https://github.com/adamyhe/PINTS/tree/bench/memprof/bench/memprof) on the fork's
`bench/memprof` branch: one virtual environment per variant, six Slurm tasks each, and the memory timelines in
`results/`.

### Testing

- `tests/unit/test_memory_fixes.py` (new, 15 tests):
  - `sort_lines` against the field-splitting version, on random BED and GTF records with many tied starts, below,
    at and above the insertion-sort threshold, and on malformed input;
  - `sort_order_codes` against `sort_lines` on the same kind of records;
  - `index_bed_file(presorted=True)` against the sorting path: same compressed file and index;
  - the GTF writer against the whole-table version, with blocks of 1, 4, 64 and 2^20 rows and empty strands (same
    compressed GTF and index, and the callers' tables left unchanged);
  - chunk frames joined against the frame of the whole list, with numpy and Python scalars and the early-return
    rows mixed in.
- Full suite: 446 passed at `3883ba7`. After `cee4d02`, `tests/unit` and the engine, extra, filtering-write,
  pairing and serial-steps differential tests: 328 passed. The exceptions in both are four `test_adjust_pvalues`
  cases that also fail on `main` with statsmodels 0.14.x. `tests/diff` needs numpy < 2.3, because the frozen
  `pints_ref` calls the 2-D `np.cross` that numpy 2.5 removed.
- chr22 test data, 4 threads, with and without `--debug`: the peak files, `--debug` CSVs, GTF and its index are
  byte-identical to `3883ba7`'s. The GTF has 104 tied starts.
- 1M and 2M real G1 rows through `peak_bed_to_gtf`: byte-identical GTF and index.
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
- Remaining peaks: on G1 with default options, after `c48d503` the peak (about 21 GB with numba) comes either
  late in the window tests or in the filtering tasks at the end of the run, where each strand's table is sent to
  a worker, back, out in chunks, and re-read for pairing, with both strands at once.
- `index_bed_file` chooses the tabix preset by searching the whole path for "bed", so an output directory with
  "bed" in its name indexes the GTF as BED. This predates 1.3.0.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
