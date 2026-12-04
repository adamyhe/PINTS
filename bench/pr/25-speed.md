## Faster ZIP fits: the exact EM iteration in one compiled call, opt-in `--fast-math`, numba required

Stacked on #38 (`pr/24-memory`, at `d7ed2cc`); review only the last 11 commits (`git log pr/24-memory..exp/speed`).
It is opened against `main` alongside #38, so until #38 merges this diff also shows #38's 8 commits. If #38 is
merged with a merge commit, as #35 and #36 were, the diff drops to these 11 commits without a rebase; a squash or
rebase merge would need `exp/speed` rebased first.
Three parts, which can be reviewed and merged separately in this order:

1. `906502f`: the exact ZIP fit made faster, **bit-identical**. The last commit, `82f8e51`, fixes its
   `_unique_counts` for `uint64` windows on NumPy before 2.1 (see Testing).
2. Eight commits (`92bc3ef` … `50433d4`): the opt-in `--fast-math` option, as proposed in
   [B10](https://github.com/adamyhe/PINTS/blob/bench/external/bench/pr/07-gate2.md), taken from B10's branch
   rebased onto `main` (`e59d578`).
3. `e637e94`: numba becomes a requirement; the `[fast]` extra is removed.

**Without `--fast-math` (the default), the output is byte-identical to #38 and to `main`.** On 21 libraries,
the peak files match those of `main` (1.3.0 with numba) and of #38 byte for byte. With `--fast-math`, p-values and
padj change in the last digits; see Drift.

### What changes for users

- **numba is installed with PINTS.** With numba, a deep PRO-seq run on 1.3.0 takes 38 instead of 61 min (K562
  PRO-seq G1, 16 threads), and the output does not depend on the NumPy version (see Why). The kernels are compiled
  the first time PINTS runs on a CPU type, which takes 30–160 s once; later runs load them from numba's cache
  (3.6 s). If numba cannot be imported, PINTS falls back to the NumPy code, as now.
- `pip install 'pyPINTS[fast]'` keeps working: pip and uv only warn that the extra does not exist, and numba is
  installed anyway. `[plots]` (matplotlib, for `--debug`) is unchanged.
- **The default run is faster, with the same output:** 1.30× over 21 libraries against #38 with numba, 1.21× on
  G1 and 1.60× on G7 (see Timing).
- **A new option, `--fast-math`, off by default,** makes the run about 2× faster again (2.09× over the same 21
  libraries; 2.16× on G1, 2.79× on G7), at the cost of byte-identical output.

### Why

Window tests fit a zero-inflated Poisson (ZIP) model to each tested window's background. With numba, `ZIP.fit`
runs `ZIP._fit_fast`, an EM loop that replays NumPy's summation order so its results are bit-identical to the
NumPy code. That loop is most of a deep run's CPU time.

- **`906502f`.** Each EM iteration spent its time in two O(n) masked sums with a branch per element (the zero mask
  is random, so about half the branches are mispredicted), and in about ten NumPy calls for a log-likelihood over a
  few unique counts.
- **`--fast-math`.** A fit allowed to differ in the last bits can run whole in one compiled call. B10 describes
  the kernel, where it is used and where it is not, and its drift budget.
- **numba as a requirement.** Without numba, `ZIP.fit` runs its NumPy fallback. Its output changes with the NumPy
  version (chr22, one machine: different p-values on NumPy 2.2.6 and 2.5.5) and with NumPy's CPU-specific code
  (the unidirectional peaks on AVX2 and AVX-512 nodes, see #38's Testing). The numba path gave the same output on
  both NumPy versions. With numba optional, an install without the extra got both the slower path and the less
  stable output.

### What changes

**Exact fit (`906502f`, `stats_engine`)**
- The first sum, `v` where the window is zero and 0.0 elsewhere, comes from per-lane zero counts: adding 0.0
  changes nothing, so each partial sum of `_masked_sum`'s tree is `v` added to itself once per zero in its range, a
  table lookup.
- The second sum makes the same additions with the value chosen by indexing instead of a branch.
- Both sums, the M-step and the log-likelihood terms before `exp` run in one numba call (`_em_step`). NumPy keeps
  `exp` and `log`, the only operations whose results depend on the implementation, and the next E-step's
  `exp(-lamb)` is taken in the same `np.exp` call.
- `np.unique(window, return_counts=True)` becomes a `bincount` for non-negative integer windows
  (`_unique_counts`): same values, counts and dtypes. Other windows still use `np.unique`, and so, since
  `82f8e51`, do `uint64` windows (`np.bincount` rejects them before NumPy 2.1) and windows with a count of 2^20
  or more (the `bincount` would allocate one slot per value up to the largest).

On real background windows, `ZIP.fit` is 1.73× faster on K562 PRO-seq G7 (chr22) and 1.47× on the chr22 PRO-cap
test data; all 60,000 fits are bit-identical to the previous code.

**`--fast-math` (eight commits)**
- The kernel (`_zip_em_nb`, `_zip_fit_window_nb`) runs the whole of `ZIP.fit` in one numba function; its results
  agree with `ZIP.fit` to about 1e-15 relative per iteration.
- With the option, it is used for each tested window's final background fit, for the likelihood-ratio test in
  `--sensitive` mode, and in local environment refinement only where every decision is certified to equal the
  exact fit's. Candidate peak fits, LER decisions, thresholds and the Poisson model stay exact.
- `--fast-math` is a `pints_caller` option (Testing group); without numba it logs a warning and the run uses the
  exact fits. The README describes it.
- Review order and details: B10's description.

**numba required (`e637e94`)**
- `setup.py`: `numba>=0.56` in `install_requires`; `extras_require` keeps only `plots`.
- README: numba described as installed with PINTS, with the first-run compile and the NumPy fallback; the
  `--fast-math` paragraph no longer mentions the `fast` extra.
- The `--fast-math` warning without numba and the option's help text no longer point to the extra.

### Timing

21 libraries (the 19 TSS-assay datasets of the earlier benchmarks, K562 PRO-seq G1 and G7), 16 threads, with
numba, two tasks of each variant at a time on one AMD EPYC 9554 node (cbsubscb19, 2026-12-01). The three variants
ran at the same time, and how much they overlapped changed through the run, so the ratios are indicative. Wall
time, summed per group:

| | #38 (`4bb7289`) | this PR, default | this PR, `--fast-math` |
|---|---|---|---|
| G1 | 35.7 min | 29.6 min (1.21×) | 13.7 min (2.61×) |
| G7 | 14.7 min | 9.2 min (1.60×) | 3.3 min (4.47×) |
| 19 TSS-assay datasets | 14.3 min | 11.2 min (1.28×) | 6.9 min (2.07×) |
| all 21 | 64.6 min | 49.9 min (1.30×) | 23.8 min (2.71×) |

- An earlier run of `906502f` alone (on `cee4d02`, another EPYC 9554 node, 2026-11-28, the same way) gave 1.41×
  over all 21 (G1 1.37×, G7 1.62×, TSS datasets 1.34×).
- `906502f` and `--fast-math` together gain nothing over `--fast-math` alone (47.2 against 47.5 min over the 21
  libraries, same evening): with the option, the final background fit, which most of the window tests' time goes
  to, uses the kernel instead of `_fit_fast`.
- Peak memory: G1's peak went from 19.6 to 23.0 GB (24.9 GB with `--fast-math`), within the run-to-run range of
  G1's peaks in #38 (20.6–28.0 GB for identical code). The other libraries' peaks moved by −0.8 to +0.3 GB.

**Raw data:** [`results/PR-speed.md`](https://github.com/adamyhe/PINTS/blob/f3d8b67b199e375a7a6bdd3701fa08d62feae7b7/bench/memprof/results/PR-speed.md) gives the results folder behind each number above,
and every task's peak and time.

### Drift (`--fast-math`)

Against the default run of this PR, on the 21 libraries above:
- unidirectional peaks: the same coordinates in all 21; padj (column 5) within 1.3e-11 relative;
- bidirectional and divergent peaks: identical in 12 of 21; base-pair Jaccard index at least 0.99992 (T5). As in
  B10, the differences come from peaks with tied p-values paired differently.
- The `--fast-math` peak files equal those of B10's branch rebased onto `main` (`e59d578`), on all 21.

B10's drift budget (19 datasets × 3 configurations: default, `--sensitive`, `--disable-small`; p and padj within
1e-6, flips only near the cutoff, Jaccard at least 0.999), rerun on this PR (`e637e94`, numba, 16 threads, one
EPYC 9554 node, each dataset and configuration without and with `--fast-math` on the same node), with B10's
`compare_pair` check unchanged: **57 of 57 pass**, as on B10's branch.
- candidate coordinates identical in all 57; p within 1.6e-11 and padj within 4.2e-7 relative (the largest: H4
  liver, `--sensitive`); no significance flips;
- Jaccard index at least 0.99949 for bidirectional and 0.99947 for divergent peaks (both sets identical in 29 of
  57), 1.0 for unidirectional peaks in all 57;
- wall time over the 57: 35.8 min exact, 17.6 min with `--fast-math`.

These runs predate `82f8e51`, which only sends more windows to `np.unique`; both paths return the same values,
counts and dtypes (tested), so the outputs are unchanged.
[Per-run results](https://github.com/adamyhe/PINTS/tree/fdd0c46c78cd4e6784187b7f876ae54775e41ff5/bench/memprof/results/drift/e637e94)
and the job script ([`slurm/drift.sbatch`](https://github.com/adamyhe/PINTS/blob/fdd0c46c78cd4e6784187b7f876ae54775e41ff5/bench/memprof/slurm/drift.sbatch)).

### Testing

- `tests/unit/test_fit_iteration.py` (new, 5 test functions): the sums against `_masked_sum` at every boundary of
  the summation tree (below 8, the 8-wide unrolled leaves, the pairwise split, the 8192-element blocks) and at
  zero densities from 0 to 1; `_unique_counts` against `np.unique` for every integer dtype, and its fallbacks (including `uint64` and
  counts of 2^20 or more);
  whole fits, as float bits, against the previous loop on 400 windows and on edge cases (no zero count, one value,
  `max_iter` and `stop_diff` limits).
- `tests/unit/test_fast_math.py` (from B10, 10 test functions).
- `tests/unit` and the engine, extra, filtering-write, pairing and serial-steps differential tests:
  - at `e637e94`, NumPy 2.2.6, numba 0.68.1: 417 passed;
  - at `82f8e51`, the oldest supported numba versions: Python 3.9.25, NumPy 2.0.2, numba 0.60.0 (the last numba
    for Python 3.9), 423 passed; Python 3.10.20, NumPy 1.23.5, numba 0.56.4 (the `numba>=0.56` bound), 419 passed.
    Before `82f8e51`, the `uint64` case of `_unique_counts` failed on both;
  - the 4 failures in each run with statsmodels 0.15.0 are `test_adjust_pvalues` cases that also fail on `main`
    (statsmodels 0.15 no longer raises on empty input), fixed by
    [hyulab/PINTS#37](https://github.com/hyulab/PINTS/pull/37), which also makes the whole suite pass on NumPy 2.5.
- The 21 libraries above: without `--fast-math`, byte-identical peak files to #38 and to `main`.
- numba path, chr22: the same output on NumPy 2.2.6 and 2.5.5.

### Risks

- numba becomes a hard dependency. Each numba release supports a bounded range of Python and NumPy versions
  (numba 0.68.1: `numpy<2.6`), so a new NumPy or Python may wait for a numba release before PINTS installs with it.
- First-run compile: 30–160 s once per CPU type, then cached.
- About 650 lines in `stats_engine`, most of them B10's numba code and its certification, to maintain.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

