# Raw data: memory PR (`pr/24-memory`)

Where each number in the PR description comes from. Every task folder holds, per run:

- `*.mem.json`: the command, exit code, wall time (`wall_s`), peak PSS summed over the process tree
  (`peak_pss_gb`, the number reported), peak RSS, and the cgroup's memory peak (`cgroup_memory_peak_gb`);
- `*.mem.tsv`: the memory timeline, one sample a second (time, processes, PSS, RSS sum, largest RSS);
- `*.mem.proc.tsv` (some runs): the same, per process;
- `*.md5`: the checksums of the peak files the run wrote.

Paths in the commands are written as `$BENCH_WORK` (the benchmark work directory) and `$DATA` (the input
libraries). The kit that made them is [`../`](../) (`make_tasks.py`, `memprof.py`, `submit.sh`, `slurm/`).
A folder's `.nXX` suffix is the node it ran on (cbsubscbXX). The main table's runs are on AMD EPYC 9554 nodes
(cbsubscb19 and cbsubscb20); folders without a suffix are earlier runs on whichever node Slurm chose.

## Main table

`python summarize.py memory` prints it from the folders:

| task | 1.2.31 ([`1.2.31`](1.2.31)) | `main` (1.3.0) ([`1.3.0.n20`](1.3.0.n20)) | this PR ([`4bb7289.n19`](4bb7289.n19); [`d7ed2cc.n19`](d7ed2cc.n19) for `--debug`) |
|---|---|---|---|
| K562_PROseq_G1.debug | 39.7 GB, 270.1 min | 79.8 GB, 71.8 min | 21.3 GB, 56.3 min |
| K562_PROseq_G1.default | 27.5 GB, 263.2 min | 43.1 GB, 61.0 min | 20.6 GB, 54.6 min |
| K562_PROseq_G7.debug | 18.4 GB, 177.1 min | 30.6 GB, 32.8 min | 9.3 GB, 23.6 min |
| K562_PROseq_G7.default | 12.7 GB, 173.3 min | 18.6 GB, 28.3 min | 10.2 GB, 22.9 min |
| K562_PROcap.debug | 5.8 GB, 17.1 min | 6.7 GB, 4.4 min | 3.1 GB, 2.7 min |
| K562_PROcap.default | 5.7 GB, 16.1 min | 3.6 GB, 3.3 min | 2.3 GB, 1.9 min |

`4bb7289` and `d7ed2cc` run the same code up to the `--debug` GTF, so a default run of `4bb7289` is a default
run of the PR head. Without numba, so `ZIP.fit` runs its NumPy fallback.

## Other numbers in the description

| Number | Source |
|---|---|
| 1.3.0 on G1 with numba, default options: 38 min | [`bench/1.3.0+fast`](bench/1.3.0+fast) `K562_PROseq_G1` (38.2 min) |
| `4bb7289` `--debug` peaks: G1 28.0 GB, PRO-cap 2.5 GB | [`4bb7289.n19`](4bb7289.n19) `*.debug.mem.json` |
| Four `cee4d02` G1 runs, default, 22.2–24.8 GB | [`bench/cee4d02+fast`](bench/cee4d02+fast), [`.g1a`](bench/cee4d02+fast.g1a), [`.g1b`](bench/cee4d02+fast.g1b), [`.g1proc`](bench/cee4d02+fast.g1proc) |
| `c48d503`: G1 peaks 27.1, 26.2 → 21.4, 21.2 GB; cgroup peaks 31.0/32.4 → 23.6/24.7 GB; 35.6 → 35.0 min | [`bench/cee4d02+fast.rel1`](bench/cee4d02+fast.rel1), [`.rel2`](bench/cee4d02+fast.rel2) against [`bench/29667f0+fast.rel1`](bench/29667f0+fast.rel1), [`.rel2`](bench/29667f0+fast.rel2) (`29667f0` is `c48d503` before a rebase, same tree); worker PSS from their `.mem.proc.tsv` |
| GTF step: G1 453 → 169 s, G7 180 → 68 s, PRO-cap 32 → 15 s; G1 16.0 GB during the step, G7 7.7 GB | the `*.debug.mem.tsv` timelines of `4bb7289.n19` and `d7ed2cc.n19`, between the step's start and end in the PINTS log (the logs are not committed) |
| `peak_bed_to_gtf` alone on G7's table: 3.17 / 3.26 / 0.73 / 0.83 GB; 381 / 426 / 461 / 152 s | [`../gtf_writer/results.txt`](../gtf_writer/results.txt), made by [`../gtf_writer/measure.py`](../gtf_writer/measure.py) on a shared login node |
| A fresh pool for filtering and pairing: G7 9.6 → 19.3 GB default, 13.2 → 26.0 GB `--debug` | [`pr_24-memory.n20`](pr_24-memory.n20) against [`bcd7b03.n20`](bcd7b03.n20) |
| `main` with NumPy's AVX-512 code disabled | [`1.3.0.n20-noavx512`](1.3.0.n20-noavx512) (K562 PRO-cap, default options; the environment variable is not recorded in the `.mem.json`) |

Identical output: the `.md5` files of `1.3.0.n20`, `4bb7289.n19` and `d7ed2cc.n19` match task for task.

The other folders are earlier runs: [`1.2.31.n17`](1.2.31.n17), [`1.2.31.n20`](1.2.31.n20) (1.2.31 reruns),
[`cee4d02.n20`](cee4d02.n20), [`pr_24-memory.n14`](pr_24-memory.n14) and [`pr_24-memory`](pr_24-memory) (earlier
heads of the branch). In [`1.3.0`](1.3.0) and [`pr_24-memory`](pr_24-memory), the `--debug` tasks failed within
a minute (exit code 1 in their `.mem.json`) and were rerun in the `.n20` folders.
