# Raw data: speed PR (`exp/speed`)

Where each number in the PR description comes from. File formats, the path placeholders and the kit are
described in [`PR-memory.md`](PR-memory.md). All runs here use numba and 16 threads, on 21 libraries: the 19 datasets of
[`../../datasets.json`](../../datasets.json), and K562 PRO-seq G1 and G7 (bigWig).

## Timing table

`python summarize.py speed` prints it from the folders. Three variants, two tasks of each at a time, on one
AMD EPYC 9554 node (cbsubscb19, 2026-12-01):

| | hyulab/PINTS#38 (`4bb7289`)<br>[`bench/4bb7289+fast.speed19`](bench/4bb7289+fast.speed19) | this PR, default<br>[`bench/357b61d.speed19`](bench/357b61d.speed19) | this PR, `--fast-math`<br>[`bench/357b61d.speedfm19`](bench/357b61d.speedfm19) |
|---|---|---|---|
| G1 | 35.7 min | 29.6 min (1.21×) | 13.7 min (2.61×) |
| G7 | 14.7 min | 9.2 min (1.60×) | 3.3 min (4.47×) |
| 19 TSS-assay datasets | 14.3 min | 11.2 min (1.28×) | 6.9 min (2.07×) |
| all 21 | 64.6 min | 49.9 min (1.30×) | 23.8 min (2.71×) |

`357b61d` is the branch head before it was rebased onto `d7ed2cc`. It differs from the current head only in
`d7ed2cc` (the `--debug` GTF writer, not used in these runs) and in the wording of the README, the
`--fast-math` help text and `setup.py`'s extras: `stats_engine` and `calling_engine`'s window tests are the same.

Peak PSS per task (GB), the "Peak memory" line:

| task | hyulab/PINTS#38 (`4bb7289`) | this PR, default | this PR, `--fast-math` |
|---|---|---|---|
| H1_bam_reps_karpas422 | 2.1 | 2.1 | 2.2 |
| H2_bw_caco2 | 1.9 | 2.0 | 2.0 |
| H3_bam_ct_gm12878_grocap | 2.3 | 2.2 | 2.4 |
| H4_bw_liver | 1.8 | 1.8 | 1.9 |
| H5_bw_nochr_caco2r2 | 2.3 | 2.4 | 2.1 |
| H6_bam_reps_bw_a549r2_karpas | 1.6 | 1.9 | 1.7 |
| H7_batch_cerebellum | 1.4 | 1.4 | 1.4 |
| H7_batch_kidney | 2.4 | 2.5 | 2.2 |
| H7_batch_liver2 | 1.7 | 1.9 | 1.9 |
| H7_batch_spleen | 1.9 | 2.0 | 1.8 |
| H7_batch_testis | 2.2 | 2.3 | 2.5 |
| H7_batch_testis_b | 2.2 | 2.4 | 2.0 |
| K562_PROseq_G1 | 19.6 | 23.0 | 24.9 |
| K562_PROseq_G7 | 11.0 | 10.8 | 10.2 |
| T1_bam | 0.3 | 0.5 | 0.5 |
| T1_bam_ct | 0.4 | 0.5 | 0.5 |
| T1_bw | 0.3 | 0.4 | 0.4 |
| T2_bam_k562 | 0.5 | 0.7 | 0.7 |
| T3_bw_gw_a549 | 1.3 | 1.6 | 1.2 |
| T4_bam_reps_hct116 | 1.2 | 1.1 | 1.3 |
| T5_bam_ct_k562_grocap | 0.6 | 0.7 | 0.8 |

## Other numbers in the description

| Number | Source |
|---|---|
| 1.3.0 on G1: 38 min with numba, against 61 min without | [`bench/1.3.0+fast`](bench/1.3.0+fast) `K562_PROseq_G1` (38.2 min); [`1.3.0.n20`](1.3.0.n20) `K562_PROseq_G1.default` (61.0 min) |
| `906502f` alone, 1.41× over 21 (2026-11-28) | [`bench/cee4d02+fast`](bench/cee4d02+fast) (66.4 min) against [`bench/205daef+fast`](bench/205daef+fast) (47.0 min; `205daef` makes the same changes as `906502f`, on `cee4d02`) |
| `906502f` with `--fast-math` against `--fast-math` alone: 47.2 against 47.5 min | [`bench/7e6fb21+fast`](bench/7e6fb21+fast) against [`bench/e59d578+fast.r2`](bench/e59d578+fast.r2) |
| G1 peaks of identical code in hyulab/PINTS#38: 20.6–28.0 GB | see [`PR-memory.md`](PR-memory.md) |
| Default output byte-identical to hyulab/PINTS#38 and `main` | the `.md5` files of `bench/4bb7289+fast.speed19`, `bench/357b61d.speed19`, [`bench/1.3.0+fast`](bench/1.3.0+fast), [`bench/cee4d02+fast`](bench/cee4d02+fast), task for task |
| `--fast-math` output equal to `e59d578`'s | the `.md5` files of `bench/357b61d.speedfm19`, [`bench/e59d578+fast`](bench/e59d578+fast), [`bench/e59d578+fast.r2`](bench/e59d578+fast.r2), [`bench/7e6fb21+fast`](bench/7e6fb21+fast) |
| B10's drift budget on `e637e94`: 57 of 57 pass; p within 1.6e-11, padj within 4.2e-7, Jaccard at least 0.99947, no flips; 35.8 against 17.6 min | [`drift/e637e94`](drift/e637e94): one JSON per dataset and configuration (`compare_pair`'s result, wall times, peak-file md5s); job script [`../slurm/drift.sbatch`](../slurm/drift.sbatch) |

The drift figures (padj within 1.3e-11, Jaccard at least 0.99992) were computed on the peak files of
`357b61d.speed19` and `357b61d.speedfm19`, which are not committed (only their checksums are).
