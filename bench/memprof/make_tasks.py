#!/usr/bin/env python
"""Write the benchmark task list (one PINTS run per line: label, then arguments) for slurm/tasks.sbatch.

    python bench/memprof/make_tasks.py MANIFEST.json BIGWIG_DIR OUT.tsv

MANIFEST.json is bench/fetch_data.py's manifest (the 19 datasets of the earlier PRs; arguments as bench/bench.py's
build_args, default configuration). BIGWIG_DIR holds <lib>.pl.bw / <lib>.mn.bw for K562_PROseq_G1 and _G7.
Longest runs first."""
import json
import sys

manifest, bwdir, out = sys.argv[1:4]
tasks = []
for lib in ("K562_PROseq_G1", "K562_PROseq_G7"):
    tasks.append((lib, ["--bw-pl", f"{bwdir}/{lib}.pl.bw", "--bw-mn", f"{bwdir}/{lib}.mn.bw", "--exp-type", "PROseq",
                        "--chromosome-start-with", "chr", "-f", "chrM", "_", "EBV"]))
order = ["H3", "H1", "T5", "H6", "T4", "T2"]  # BAM inputs (slowest) first, then bigWigs
ds = json.load(open(manifest))["datasets"]
for did in sorted(ds, key=lambda d: (next((i for i, p in enumerate(order) if d.startswith(p)), len(order)), d)):
    d = ds[did]
    if d.get("bam"):
        args = ["--bam-file"] + d["bam"] + ["--exp-type", d.get("exp_type", "PROcap")]
    else:
        args = ["--bw-pl"] + d["bw_pl"] + ["--bw-mn"] + d["bw_mn"]
    if d.get("ct_bam"):
        args += ["--ct-bam"] + d["ct_bam"]
    tasks.append((did, args + d.get("extra_args", [])))
with open(out, "w") as fh:
    for label, args in tasks:
        assert not any(" " in a or "\t" in a for a in args), label
        fh.write(label + "\t" + " ".join(args) + "\n")
print(f"{len(tasks)} tasks -> {out}")
