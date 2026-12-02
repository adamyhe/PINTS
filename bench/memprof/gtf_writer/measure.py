"""peak_bed_to_gtf alone on a full table, memory above its input by phase: python -I measure.py PINTS_SRC GTF.gz OUT

The table is read back from a --debug GTF (here K562 PRO-seq G7's, 12.2M rows) and shuffled."""
import sys, os, time, threading, resource
src, gz, out = sys.argv[1:4]
sys.path.insert(0, src)
import numpy as np, pandas as pd
from pints import io_engine, bed_ops
df = pd.read_csv(gz, sep="\t", header=None, usecols=[0, 3, 4, 6, 8], names=["chromosome", "s", "end", "strand", "attr"])
a = df.pop("attr").str.split("; ", expand=True)
cols = ["name", "reads", "pval", "padj", "mu_0", "pi_0", "mu_1", "pi_1", "ler_1", "ler_2", "ler_3", "summit"]
types = [str, int, float, float, float, float, float, float, int, int, int, int]
for i, (c, t) in enumerate(zip(cols, types)):
    v = a[i].str.split(" ", n=1).str[1].str.rstrip(";")
    df[c] = v if t is str else v.astype(t)
del a
df["start"] = df.pop("s") - 1
df = df.sample(frac=1, random_state=1).reset_index(drop=True)
pl, mn = df[df.strand == "+"].copy(), df[df.strand == "-"].copy()
del df
import gc; gc.collect()
rss = lambda: int(open("/proc/self/statm").read().split()[1]) * os.sysconf("SC_PAGE_SIZE") / 2**30
base = rss(); phase = ["format"]; peaks = {}
def sampler():
    while phase[0] != "done":
        r = rss(); peaks[phase[0]] = max(peaks.get(phase[0], 0), r); time.sleep(0.05)
threading.Thread(target=sampler, daemon=True).start()
if hasattr(bed_ops, "sort_order_codes"):
    _so = bed_ops.sort_order_codes
    def so(*a, **k):
        phase[0] = "sort order"; r = _so(*a, **k); phase[0] = "format+write"; return r
    bed_ops.sort_order_codes = so
_ix = io_engine.index_bed_file
def ix(*a, **k):
    phase[0] = "index"; return _ix(*a, **k)
io_engine.index_bed_file = ix
t0 = time.time(); io_engine.peak_bed_to_gtf(pl, mn, out, version="x"); phase[0] = "done"
print(f"{os.path.basename(src)}: {len(pl) + len(mn)} rows, input {base:.2f} GB, {time.time() - t0:.0f} s")
for k, v in peaks.items(): print(f"   {k:14s} peak {v - base:5.2f} GB above input")
