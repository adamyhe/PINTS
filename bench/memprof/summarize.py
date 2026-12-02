"""Print the tables of the PR summaries from the results folders: python summarize.py [memory|speed]

Peak is peak_pss_gb and time is wall_s from each task's .mem.json; nothing else goes into the numbers."""
import glob, json, os, sys

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")


def load(folder):
    out = {}
    for f in sorted(glob.glob(os.path.join(HERE, folder, "*.mem.json"))):
        j = json.load(open(f))
        out[os.path.basename(f)[:-len(".mem.json")]] = (j["peak_pss_gb"], j["wall_s"] / 60)
    return out


def memory():
    cols = [("1.2.31", "1.2.31", "1.2.31"), ("main (1.3.0)", "1.3.0.n20", "1.3.0.n20"),
            ("this PR", "4bb7289.n19", "d7ed2cc.n19")]  # (header, folder for default, folder for --debug)
    data = {f: load(f) for _, a, b in cols for f in (a, b)}
    print("| task | " + " | ".join(f"{h} (`{a}`" + (f", `{b}` for --debug)" if a != b else ")") for h, a, b in cols) + " |")
    print("|---" * (len(cols) + 1) + "|")
    for lib in ("K562_PROseq_G1", "K562_PROseq_G7", "K562_PROcap"):
        for opt in ("debug", "default"):
            cells = []
            for _, a, b in cols:
                p, t = data[b if opt == "debug" else a][f"{lib}.{opt}"]
                cells.append(f"{p:.1f} GB, {t:.1f} min")
            print(f"| {lib}.{opt} | " + " | ".join(cells) + " |")


def speed():
    folders = [("#24 (`4bb7289`)", "bench/4bb7289+fast.speed19"), ("this PR, default", "bench/357b61d.speed19"),
               ("this PR, `--fast-math`", "bench/357b61d.speedfm19")]
    data = [load(f) for _, f in folders]
    groups = {"G1": lambda n: n == "K562_PROseq_G1", "G7": lambda n: n == "K562_PROseq_G7",
              "19 TSS-assay datasets": lambda n: not n.startswith("K562_PROseq"), "all 21": lambda n: True}
    print("| | " + " | ".join(f"{h}<br>`results/{f}`" for h, f in folders) + " |")
    print("|---" * (len(folders) + 1) + "|")
    for g, keep in groups.items():
        sums = [sum(t for n, (_, t) in d.items() if keep(n)) for d in data]
        print(f"| {g} | " + " | ".join(f"{s:.1f} min" + (f" ({sums[0] / s:.2f}×)" if i else "")
                                         for i, s in enumerate(sums)) + " |")
    print("\nPeak PSS per task (GB):\n")
    print("| task | " + " | ".join(h for h, _ in folders) + " |")
    print("|---" * (len(folders) + 1) + "|")
    for n in sorted(data[0]):
        print(f"| {n} | " + " | ".join(f"{d[n][0]:.1f}" for d in data) + " |")


if __name__ == "__main__":
    {"memory": memory, "speed": speed}[sys.argv[1] if len(sys.argv) > 1 else "memory"]()
