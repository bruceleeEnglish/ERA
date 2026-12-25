"""E8Q against ERA (scripts/run/e8q.sh -> <results>/e8q/<dataset>/final), for every dataset that has been run:
  1. bytes per vector and highest recall over the nprobe sweep: E8Q, RaBitQ-Library at one bit, ERA at every budget
  2. QPS at equal recall (curves.py), also below the levels of the paper, and ERA / E8Q
  3. a check of the arm: recall of E8Q and of RaBitQ-Library at one bit per dimension at equal nprobe
  4. how the runs compare with the main runs: QPS of ERA here / there at the recall levels of the paper
  5. where E8Q reaches a recall level of the paper: its QPS next to every method of the main run at each budget
  6. noise: the largest ratio of the slowest to the fastest round of any point
"-" = the recall is not reached in the nprobe sweep.
A process in final_repeat replaces the first run in every table.  The rule was fixed before most datasets were seen: a process is
repeated once if the QPS of ERA differs by more than 5% from the main run (table 4, geometric mean).
usage: [RESULTS=logs] python3 scripts/analysis/summary_e8q.py > summary.md"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT, frontier, geomean, load, qps_at  # noqa: E402

# folder of the dataset, name, folder of the main runs
SETS = [("msmarco10m_rq", "MSMARCO-10M, TREC queries", "10m/rq"), ("msmarco10m", "MSMARCO-10M, held-out passages", "10m/ho"),
        ("msmarco1250k_rq", "MSMARCO-1.25M", "scale/1250k"), ("msmarco2500k_rq", "MSMARCO-2.5M", "scale/2500k"),
        ("msmarco5m_rq", "MSMARCO-5M", "scale/5m"), ("gist1m", "GIST", "1m/gist1m"), ("openai1536", "OpenAI-1536", "1m/openai1536"),
        ("deep256", "DEEP-256", "1m/deep256"), ("deep10m", "DEEP-96", "1m/deep10m"), ("msmarco1m", "MSMARCO-1M", "1m/msmarco1m")]
LOW, PAPER = (0.4, 0.5, 0.6, 0.7), (0.8, 0.85, 0.9, 0.95, 0.97)


def run(ds, k, part=""):
    """({arm tag: rows}, repeated?) of one E8Q process"""
    a, b = (load(os.path.join(ROOT, "e8q", ds, f, f"{ds}{part}_k{k}")) for f in ("final", "final_repeat"))
    return (b, True) if b else (a, False)


def main_run(base, ds, k, part=""):
    """all arms of the main run; a budget of final_edge (MSMARCO-10M, held-out passages) replaces that of final, as in the paper"""
    arms, edge = (load(os.path.join(ROOT, base, f, f"{ds}{part}_k{k}")) for f in ("final", "final_edge"))
    for t in list(arms):
        b = re.search(r"b(\d)$|_(\d)bit$", t)
        if b and f"ours_b{b.group(1) or b.group(2)}" in edge:
            arms[t] = edge.get(t, arms[t])
    return arms


def top(rs):
    """(highest recall, smallest nprobe that reaches it)"""
    best = max(rs, key=lambda x: (float(x["recall"]), -int(x["nprobe"])))
    return float(best["recall"]), int(best["nprobe"])


def num(x):
    return "-" if x is None else f"{x:.0f}"


def table(head, body):
    print("| " + " | ".join(head) + " |\n|" + "---|" * len(head))
    for r in body:
        print("| " + " | ".join(str(x) for x in r) + " |")
    print()


def main():
    runs = []
    for ds, name, base in SETS:
        for part in ("", "_mt16"):
            for k in (10, 100):
                a, again = run(ds, k, part)
                if "e8q_b1" in a:
                    runs.append((ds, name + (", 16 threads" if part else "") + (" (repeated)" if again else ""), base, part, k, a))
    if not runs:
        sys.exit("no E8Q runs")
    ours = sorted({t for r in runs for t in r[5] if re.match(r"ours_b\d$", t)})
    label = {t: f"ERA B{t[-1]}" for t in ours}

    print("## 1. Bytes per vector and highest recall over the nprobe sweep (at nprobe)\n")
    body = []
    for _, name, _, _, k, a in runs:
        def cell(t):
            return "" if t not in a else f"{float(a[t][0]['bytes_per_vector']):.0f} B: {top(a[t])[0]:.4f} ({top(a[t])[1]})"
        body.append([name, k, cell("e8q_b1"), cell("lib_1bit")] + [cell(t) for t in ours])
    table(["dataset", "k", "E8Q", "RaBitQ-Library, 1 bit"] + [label[t] for t in ours], body)

    print("## 2. QPS at equal recall, and ERA / E8Q\n")
    body, levels = [], LOW + PAPER
    for _, name, _, _, k, a in runs:
        fr = {t: frontier(a[t]) for t in a}
        for i, t in enumerate(levels):
            e = qps_at(fr["e8q_b1"], t)
            if e is None and i and qps_at(fr["e8q_b1"], levels[i - 1]) is None:
                continue        # one row beyond the highest level that E8Q reaches is enough
            o = {x: qps_at(fr[x], t) for x in ours if x in fr}
            body.append([name, k, t, num(e)] + ["" if x not in o else num(o[x]) + ("" if e is None or o[x] is None else f" ({o[x] / e:.2f}x)") for x in ours])
    table(["dataset", "k", "recall", "E8Q"] + [label[t] for t in ours], body)

    print("## 3. Recall at equal nprobe, E8Q / RaBitQ-Library at one bit per dimension\n")
    body = []
    for _, name, _, _, k, a in runs:
        if "lib_1bit" in a:
            lib, e = ({int(r["nprobe"]): float(r["recall"]) for r in a[t]} for t in ("lib_1bit", "e8q_b1"))
            d = [e[p] - lib[p] for p in lib]
            body.append([name, k] + [f"{e[p]:.4f} / {lib[p]:.4f}" for p in (8, 32, 128, max(lib))] + [f"{min(d):+.4f} to {max(d):+.4f}"])
    if body:
        table(["dataset", "k", "nprobe 8", "32", "128", "largest", "difference over all nprobe"], body)

    print("## 4. QPS of ERA in these runs / in the main runs, recall 0.8 to 0.97\n")
    body, every = [], []
    for ds, name, base, part, k, a in runs:
        p = main_run(base, ds, k, part)
        for x in ours:
            if x in a and x in p:
                q = [(qps_at(frontier(a[x]), t), qps_at(frontier(p[x]), t)) for t in PAPER]
                q = [u / v for u, v in q if u and v]
                same = [r["recall"] for r in a[x]] == [r["recall"] for r in p[x]]
                if q:
                    every += q
                    body.append([name, k, label[x], f"{min(q):.3f} to {max(q):.3f}", f"{geomean(q):.3f}", "yes" if same else "no"])
    if body:
        table(["dataset", "k", "arm", "range", "geometric mean", "same recall at every nprobe"], body)
        print(f"All: {min(every):.3f} to {max(every):.3f}, geometric mean {geomean(every):.3f}.\n")

    print("## 5. Recall levels of the paper that E8Q reaches: its QPS next to the methods of the main run\n")
    body = []
    for ds, name, base, part, k, a in runs:
        p, fe = main_run(base, ds, k, part), frontier(a["e8q_b1"])
        for t in PAPER:
            e = qps_at(fe, t)
            for x in sorted(y for y in p if re.match(r"ours_b\d$", y)) if e else ():
                b = x[-1]
                body.append([name, k, t, f"B{b}", num(e)] + [num(qps_at(frontier(p[y]), t)) if y in p else "-"
                                                             for y in (x, f"saq_b{b}", f"caq_b{b}", f"lib_{b}bit")])
    table(["dataset", "k", "recall", "budget", "E8Q (these runs)", "ERA", "SAQ", "CAQ", "RaBitQ-Library"], body)

    print("## 6. Slowest / fastest round of a point (largest over the arms and nprobe values of a run)\n")
    table(["dataset", "k", "largest", "points above 1.05"],
          [[name, k, f"{max(v):.3f}", f"{sum(x > 1.05 for x in v)} of {len(v)}"] for _, name, _, _, k, a in runs
           for v in [[float(r["time_max_s"]) / float(r["time_min_s"]) for rs in a.values() for r in rs]]])


if __name__ == "__main__":
    main()
