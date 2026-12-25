"""The tables of the paper as Markdown, computed from the result files (no measured number is typed by hand).
  energy     Table 4   energy profile, variance and bits per segment plan        <- variance/*.json
  profile    Table 5   scan statistics on MSMARCO-10M                            <- 10m/profile.md
  scale      Table 6   QPS at equal recall on the first n MSMARCO vectors        <- scale/, 10m/rq
  speedup    Table 7   speedup at equal recall on MSMARCO-10M                    <- 10m/rq/final
  saqm       Table 8   QPS of SAQ for each of its multipliers, and of ERA        <- saqm/
  e8q        Exp-9 to Exp-12   E8Q against ERA at equal recall                   <- e8q/
  ablation   Figures 5 and 7   QPS of every step relative to the base variant    <- 1m/ladder, 10m/rq/ladder
usage: [RESULTS=logs] python3 scripts/analysis/tables.py [name ...]          (default: all)"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT, frontier, geomean, load, qps_at, rows  # noqa: E402
from summary_e8q import SETS as E8Q_SETS, run as e8q_run, top  # noqa: E402
from summary_scale import BUD, SIZES, load as load_scale, q_of  # noqa: E402
from variance_table import NAMES, mean  # noqa: E402

LEVELS = (0.8, 0.85, 0.9, 0.95, 0.97)
MSMARCO = {"128x5-448x3-448x0": 2, "192x6-384x4-128x2-320x0": 3, "192x8-384x5-256x2-192x0": 4, "128x9-256x7-320x5-192x2-128x0": 5}
PLANS = {"GIST": {"64x8-192x4-256x2-448x0": 2, "64x9-192x6-320x4-256x2-128x0": 4, "64x9-192x7-320x5-320x3-64x0": 5},
         "OpenAI-1536": {"128x6-256x4-576x2-576x0": 2, "128x7-256x5-448x3-448x2-256x0": 3, "192x8-448x5-384x3-512x2": 4},
         "DEEP-256": {"64x6-192x3": 4, "64x7-192x4": 5}, "MSMARCO-1M": MSMARCO, "MSMARCO-10M": MSMARCO}


def table(head, body, align=None):
    print("| " + " | ".join(head) + " |")
    print("|" + "|".join(align or ["---"] * len(head)) + "|")
    for r in body:
        print("| " + " | ".join(str(x) for x in r) + " |")
    print()


def cells_of(path, first):
    """rows of a generated Markdown table whose first cell satisfies `first`"""
    for line in open(path):
        if line.startswith("|"):
            c = [x.strip() for x in line.strip().strip("|").split("|")]
            if first(c[0]):
                yield c


def energy():
    """density ratio, concentration factor F, variance of the uniform one-bit first pass over that of a single rotation
    (measured: mean over two draws of the rotations; predicted), and the bits per vector of the uniform first pass and of
    the first optimal allocation whose variance (mean over the two draws) is not larger"""
    body = []
    for tag, name in NAMES:
        plans = {}
        for r in json.load(open(os.path.join(ROOT, "variance", f"{tag}.json")))["runs"]:
            plans.setdefault(r["plan"], []).append(r)
        for plan, runs in plans.items():
            r0, d = runs[0], [x[0] for x in runs[0]["coded"]]
            rms = [math.sqrt(x) for x in r0["ms_w"]]
            dens = [w / x for w, x in zip(rms, d)]
            F = r0["DC"] * sum(w * w / x for w, x in zip(rms, d)) / sum(rms) ** 2
            pred = (r0["DC"] - 1) * sum(w * w / (x - 1) for w, x in zip(rms, d)) / r0["ms_wg"]
            ratio, mse = [], {}
            for r in runs:
                pt = {(x["design"], x["label"]): x for x in r["points"]}
                unif = pt["uniform", "sign 1"]["mse"]
                ratio.append(unif / pt["global", "sign 1"]["mse"])
                for x in r["points"]:
                    if x["design"] == "optimal" or x is pt["uniform", "sign 1"]:
                        mse.setdefault((x["design"], x["bits"]), []).append(x["mse"])
            bits = min(b for (design, b), v in mse.items() if design == "optimal" and mean(v) <= mean(mse["uniform", r0["DC"]]))
            body.append((name, f"B{PLANS[name][plan]}", f"`{plan}`", f"{max(dens) / min(dens):.1f}", f"{F:.2f}", f"{mean(ratio):.2f}", f"{pred:.2f}",
                         r0["DC"], bits, f"**{r0['DC'] / bits:.2f}x**"))
    table(["dataset", "B", "segments (dimensions x bits)", "density ratio", "F", "variance ratio, measured", "predicted",
           "bits, uniform", "bits, optimal", "saved"], body)


# segments and sketch bits of the selected configurations on MSMARCO-10M
SEG10 = {"B2": (128, 448), "B3": (192, 384, 128), "B4": (192, 384, 256), "B5": (128, 256, 320, 192)}
M10 = {"B2": 64, "B3": 64, "B4": 64, "B5": 96}


def profile():
    """k = 10, nprobe = 384: blocks skipped at stage 0, code bits read per scanned vector (Definition of the cost, from the
    block counters), refined vectors and first-pass cycles per query"""
    got = {}
    for c in cells_of(os.path.join(ROOT, "10m", "profile.md"), lambda x: x in SEG10):
        if len(c) > 10 and c[1] == "384":
            skip, d = [float(x.strip(" %")) / 100 for x in c[4].split("/")], SEG10[c[0]]
            left, bits = 1.0, d[0] + (M10[c[0]] if c[2] == "era" else 0)
            for i, x in enumerate(d[1:]):
                left -= skip[i] if i < len(skip) else 0
                bits += left * x
            got[c[0], c[2]] = (f"{100 * skip[0]:.1f}", f"{bits:.0f}", c[6], f"{float(c[8]) + float(c[9]):.1f}")
    body = [[b] + [x for u, e in zip(got[b, "uni"], got[b, "era"]) for x in (u, f"**{e}**")] for b in SEG10]
    table(["B", "blocks skipped at stage 0 (%): base", "ERA", "code bits read per vector: base", "ERA", "refined vectors per query: base",
           "ERA", "first pass (10^6 cycles per query): base", "ERA"], body)


def below(rs):
    """bound for a recall that a run does not reach: its QPS at the largest nprobe (the QPS falls with nprobe, checked)"""
    q = [float(r["qps"]) for r in sorted(rs, key=lambda r: int(r["nprobe"]))]
    assert all(b < a for a, b in zip(q, q[1:])), "the QPS does not fall with nprobe"
    return q[-1]


def scale(recalls=(0.9, 0.95)):
    names = (("ours", "ERA"), ("saq", "SAQ"), ("lib", "Lib."), ("caq", "CAQ"))
    body = []
    for tag, lab in SIZES:
        for b in sorted(BUD):
            arms = {k: load_scale(os.path.join(ROOT, "scale"), os.path.join(ROOT, "10m"), tag, b, k) for k in (10, 100)}
            row = [lab, f"B{b}"]
            for k in (10, 100):
                for t in recalls:
                    q = q_of(arms[k], t)
                    top = max((q[m] for m, _ in names if q[m] is not None), default=None)
                    for m, _ in names:
                        v = q[m]
                        row.append(f"<{below(arms[k][m][1]):.0f}" if v is None else f"**{v:.0f}**" if v >= top * 0.995 else f"{v:.0f}")
            body.append(row)
    table(["n", "B"] + [f"{lab}<br>k={k}, {t}" for k in (10, 100) for t in recalls for _, lab in names], body)


def speedup():
    """geometric mean of the QPS ratios at equal recall over the levels 0.8, 0.85, 0.9, 0.95, 0.97 that both methods reach"""
    val, every = {}, {}
    for thr, part in ((1, ""), (16, "_mt16")):
        for k in (10, 100):
            arms = {t: frontier(r) for t, r in load(os.path.join(ROOT, "10m", "rq", "final", f"msmarco10m_rq{part}_k{k}")).items()}
            for b in (2, 3, 4, 5):
                for den, tag in (("saq", f"saq_b{b}"), ("lib", f"lib_{b}bit")):
                    q = [(qps_at(arms[f"ours_b{b}"], t), qps_at(arms[tag], t)) for t in LEVELS]
                    v = [x / y for x, y in q if x and y]
                    val[thr, k, b, den] = geomean(v)
                    every.setdefault((thr, den), []).extend(v)
    ours, saq = {2: 298, 3: 436, 4: 564, 5: 706}, {2: 300, 3: 444, 4: 572, 5: 708}
    cols = [(thr, den, k) for thr in (1, 16) for den in ("saq", "lib") for k in (10, 100)]
    body = [[f"B{b} ({ours[b]} / {saq[b]})"] + [f"{val[thr, k, b, den]:.2f}x" for thr, den, k in cols] for b in (2, 3, 4, 5)]
    body.append(["**all budgets and k**"] + [f"**{geomean(every[thr, den]):.2f}x**" if k == 10 else f"({min(every[thr, den]):.2f} to {max(every[thr, den]):.2f})"
                                            for thr, den, k in cols])
    table(["budget (bytes, ERA / SAQ)"] + [f"over {'SAQ' if den == 'saq' else 'RaBitQ-Library'}<br>{thr} thread{'s' if thr > 1 else ''}, k={k}"
                                          for thr, den, k in cols], body)


SAQM = [("GIST", "gist", "gist1m", 4), ("OpenAI-1536", "openai", "openai1536", 3), ("DEEP-256", "deep256", "deep256", 4),
        ("MSMARCO-1M", "msmarco1m", "msmarco1m", 4), ("MSMARCO-1.25M", "1250k", "msmarco1250k_rq", 4),
        ("MSMARCO-2.5M", "2500k", "msmarco2500k_rq", 4), ("MSMARCO-5M", "5m", "msmarco5m_rq", 4),
        ("MSMARCO-10M", "10m_rq", "msmarco10m_rq", 4), ("MSMARCO-10M, held-out", "10m_ho", "msmarco10m", 4)]
GRID = (2, 3, 4, 6, 8, 12)


def saqm(k=10, recalls=(0.9, 0.95)):
    """all arms of a row ran in one process on the report queries"""
    body, ratio = [], []
    for lab, tag, pre, b in SAQM:
        arms = load(os.path.join(ROOT, "saqm", tag, f"{pre}_k{k}"))
        row = [lab, f"B{b}"]
        for t in recalls:
            q = {a: qps_at(frontier(r), t) for a, r in arms.items()}
            row += [f"<{below(arms[f'saq_b{b}_m{m}']):.0f}" if q[f"saq_b{b}_m{m}"] is None else f"{q[f'saq_b{b}_m{m}']:.0f}" for m in GRID]
            row.append(f"**{q[f'ours_b{b}']:.0f}**")
            ratio.append(q[f"ours_b{b}"] / max(v for a, v in q.items() if v and a.startswith("saq")))
        body.append(row)
    table(["dataset", "B"] + [f"{x}<br>recall {t}" for t in recalls for x in [f"SAQ m={m}" for m in GRID] + ["ERA"]], body)
    print(f"ERA over SAQ with its fastest m: {min(ratio):.2f}x to {max(ratio):.2f}x (k = {k}).\n")


def e8q():
    """E8Q has one configuration for all budgets.  Per dataset and k: the highest recall over the nprobe sweep and ERA / E8Q at
    equal recall, over the budgets of ERA in the same process (several budgets: the range)"""
    span = lambda v, f: f % v[0] if len(v) == 1 or f % min(v) == f % max(v) else (f + " to " + f) % (min(v), max(v))  # noqa: E731
    body, faster, slower, alone = [], [], [], 0
    for ds, name, _ in E8Q_SETS:
        for k in (10, 100):
            arms, _ = e8q_run(ds, k)
            fe, ours = frontier(arms["e8q_b1"]), sorted(t for t in arms if t.startswith("ours_b"))
            row = [name, k, "%.0f" % float(arms["e8q_b1"][0]["bytes_per_vector"]), "%.3f" % top(arms["e8q_b1"])[0],
                   "B2" if ours == ["ours_b2"] else f"{ours[0][-2:].upper()} to {ours[-1][-2:].upper()}", span([top(arms[t])[0] for t in ours], "%.3f")]
            for t in LEVELS:
                e, o = qps_at(fe, t), [qps_at(frontier(arms[x]), t) for x in ours]
                o = [x for x in o if x]
                if e:
                    r = [x / e for x in o]
                    faster += [x for x in r if x >= 1]
                    slower += [(x, name, t) for x in r if x < 1]
                    assert len(r) == len(ours), "E8Q reaches a level that ERA does not"
                    cell = span(r, "%.2fx")
                else:
                    alone += len(o)
                    cell = "only ERA" if o else "none"
                if t <= 0.9:
                    row.append(cell)
            body.append(row)
    table(["dataset", "k", "E8Q: bytes", "highest recall", "ERA: budgets", "highest recall"] + [f"ERA / E8Q<br>at recall {t}" for t in LEVELS if t <= 0.9], body)
    print(f"Over all budgets of the table and the recall levels 0.8 to 0.97, one thread: ERA alone reaches the recall in {alone} cells, ERA is faster in "
          f"{len(faster)}, and E8Q is faster in {len(slower)}, by at most {100 / min(slower)[0] - 100:.0f}%.")


STEPS = [("a0_saq", "base"), ("a1_pool", "+pooled bound"), ("a2_lead", "+lead planes"), ("a3_sketch", "+tail sketch"),
         ("a4_code", "+simplex code"), ("a5_fp16", "+fp16 factors = ERA")]


def ablation():
    """QPS relative to the base variant at equal recall; one component is added per step; all variants in one process.
    n/a: the step is not part of the selected configuration"""
    sets = [("GIST", "1m/ladder/gist1m", 4), ("OpenAI-1536", "1m/ladder/openai1536", 3), ("DEEP-256", "1m/ladder/deep256", 5),
            ("MSMARCO-1M", "1m/ladder/msmarco1m", 4)] + [("MSMARCO-10M", "10m/rq/ladder/msmarco10m_rq", b) for b in (2, 3, 4, 5)]
    body = []
    for lab, pre, b in sets:
        for k in (10, 100):
            arms = load(os.path.join(ROOT, f"{pre}_k{k}"))
            fr = {s: frontier(arms[f"lad_b{b}_{s}"]) for s, _ in STEPS if f"lad_b{b}_{s}" in arms}
            for t in (0.9, 0.95, 0.97):
                q = {s: qps_at(f, t) for s, f in fr.items()}
                if q["a0_saq"]:
                    body.append([lab, f"B{b}", k, t] + ["n/a" if s not in q else f"{q[s] / q['a0_saq']:.2f}" for s, _ in STEPS])
    table(["dataset", "B", "k", "recall"] + [n for _, n in STEPS], body)


ALL = {"energy": energy, "profile": profile, "scale": scale, "speedup": speedup, "saqm": saqm, "ablation": ablation, "e8q": e8q}

if __name__ == "__main__":
    for name in sys.argv[1:] or ALL:
        print(f"### {name}\n")
        ALL[name]()
