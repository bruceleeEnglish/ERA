"""Almost every measured number that the text of the paper quotes, recomputed from the result files, one block per experiment.
QPS ratios are taken at equal recall (curves.py) over the levels 0.8, 0.85, 0.9, 0.95, 0.97 that both methods reach.
usage: [RESULTS=logs] python3 scripts/analysis/text_numbers.py [exp1 exp9 ...]          (default: all blocks)"""
import json, math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT, frontier, geomean, load, qps_at, rows  # noqa: E402
import numpy as np  # noqa: E402

B, T, K = (2, 3, 4, 5), (0.8, 0.85, 0.9, 0.95, 0.97), (10, 100)
C_SIGN, C_SIMPLEX, C_CROSS = math.pi / 2, 1.2024, 1.2577
KAPPA = {1: math.pi / 2 - 1, 2: 0.131, 3: 0.0355, 4: 0.0100}         # variance factors of 1 to 4 planes of the grid code
RQ = os.path.join(ROOT, "10m", "rq")


def rng(v, f="%.2f"):
    return (f + " to " + f) % (min(v), max(v))


def mean(v):
    return sum(v) / len(v)


_cache = {}


def arms(folder):
    """{arm tag: (rows, frontier)} of a result folder"""
    if folder not in _cache:
        _cache[folder] = {t: (r, frontier(r)) for t, r in load(folder).items()}
    return _cache[folder]


def ratios(folder, num, den, levels=T, folder_den=None):
    """{recall level: QPS of arm num / QPS of arm den} where both reach the level"""
    x, y = arms(folder).get(num), arms(folder_den or folder).get(den)
    if x is None or y is None:
        return {}
    q = {t: (qps_at(x[1], t), qps_at(y[1], t)) for t in levels}
    return {t: a / b for t, (a, b) in q.items() if a and b}


def values(dicts, keep=lambda t: True):
    return [v for d in dicts for t, v in d.items() if keep(t)]


def top(folder, tag):
    return arms(folder)[tag][1][-1][0]


def at_nprobe(folder, tag, n):
    return next(r for r in arms(folder)[tag][0] if int(r["nprobe"]) == n)


# ---------------------------------------------------------------- the first pass: theory against measurement
FILES = ("gist", "openai", "deep256", "msmarco1m_b23", "msmarco1m", "msmarco10m")
STAGE0 = {"gist": (("B2", 2, 64), ("B4", 3, 96), None), "openai": (("B2", 1, 128), ("B3", 1, 96), None),
          "msmarco1m": (("B4", 1, 128), None), "msmarco10m": (("B2", 1, 64), ("B3", 1, 64), ("B4", 1, 64), ("B5", 1, 96))}


def plan_runs(tag):
    plans = {}
    for r in json.load(open(os.path.join(ROOT, "variance", tag + ".json")))["runs"]:
        plans.setdefault(r["plan"], []).append(r)
    return plans


def points(run, design):
    return [p for p in run["points"] if p["design"] == design]


def exp2():
    print("\n[Exp-1, Exp-2, Figure 1(b)] variance of the first-pass estimate relative to one rotation read at the same number of bits\n"
          "  (measured, mean of two draws of the rotations), and the bits that the optimal allocation needs")
    out, dev, keys, pairs = [], [], set(), []
    for tag in FILES:
        j = json.load(open(os.path.join(ROOT, "variance", tag + ".json")))
        pairs.append(j["pairs"])
        for plan, runs in plan_runs(tag).items():
            loss, gain, ratio_model, used, unif, opts = [], [], [], 0, {"mse": [], "model": []}, {}
            for r in runs:
                dc, d = r["DC"], [x[0] for x in r["coded"]]
                g, u = (next(p for p in points(r, x) if p["bits"] == dc) for x in ("global", "uniform"))
                opt = sorted(points(r, "optimal"), key=lambda p: p["bits"])
                o = max((p for p in opt if p["bits"] <= dc), key=lambda p: p["bits"])
                loss.append(u["mse"] / g["mse"]); gain.append(o["mse"] / g["mse"]); used = o["bits"]
                for x in ("mse", "model"):      # the bits at equal variance use the mean variance of the two draws
                    unif[x].append(u[x])
                    for p in opt:
                        opts.setdefault((x, p["bits"]), []).append(p[x])
                pred = (dc - 1) * sum(w / (x - 1) for w, x in zip(r["ms_w"], d)) / r["ms_wg"]
                ratio_model.append(loss[-1] / pred)
                for p in r["points"]:
                    key = (tag[:9], tuple(d), r["seed"], p["design"], p["label"], p["bits"])
                    if key not in keys:         # the plans of DEEP-256 at B4 and B5 have the same segments
                        keys.add(key); dev.append(p["mse"] / p["lemma"] - 1)
            need = {x: min(b for (y, b), v in opts.items() if y == x and mean(v) <= mean(unif[x])) for x in unif}
            w = [math.sqrt(x) for x in runs[0]["ms_w"]]
            dens = [x / y for x, y in zip(w, d)]
            F = dc * sum(x * x / y for x, y in zip(w, d)) / sum(w) ** 2
            out.append((F, tag, plan, mean(loss), mean(gain), used, dc, max(dens) / min(dens), mean(ratio_model),
                        dc / need["mse"], [need["mse"] / need["model"]], sum(w) ** 2 / runs[0]["ms_wg"]))
    for F, tag, plan, l, g, u, dc, dr, *_ in sorted(out):
        print("  F %.2f  density ratio %5.1f  %-13s %-30s one-bit rule %.2f, optimal allocation %.3f (%d of %d bits)" % (F, dr, tag, plan, l, g, u, dc))
    print("  %d plans, %s pairs: density ratio %s, F %s, (W/w_g)^2 %s" % (len(out), rng(pairs, "%d"), rng([x[7] for x in out], "%.1f"),
                                                                        rng([x[0] for x in out]), rng([x[11] for x in out], "%.3f")))
    print("  one-bit rule %s, optimal allocation %s" % (rng([x[3] for x in out]), rng([x[4] for x in out])))
    print("  loss measured / predicted %s; bits saved %s; measured / predicted bits %s" % (
        rng([x[8] for x in out], "%.3f"), rng([x[9] for x in out]), rng([q for x in out for q in x[10]], "%.3f")))
    print("  %d distinct measurements against the error law: %.0f%% within 2%%, %.0f%% within 5%%, extremes %+.1f%% and %+.1f%%" % (
        len(dev), 100 * mean([abs(x) <= .02 for x in dev]), 100 * mean([abs(x) <= .05 for x in dev]), 100 * min(dev), 100 * max(dev)))
    stored_planes()
    stage0()


def exact_code(x, b):
    """b-bit grid code of the unit vector x (levels 0 .. 2^b - 1) with the largest cosine, found over all break points of the scale"""
    n, d, a = 2 ** (b - 1), len(x), np.abs(x)
    bp = np.concatenate([j / a for j in range(1, n)])
    order = np.argsort(bp, kind="stable")
    idx, lev = np.tile(np.arange(d), n - 1)[order], np.repeat(np.arange(1, n), d)[order]
    ip = .5 * a.sum() + np.concatenate([[0], np.cumsum(a[idx])])
    nn = .25 * d + np.concatenate([[0], np.cumsum(2.0 * lev)])
    m = np.bincount(idx[:int((ip * ip / nn).argmax())], minlength=d)
    return np.where(x >= 0, m + n, n - 1 - m)


def stored_planes(trials=400):
    """the allocation re-optimized when 2 to 4 planes of a segment are the top planes of its stored code (no separate code)"""
    g, cache, extra, val = np.random.default_rng(3), {}, [], []

    def factors(d, b):
        if (d, b) not in cache:
            acc = {L: [] for L in range(2, min(b, 4) + 1)}
            for _ in range(trials):
                x = g.standard_normal(d); x /= np.linalg.norm(x); code = exact_code(x, b)
                for L in acc:
                    q = (code >> (b - L)) - (2 ** L - 1) / 2
                    acc[L].append(q @ q / (q @ x) ** 2 - 1)
            cache[d, b] = {L: mean(v) for L, v in acc.items()}
        return cache[d, b]
    for tag in FILES:
        for runs in plan_runs(tag).values():
            r = runs[0]; dc = r["DC"]
            p = max((q for q in points(r, "optimal") if q["bits"] <= dc), key=lambda q: q["bits"])
            extra.append(sum(int(L) * int(d) / 8 for L, d in re.findall(r"grid:(\d+)/(\d+)", str(p))))
            best = None
            for m2, (d, b) in zip(r["ms_w"], r["coded"]):
                opts = [(i, m2 * (C_SIGN * d / i - 1) / (d - 1)) for i in range(1, min(d, dc) + 1)]
                opts += [(L * d, m2 * k / (d - 1)) for L, k in factors(d, b).items() if L * d <= dc]
                best = knapsack(best, opts, dc)
            val.append(best[dc] / (r["ms_wg"] * KAPPA[1] / (dc - 1)))
    print("  separate plane codes of the optimal allocation: %s bytes per vector; re-optimized for the planes of the stored codes,\n"
          "  the model predicts %s times the variance of a single rotation" % (rng(extra, "%.0f"), rng(val)))


def knapsack(prev, opts, budget):
    """best variance for every budget 0..budget after one more part with the options (bits, variance)"""
    cur = np.full(budget + 1, 1e18)
    for i, v in opts:
        cur[i:] = np.minimum(cur[i:], v if prev is None else prev[:budget + 1 - i] + v)
    return cur


def stage0():
    prefix, over, glob, tail, rel = [], [], [], [], []
    for tag, sel in STAGE0.items():
        for s, runs in zip(sel, plan_runs(tag).values()):
            if s is None:
                continue
            b, L, M = s; r = runs[0]; dc, d, ms = r["DC"], [c[0] for c in r["coded"]], r["ms_w"]
            R = d[0] * L + M
            era = mean([next(p["mse"] for p in points(x, "era") if p["label"] == "L%d simplex %d" % (L, M)) for x in runs])
            model = next(p["model"] for p in points(r, "era") if p["label"] == "L%d simplex %d" % (L, M))
            unif = mean([next(p["mse"] for p in points(x, "uniform") if p["bits"] == dc) for x in runs])
            rel.append("%s %s %d of %d bits, %.2f" % (tag, b, R, dc, era / unif))

            def K(dim, bits):       # the best sub-bit code at this rate
                return min([C_SIGN * dim / bits - 1] + [C_SIMPLEX * dim / bits - 1] * (4 * bits <= dim) + [C_CROSS * dim / bits - 1] * (2 * bits <= dim))
            glob.append(r["ms_wg"] * K(dc, R) / (dc - 1) / era)
            lead, h = KAPPA[L] * ms[0] / (d[0] - 1), None
            for m2, x in zip(ms[1:], d[1:]):
                h = knapsack(h, [(i, m2 * K(x, 4 * i) / (x - 1)) for i in range(1, min(x, M) // 4 + 1)], M // 4)
            tail.append((r["ms_WT"] * K(sum(d[1:]), M) / (sum(d[1:]) - 1) + lead) / (h[-1] + lead))
            if tag == "msmarco10m":
                prefix += [1 - next(p["mse"] for p in points(x, "era") if p["label"] == "L%d simplex %d" % (L, M))
                           / (x["ms_wg"] * (C_SIGN * dc / R - 1) / (dc - 1)) for x in runs]
                best = None
                for m2, x in zip(ms, d):
                    o = [(i, m2 * min([C_SIGN * x / i - 1] + [C_SIMPLEX * x / i - 1] * (4 * i <= x)) / (x - 1)) for i in range(1, min(x, R) + 1)]
                    best = knapsack(best, o + [(l * x, m2 * KAPPA[l] / (x - 1)) for l in (2, 3, 4) if l * x <= R], R)
                over.append(model / best[R] - 1)
    print("  stage 0 of ERA relative to the uniform one-bit first pass: " + "; ".join(rel))
    print("  on MSMARCO-10M: %.0f%% to %.0f%% below a sign prefix of as many bits after a single rotation; at most %.1f%% above the optimal allocation"
          % (100 * min(prefix), 100 * max(prefix), 100 * max(over)))
    print("  one sketch of the whole vector: %s times the variance of stage 0; one tail rotation instead of one per segment: at most +%.1f%%"
          % (rng(glob), 100 * max(tail) - 100))


def exp3():
    print("\n[Exp-3, Figure 4] sketch codes on real data: tan^2 measured / predicted, standard deviation and exceedance of the scaled errors")
    r, s, p, n = [], [], [], 0
    for f in sorted(os.listdir(os.path.join(ROOT, "codes"))):
        for line in open(os.path.join(ROOT, "codes", f)):
            m = re.match(r"\s*\d+\s+(sign|cp|simplex)\s+\d+\s+[\d.]+ /\s+[\d.]+ \(([\d.]+)\)\s+([\d.]+)\s+([\d.]+)%", line)
            if m:
                r.append(float(m.group(2))); s.append(float(m.group(3))); p.append(float(m.group(4))); n += 1
    print("  %d sketches: ratio %s, standard deviation %s, P(error > 1.9 sigma) %s %% (Gaussian tail 2.87 %%)" % (n, rng(r, "%.3f"), rng(s, "%.3f"), rng(p)))
    k = []
    for runs in plan_runs("gist").values():
        for run in runs:
            for q in points(run, "era"):
                m = re.match(r"grid:([23])/64", q["rates"][0])
                if m:
                    k.append(q["tan2_median_mean_model"][0][1] / KAPPA[int(m.group(1))] - 1)
    print("  kappa_2 and kappa_3 on the 64 leading dimensions of GIST differ from the constants by %.1f%% to %.1f%%" % (100 * min(k), 100 * max(k)))


def exp4():
    print("\n[Exp-4] simulator (own rotations, margins of the error law) against the counters of the engine")
    dv, rf = [], []
    for line in open(os.path.join(ROOT, "1m", "simval", "validate.txt")):
        m = re.search(r"engine ([\d. ]+) ref\s+([\d.]+) \| sim ([\d. ]+) ref\s+([\d.]+)", line)
        if m:
            a, b = ([float(x) for x in m.group(i).split()] for i in (1, 3))
            dv += [abs(x - y) for x, y in zip(a, b)]
            rf.append(abs(float(m.group(4)) / float(m.group(2)) - 1))
    print("  %d settings: blocks entering each stage within %.1f percentage points, refined vectors within %.1f%%" % (len(rf), 100 * max(dv), 100 * max(rf)))


def intervals(path):
    """[(plan, [lower end of the interval of M for L = 1, 2, 3, 4 planes])] from the root mean square scales of a design-rule file"""
    theta = [1 / C_SIGN, 1 / (KAPPA[1] - KAPPA[2]), 1 / (KAPPA[2] - KAPPA[3]), 1 / (KAPPA[3] - KAPPA[4])]
    out, plan, d1 = [], None, 0
    for line in open(path):
        m = re.match(r"plan (\S+): lead (\d+) d", line)
        if m:
            plan, d1 = m.group(1), int(m.group(2))
        m = re.search(r"rms W_T / rms w_0 = ([\d.]+)", line)
        if m:
            out.append((plan, [math.sqrt(C_SIMPLEX * x) * d1 * float(m.group(1)) for x in theta]))
    return out


def exp5():
    print("\n[Exp-5] interval of the sketch size M from the design rule, L lead planes: [end L, end L+1)")
    for name, path in (("GIST", "1m/design_rule/gist1m.txt"), ("OpenAI-1536", "1m/design_rule/openai1536.txt"), ("DEEP-256", "1m/design_rule/deep256.txt"),
                       ("MSMARCO-1M", "1m/design_rule/msmarco1m.txt"), ("MSMARCO-10M", "10m/rq/design_rule.txt")):
        for plan, e in intervals(os.path.join(ROOT, path)):
            print("  %-12s %-30s L=1: %.1f, L=2: %.1f, L=3: %.1f, end %.1f" % ((name, plan) + tuple(e)))
    m = re.search(r"plan 192x8-384x5-256x2-192x0: lead (\d+) d, coded tail (\d+) d; .*?E_T/E_0 = ([\d.]+)", open(os.path.join(RQ, "design_rule.txt")).read())
    lead, tail, e = int(m.group(1)), int(m.group(2)), float(m.group(3))
    print("  MSMARCO-10M at B4: the tail has %d of %d coded dimensions (%.0f%%) and %.0f%% of the energy of the vectors" % (
        tail, lead + tail, 100 * tail / (lead + tail), 100 * e / (1 + e)))


# ---------------------------------------------------------------- ablation
STEPS = ("a0_saq", "a1_pool", "a2_lead", "a3_sketch", "a4_code", "a5_fp16")


def ladder(folder, b):
    """{step or 'design' or 'all': {recall: ratio to the previous step / of the design steps / of all steps to the base variant}}"""
    have = [s for s in STEPS if f"lad_b{b}_{s}" in arms(folder)]
    out = {s: ratios(folder, f"lad_b{b}_{s}", f"lad_b{b}_{p}") for p, s in zip(have, have[1:])}
    out["design"] = ratios(folder, f"lad_b{b}_{have[-2]}", f"lad_b{b}_{have[0]}")
    out["all"] = ratios(folder, f"lad_b{b}_{have[-1]}", f"lad_b{b}_{have[0]}")
    return out


def exp6():
    print("\n[Exp-6, Figure 5] ablation on the 1M datasets, k = 10 and 100: gain per step over the previous one")
    lad = {ds: [ladder(os.path.join(ROOT, "1m", "ladder", f"{ds}_k{k}"), b) for k in K] for ds, b in
           (("gist1m", 4), ("openai1536", 3), ("deep256", 5), ("msmarco1m", 4))}
    for ds, runs in lad.items():
        for t in (0.9, 0.95, 0.97):
            print("  %-11s recall %.2f: " % (ds, t) + ", ".join("%s %s" % (s, " / ".join("%.3f" % r[s][t] for r in runs)) for s in runs[0]
                                                          if all(t in r[s] for r in runs)))
    every = [r for runs in lad.values() for r in runs]
    print("  over all recall levels: simplex code %s, fp16 factors %s" % (rng(values([r["a4_code"] for r in every if "a4_code" in r]), "%.4f"),
                                                                         rng(values([r["a5_fp16"] for r in every]), "%.4f")))


def exp7():
    print("\n[Exp-7, Figure 7] ablation on MSMARCO-10M, B2 to B5, k = 10 and 100: gain per step over the previous one")
    runs = [ladder(os.path.join(RQ, "ladder", f"msmarco10m_rq_k{k}"), b) for k in K for b in B]
    for s in ("a1_pool", "a3_sketch", "a4_code", "a5_fp16", "design", "all"):
        print("  %-10s" % s + ", ".join("%.2f: %s" % (t, rng([r[s][t] for r in runs if t in r[s]], "%.3f")) for t in T)
              + " | from 0.9 on %s" % rng(values([r[s] for r in runs], lambda t: t >= 0.9), "%.3f"))
    size = {(b, s): float(arms(os.path.join(RQ, "ladder", "msmarco10m_rq_k10"))[f"lad_b{b}_{s}"][0][0]["bytes_per_vector"]) for b in B for s in STEPS if s != "a2_lead"}
    print("  bytes per vector: the sketch adds %s, fp16 factors remove %s" % (
        rng([size[b, "a3_sketch"] - size[b, "a1_pool"] for b in B], "%.0f"), rng([size[b, "a4_code"] - size[b, "a5_fp16"] for b in B], "%.0f")))


SEG10 = {"B2": (128, 448), "B3": (192, 384, 128), "B4": (192, 384, 256), "B5": (128, 256, 320, 192)}
M10 = {"B2": 64, "B3": 64, "B4": 64, "B5": 96}


def exp8():
    print("\n[Exp-8, Table 5] scan statistics on MSMARCO-10M, k = 10, nprobe 384: base variant / ERA")
    got = {}
    for line in open(os.path.join(ROOT, "10m", "profile.md")):
        c = [x.strip() for x in line.strip().strip("|").split("|")]
        if len(c) > 10 and c[0] in SEG10 and c[1] == "384":
            skip, d = [float(x.strip(" %")) / 100 for x in c[4].split("/")], SEG10[c[0]]
            left, bits = 1.0, d[0] + (M10[c[0]] if c[2] == "era" else 0)
            for i, x in enumerate(d[1:]):
                left -= skip[i] if i < len(skip) else 0
                bits += left * x
            got[c[0], c[2]] = (skip[0], bits, float(c[6]), float(c[8]) + float(c[9]), float(c[12].strip("%")))
    q = {b: [u / e for u, e in zip(got[b, "uni"], got[b, "era"])] for b in SEG10}
    share = [(SEG10[b][0] + M10[b]) / sum(SEG10[b]) for b in SEG10]
    print("  stage 0 reads %s %% of the D_C bits and skips %s %% of the blocks (base %s %%)" % (
        rng([100 * x for x in share], "%.1f"), rng([100 * got[b, "era"][0] for b in SEG10], "%.1f"), rng([100 * got[b, "uni"][0] for b in SEG10], "%.1f")))
    print("  code bits read %s times fewer, refined vectors %s, first-pass cycles %s" % tuple(rng([q[b][i] for b in SEG10]) for i in (1, 2, 3)))
    print("  share of the first pass in all cycles: ERA %s %%, base %s %%" % tuple(rng([got[b, a][4] for b in SEG10], "%.1f") for a in ("era", "uni")))


# ---------------------------------------------------------------- overall performance
def exp9():
    d, m = os.path.join(RQ, "final", "msmarco10m_rq"), {"SAQ": "saq_b%d", "CAQ": "caq_b%d", "RaBitQ-Library": "lib_%dbit"}
    print("\n[Exp-9, Figure 6, Table 7] MSMARCO-10M, TREC queries")
    for part, name in (("", "one thread"), ("_mt16", "16 threads")):
        for who, f in m.items():
            v = values([ratios(f"{d}{part}_k{k}", f"ours_b{b}", f % b) for k in K for b in B])
            print("  %-10s ERA / %-14s %s, geometric mean %.3f over %d cells" % (name, who, rng(v), geomean(v), len(v)))
    v = []
    for k in K:
        for b in B:
            lib = [ratios(f"{d}_k{k}", f"ours_b{b}", f"lib_{x}bit") for x in B if x <= b]
            v += [min(r[t] for r in lib if t in r) for t in lib[-1]]
    print("  one thread, RaBitQ-Library with its fastest code within the budget: geometric mean %.3f over %d cells" % (geomean(v), len(v)))
    diff = [top(f"{d}_k{k}", f"ours_b{b}") - top(f"{d}_k{k}", f"saq_b{b}") for k in K for b in B]
    print("  highest recall, ERA minus SAQ: %s; at B2, k = 10: %s" % (rng(diff, "%+.4f"), ", ".join(
        "%s %.4f" % (w, top(f"{d}_k10", t)) for w, t in (("ERA", "ours_b2"), ("SAQ", "saq_b2"), ("Lib.", "lib_2bit"), ("CAQ", "caq_b2")))))
    print("  below recall 0.8 (0.5, 0.6, 0.7), ERA / RaBitQ-Library: %s" % rng(values([ratios(f"{d}_k{k}", f"ours_b{b}", f"lib_{b}bit", (0.5, 0.6, 0.7)) for k in K for b in B])))
    pts = []
    for k in K:
        for b in B:
            for t, r in ratios(f"{d}_k{k}", f"ours_b{b}", f"saq_b{b}").items():
                p = sorted(arms(f"{d}_k{k}")[f"ours_b{b}"][0], key=lambda x: int(x["nprobe"]))
                for x, y in zip(p, p[1:]):
                    if float(x["recall"]) < t <= float(y["recall"]):
                        f = (t - float(x["recall"])) / (float(y["recall"]) - float(x["recall"]))
                        pts.append(((float(x["scanned_per_query"]) * (1 - f) + float(y["scanned_per_query"]) * f) / 1e5, r))
    for lo, hi in ((0, .5), (.5, 1), (1, 2.5), (2.5, 5), (5, 100)):
        v = [r for x, r in pts if lo <= x < hi]
        print("  a query scans %4.1f%% to %5.1f%% of the vectors: ERA / SAQ %.2f in geometric mean over %d cells" % (lo, hi, geomean(v), len(v)))
    print("  k = 10, nprobe 384 (Figure 1(a)): B2 to B5")
    for name, f, size in (("ERA", "ours_b%d", None), ("SAQ", "saq_b%d", (300, 444, 572, 708)), ("CAQ", "caq_b%d", (276, 404, 532, 660)), ("RaBitQ-Library", "lib_%dbit", None)):
        r = [at_nprobe(f"{d}_k10", f % b, 384) for b in B]
        by = size or [float(x["bytes_per_vector"]) for x in r]
        rec, ms = ([float(x[c]) for x in r] for c in ("recall", "latency_ms"))
        print("    %-14s bytes x%.2f, recall %+.3f, time at most x%.2f | " % (name, by[-1] / by[0], rec[-1] - rec[0], max(ms) / min(ms))
              + "  ".join("%d B %.4f %.2f ms" % z for z in zip(by, rec, ms)))
    r = at_nprobe(f"{d}_k10", "ours_b4", 384)
    print("    ERA at B4: %.0f vectors scanned, %.0f refined per query" % (float(r["scanned_per_query"]), float(r["exact_per_query"])))
    lad = os.path.join(RQ, "ladder", "msmarco10m_rq")
    a, e = ([at_nprobe(f"{lad}_k10", f"lad_b{b}_{s}", 384) for b in B] for s in ("a0_saq", "a5_fp16"))
    print("    base variant / ERA in one process: time x" + rng([float(x["latency_ms"]) / float(y["latency_ms"]) for x, y in zip(a, e)])
          + ", recall differs by at most %.4f" % max(abs(float(x["recall"]) - float(y["recall"])) for x, y in zip(a, e)))
    # the engine against the first pass: SAQ, the base variant and ERA in one process (B5: a second process)
    base = [ratios(os.path.join(RQ, "ladder", ("saq5_" if b == 5 else "") + f"msmarco10m_rq_k{k}"), f"lad_b{b}_a0_saq", f"saq_b{b}") for k in K for b in B]
    print("  base variant / SAQ: from recall 0.9 on %s, at 0.8 and 0.85 %s" % (rng(values(base, lambda t: t >= 0.9)), rng(values(base, lambda t: t < 0.9))))
    x = [ratios(f"{lad}_k10", p, q, (0.95,))[0.95] for p, q in (("lad_b4_a0_saq", "saq_b4"), ("lad_b4_a5_fp16", "lad_b4_a0_saq"), ("lad_b4_a5_fp16", "saq_b4"),
                                                               ("lad_b4_a4_code", "lad_b4_a0_saq"), ("lad_b4_a5_fp16", "lad_b4_a4_code"))]
    print("  B4, k = 10, recall 0.95: base / SAQ %.3f, ERA / base %.3f, ERA / SAQ %.3f; design steps %.3f, fp16 factors %.3f" % tuple(x))
    v = [values([ratios(f"{lad}_k{k}", f"lad_b{b}_{s}", f"saq_b{b}") for k in K for b in (2, 3, 4)]) for s in ("a5_fp16", "a4_code")]
    print("  B2 to B4, ERA / SAQ in the ablation runs: %.3f, without the 16-bit factors %.3f (%d cells)" % (geomean(v[0]), geomean(v[1]), len(v[0])))
    for name, f in (("ERA", "ours_b%d"), ("SAQ", "saq_b%d"), ("RaBitQ-Library", "lib_%dbit")):
        v = []
        for k in K:
            for b in B:
                one, many = ({int(x["nprobe"]): float(x["qps"]) for x in arms(f"{d}{p}_k{k}")[f % b][0]} for p in ("", "_mt16"))
                v += [many[n] / one[n] for n in one if n >= 128 and n in many]
        print("  QPS with 16 threads over one thread at nprobe >= 128, %-14s %s" % (name, rng(v, "%.1f")))


def e8q_runs(ds, budgets, levels=T):
    """per k: the folder of the process with E8Q and ERA, and ERA / E8Q per budget at equal recall"""
    for k in K:
        d = os.path.join(ROOT, "e8q", ds, "final", f"{ds}_k{k}")
        yield k, d, {b: ratios(d, f"ours_b{b}", "e8q_b1", levels) for b in budgets}


def exp9_e8q():
    d, x = os.path.join(ROOT, "e8q", "msmarco10m_rq", "final", "msmarco10m_rq_k%d"), {}
    for tag in ("e8q_b1", "ours_b2"):
        x[tag] = at_nprobe(d % 10, tag, 384)
    e, o = x["e8q_b1"], x["ours_b2"]
    print("  E8Q, one bit per dimension (%s B, ERA at B2 %s B, ratio %.2f); k = 10, nprobe 384: recall %.3f against %.3f, time x%.2f" % (
        e["bytes_per_vector"], o["bytes_per_vector"], float(e["bytes_per_vector"]) / float(o["bytes_per_vector"]), float(e["recall"]),
        float(o["recall"]), float(e["latency_ms"]) / float(o["latency_ms"])))
    print("    highest recall of E8Q: " + ", ".join("%.4f for k = %d" % (top(d % k, "e8q_b1"), k) for k in K)
          + "; code bits read per vector: E8Q 1024, ERA see Table 5")
    v = []
    for ds in ("gist1m", "openai1536", "deep256", "msmarco1m"):         # DEEP-96: the codes have different lengths
        for _, f, _ in e8q_runs(ds, ()):
            lib = {r["nprobe"]: float(r["qps"]) for r in arms(f)["lib_1bit"][0]}
            v += [float(r["qps"]) / lib[r["nprobe"]] for r in arms(f)["e8q_b1"][0]]
    print("  speed of E8Q's kernel: QPS of E8Q / RaBitQ-Library with equally long codes at equal nprobe %s over %d points" % (rng(v), len(v)))


SIZES = (("1.25M", "1250k"), ("2.5M", "2500k"), ("5M", "5m"))


def exp10():
    print("\n[Exp-10, Table 6] the first n MSMARCO vectors, one thread")
    d = lambda tag, k: os.path.join(ROOT, "scale", tag, "final", f"msmarco{tag}_rq_k{k}")
    print("  the three prefixes, recall 0.8 to 0.97: ERA / SAQ " + rng(values([ratios(d(t, k), f"ours_b{b}", f"saq_b{b}") for _, t in SIZES for k in K for b in B])))
    v = [(r, t, x, k, b) for _, x in SIZES for k in K for b in B for t, r in ratios(d(x, k), f"ours_b{b}", f"lib_{b}bit").items()]
    slow = [z for z in v if z[0] < 1]
    print("  RaBitQ-Library is faster in %d of %d cells (recall levels %s), by at most %.1f%%" % (len(slow), len(v), sorted({z[1] for z in slow}), 100 / min(v)[0] - 100))
    final = lambda k: os.path.join(RQ, "final", f"msmarco10m_rq_k{k}")
    lad = lambda k: os.path.join(RQ, "ladder", f"msmarco10m_rq_k{k}")
    for name, tag in SIZES + (("10M", None),):
        s = [ratios(d(tag, k) if tag else final(k), f"ours_b{b}", f"saq_b{b}", (0.9,)) for k in K for b in B]
        u = [ratios(d(tag, k), f"ours_b{b}", f"base_b{b}", (0.9,)) if tag else ratios(lad(k), f"lad_b{b}_a5_fp16", f"lad_b{b}_a0_saq", (0.9,)) for k in K for b in B]
        print("  n = %-5s recall 0.9: ERA / SAQ %.2f (%s), ERA / base variant %.2f (%s)" % (name, geomean(values(s)), rng(values(s)), geomean(values(u)), rng(values(u))))
    print("  ERA / E8Q at B2, k = 100, recall 0.8: " + ", ".join("%.2f for n = %s" % (r[2][0.8], n) for n, x in SIZES + (("10M", "10m"),)
                                                               for k, _, r in e8q_runs(f"msmarco{x}_rq", (2,)) if k == 100))


def held(b, k, part=""):
    """the runs repeated with SAQ's extended grid (final_edge, only in the logs) replace those of the first round"""
    edge = os.path.join(ROOT, "10m", "ho", "final_edge", f"msmarco10m{part}_k{k}")
    return edge if os.path.exists(os.path.join(edge, f"ours_b{b}.csv")) else os.path.join(ROOT, "10m", "ho", "final", f"msmarco10m{part}_k{k}")


def exp11():
    print("\n[Exp-11] MSMARCO-10M, held-out passages")
    for part, name in (("", "one thread"), ("_mt16", "16 threads")):
        s, l = ([ratios(held(b, k, part), f"ours_b{b}", f % b) for k in K for b in B] for f in ("saq_b%d", "lib_%dbit"))
        print("  %-10s ERA / SAQ %s; ERA / RaBitQ-Library: recall 0.8 to 0.85 %s, from 0.9 on %s" % (
            name, rng(values(s)), rng(values(l, lambda t: t < 0.9)), rng(values(l, lambda t: t >= 0.9))))
    print("  query transform not timed, one thread: ERA / SAQ %s" % rng(values([ratios(held(b, k), f"oursn_b{b}", f"saqn_b{b}") for k in K for b in B])))
    print("  highest recall, ERA minus SAQ: %s" % rng([top(held(b, k), f"ours_b{b}") - top(held(b, k), f"saq_b{b}") for k in K for b in B], "%+.4f"))
    e = list(e8q_runs("msmarco10m", (2,)))
    print("  ERA / E8Q at B2: %s; highest recall of E8Q %s" % (rng(values([r[2] for _, _, r in e])), ", ".join("%.4f for k = %d" % (top(d, "e8q_b1"), k) for k, d, _ in e)))
    print("  clusters probed for recall 0.85 by ERA: %s" % rng([min(int(r["nprobe"]) for r in arms(held(b, k))[f"ours_b{b}"][0] if float(r["recall"]) >= .85) for k in K for b in B], "%d"))


BUDGET = {"gist1m": {2: 308, 4: 556, 5: 660}, "openai1536": {2: 444, 3: 644, 4: 820, 5: 1012}, "deep256": {4: 164, 5: 196},
          "msmarco1m": {2: 300, 3: 444, 4: 572, 5: 708}, "deep10m": {2: 52, 3: 68, 4: 84, 5: 100}}


def exp12():
    print("\n[Exp-12, Figure 8, Section 6.5] the other datasets, one thread, all budgets and recall levels")
    lib, saq, base, own, diff = {}, {}, {}, {}, {}
    for ds, bud in BUDGET.items():
        for k in K:
            d = os.path.join(ROOT, "1m", ds, "final", f"{ds}_k{k}")
            code = {t: float(r[0]["bytes_per_vector"]) for t, (r, _) in arms(d).items() if re.match(r"lib_\dbit$", t)}
            for b, by in bud.items():
                wide = max((t for t in code if code[t] <= by), key=code.get)
                for acc, num, den in ((lib, f"ours_b{b}", wide), (saq, f"ours_b{b}", f"saq_b{b}"), (base, f"base_b{b}", f"saq_b{b}"), (own, f"ours_b{b}", f"base_b{b}")):
                    acc.setdefault(ds, []).append(ratios(d, num, den))
                diff.setdefault(ds, []).append(top(d, f"ours_b{b}") - top(d, f"saq_b{b}"))
    for ds in BUDGET:
        s, b, o = values(saq[ds]), values(base[ds]), values(own[ds])
        print("  %-11s ERA / SAQ %s (SAQ faster in %d of %d cells)" % (ds, rng(s), sum(x < 1 for x in s), len(s))
              + ("; base variant / SAQ %s; ERA / base variant %s" % (rng(b), rng(o)) if b else "") + "; highest recall, ERA minus SAQ %s" % rng(diff[ds], "%+.4f"))
    seg = [d for ds in BUDGET if ds != "deep10m" for d in lib[ds]]
    v = values(seg)
    print("  multi-segment datasets, ERA / RaBitQ-Library: slower in %d of %d cells, %d of them at recall 0.8 to 0.9, by at most %.1f%%" % (
        sum(x < 1 for x in v), len(v), sum(x < 1 for x in values(seg, lambda t: t <= 0.9)), 100 - 100 * min(v)))
    print("  from recall 0.95 on, without MSMARCO-1M: %s; MSMARCO-1M: %s" % (
        rng(values([d for ds in ("gist1m", "openai1536", "deep256") for d in lib[ds]], lambda t: t >= 0.95), "%.3f"), rng(values(lib["msmarco1m"], lambda t: t >= 0.95), "%.3f")))


def exp12_e8q():
    v = []
    for ds, bud in BUDGET.items():
        tops = []
        for k, d, r in e8q_runs(ds, bud):
            tops.append(top(d, "e8q_b1"))
            for b in bud:
                for t, x in r[b].items():
                    # the smallest nprobe of the sweep with which ERA reaches the level
                    v.append((x, min(int(p["nprobe"]) for p in arms(d)[f"ours_b{b}"][0] if float(p["recall"]) >= t), t, ds))
        print("  %-11s highest recall of E8Q: k = 10 %.4f, k = 100 %.4f" % (ds, *tops))
    slow = [z for z in v if z[0] < 1]
    print("  ERA / E8Q from recall 0.8 on: %s over %d cells, below 1 in %d of them, all at recall %s and with at most %d clusters probed by ERA" % (
        rng([z[0] for z in v]), len(v), len(slow), " to ".join("%g" % f(z[2] for z in slow) for f in (min, max)), max(z[1] for z in slow)))


SAQM = [("gist", "gist1m", 4), ("openai", "openai1536", 3), ("deep256", "deep256", 4), ("msmarco1m", "msmarco1m", 4), ("1250k", "msmarco1250k_rq", 4),
        ("2500k", "msmarco2500k_rq", 4), ("5m", "msmarco5m_rq", 4), ("10m_rq", "msmarco10m_rq", 4), ("10m_ho", "msmarco10m", 4)]
GRID = (2, 3, 4, 6, 8, 12)


def exp13():
    print("\n[Exp-13, Table 8] SAQ with every multiplier (alpha in the paper, m in its code), recall 0.9 and 0.95")
    d = lambda tag, pre, k: os.path.join(ROOT, "saqm", tag, f"{pre}_k{k}")
    for k in K:
        gain, diff = [], []
        for tag, pre, b in SAQM:
            f = d(tag, pre, k)
            q = {t: {m: qps_at(arms(f)[f"saq_b{b}_m{m}"][1], t) for m in GRID} for t in (0.9, 0.95)}
            fast = {t: max((m for m in GRID if v[m]), key=v.get) for t, v in q.items()}
            gain += [qps_at(arms(f)[f"ours_b{b}"][1], t) / q[t][fast[t]] for t in q]
            diff.append(top(f, f"ours_b{b}") - max(top(f, f"saq_b{b}_m{m}") for m in GRID))
            print("  k = %-3d %-9s fastest multiplier at 0.9 / 0.95: %s; smallest that reaches 0.9 / 0.95: %s" % (
                k, tag, " / ".join(str(fast[t]) for t in q), " / ".join(str(min(m for m in GRID if q[t][m])) for t in q)))
        print("  k = %-3d ERA / SAQ with its fastest multiplier %s; highest recall, ERA minus SAQ's best %s" % (k, rng(gain), rng(diff, "%+.4f")))
    dev = []
    sel = {"1250k": 6, "2500k": 8, "5m": 6, "10m_rq": 8}        # SAQ's selected multiplier at B4
    for tag, pre, b in SAQM:
        if tag in sel:
            f = os.path.join(RQ, "final", f"{pre}_k10") if tag == "10m_rq" else os.path.join(ROOT, "scale", tag, "final", f"{pre}_k10")
            for x, y in ((f"ours_b{b}", f"ours_b{b}"), (f"saq_b{b}_m{sel[tag]}", f"saq_b{b}")):
                dev += [abs(r - 1) for r in ratios(d(tag, pre, 10), x, y, (0.9, 0.95), f).values()]
    print("  the same configurations in the runs of Table 6: QPS differ by at most %.1f%%" % (100 * max(dev)))
    print("  MSMARCO-10M, TREC queries, B4: highest recall of SAQ with its default multiplier 4 at k = 10: %.4f" % top(d("10m_rq", "msmarco10m_rq", 10), "saq_b4_m4"))


def exp14():
    print("\n[Exp-14, Figure 9] QPS with the tail sketch over the same configuration without it, at equal nprobe")
    def gain(folder, x, y):
        a, b = ({int(r["nprobe"]): float(r["qps"]) for r in arms(folder)[t][0]} for t in (x, y))
        return {n: a[n] / b[n] for n in a if n in b}
    for k in K:
        one = [gain(f, f"ours_b{b}", f"ablsk_b{b}") for ds in ("gist1m", "openai1536", "deep256", "msmarco1m")
               for f in [os.path.join(ROOT, "1m", ds, "final", f"{ds}_k{k}")] for b in B if f"ablsk_b{b}" in arms(f)]      # those with a sketch
        ten = [gain(os.path.join(RQ, "ladder", f"msmarco10m_rq_k{k}"), f"lad_b{b}_a4_code", f"lad_b{b}_a1_pool") for b in B]
        print("  k = %-3d 1M datasets: at nprobe 128 %s, at 512 %s; MSMARCO-10M: at 16 %s, from 256 on %s, smallest at any nprobe %.3f" % (
            k, rng([g[128] for g in one]), rng([g[512] for g in one]), rng([g[16] for g in ten]), rng([v for g in ten for n, v in g.items() if n >= 256]),
            min(v for g in ten + one for v in g.values())))


def exp15():
    print("\n[Exp-15] build time given the clusters and, for ERA, the PCA matrix and the segment plan, 20 threads")
    folders = [os.path.join(RQ, "final", f"msmarco10m_rq{p}_k{k}") for p in ("", "_mt16") for k in K]
    sets = {"MSMARCO-10M": [(f, b, f"lib_{b}bit") for f in folders for b in B],
            "  held-out": [(held(b, k, p), b, f"lib_{b}bit") for p in ("", "_mt16") for k in K for b in B]}
    for ds, bud in BUDGET.items():
        sets[ds] = [(os.path.join(ROOT, "1m", ds, "final", f"{ds}_k{k}"), b, f"lib_{b}bit") for k in K for b in bud]
    for _, tag in SIZES:
        sets["first " + tag] = [(os.path.join(ROOT, "scale", tag, "final", f"msmarco{tag}_rq_k{k}"), b, f"lib_{b}bit") for k in K for b in B]
    every = []
    for name, runs in sets.items():
        v = [(float(arms(f)[f"ours_b{b}"][0][0]["build_s"]), float(arms(f)[lib][0][0]["build_s"])) for f, b, lib in runs if lib in arms(f)]
        every += [x / y for x, y in v]
        print("  %-12s ERA %s s, RaBitQ-Library %s s, ratio %s" % (name, rng([x for x, _ in v], "%.1f"), rng([y for _, y in v], "%.1f"), rng([x / y for x, y in v])))
    print("  all: ratio %s" % rng(every))


def placement():
    print("\n[Protocol] slowest over fastest copy of an index at nprobe = 1, one query thread (the runs use the fastest copy)")
    v = []
    for folder, _, files in os.walk(ROOT):
        for f in files:
            if f.endswith(".log") and "_mt16" not in folder and not os.path.islink(os.path.join(folder, f)):
                acc = {}
                for a, i, ms in re.findall(r"\[(\S+)\] placement trial (\d+): ([\d.]+) ms/query", open(os.path.join(folder, f), errors="replace").read()):
                    acc.setdefault(a, []).append(float(ms))
                v += [max(x) / min(x) - 1 for x in acc.values() if len(x) > 1]
    print("  %d indexes: more than 10%% in %.0f%% of them, more than 15%% in %.0f%%" % (len(v), 100 * mean([x > .1 for x in v]), 100 * mean([x > .15 for x in v])))


def also(f, g):
    return lambda: (f(), g())


BLOCKS = {"exp2": exp2, "exp3": exp3, "exp4": exp4, "exp5": exp5, "exp6": exp6, "exp7": exp7, "exp8": exp8, "exp9": also(exp9, exp9_e8q), "exp10": exp10, "exp11": exp11,
          "exp12": also(exp12, exp12_e8q), "exp13": exp13, "exp14": exp14, "exp15": exp15, "placement": placement}

if __name__ == "__main__":
    for name in sys.argv[1:] or BLOCKS:
        BLOCKS[{"exp1": "exp2"}.get(name, name)]()
