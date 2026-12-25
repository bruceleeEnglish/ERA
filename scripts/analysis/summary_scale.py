"""Data-size experiment (scripts/run/report.sh): the first n = 1.25M, 2.5M and 5M vectors of MSMARCO-10M and the full set,
with the same TREC queries, one query thread, budgets B2-B5.  Per n, k and B: the QPS at five recall levels of ERA ("ours"),
its base variant (uniform one-bit first pass in the same engine), SAQ, CAQ and RaBitQ-Library, the ratios and the highest
recall.  "-" = the recall is not reached in the nprobe sweep.
Sources: n < 10M  <results>/scale/<tag>/final, all methods in one process per budget;
         n = 10M  <results>/10m/rq/final, and for the base variant the ablation runs <results>/10m/rq/ladder: ours / base is
                  a5 / a0 of one process, and the QPS shown for the base variant is ours x (a0 / a5).
usage: [RESULTS=logs] python3 scripts/analysis/summary_scale.py [scale folder] [10m folder] > summary.md"""
import math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT, frontier, qps_at, rows  # noqa: E402

TARGETS = (0.8, 0.85, 0.9, 0.95, 0.97)
SIZES = [("1250k", "1.25M"), ("2500k", "2.5M"), ("5m", "5M"), ("10m", "10M")]
BUD = {2: 300, 3: 444, 4: 572, 5: 708}
METH = ("ours", "base", "saq", "caq", "lib")


def fr(path):
    r = rows(path) if os.path.exists(path) else None
    return (frontier(r), r) if r else (None, None)


def load(root, root10, tag, b, k):
    """{method: (frontier, rows)} of one n, B and k, or None if this budget has not finished"""
    out = {}
    if tag == "10m":
        d = os.path.join(root10, "rq", "final", f"msmarco10m_rq_k{k}")
        for m, f in (("ours", f"ours_b{b}"), ("saq", f"saq_b{b}"), ("caq", f"caq_b{b}"), ("lib", f"lib_{b}bit")):
            out[m] = fr(os.path.join(d, f + ".csv"))
        lad = os.path.join(root10, "rq", "ladder", f"msmarco10m_rq_k{k}")
        out["lad0"] = fr(os.path.join(lad, f"lad_b{b}_a0_saq.csv"))
        out["lad5"] = fr(os.path.join(lad, f"lad_b{b}_a5_fp16.csv"))
    else:
        d = os.path.join(root, tag, "final", f"msmarco{tag}_rq_k{k}")
        if not os.path.exists(os.path.join(root, tag, "final", f"msmarco{tag}_rq_k100", f"ours_b{b}.csv")):
            return None
        for m, f in (("ours", f"ours_b{b}"), ("base", f"base_b{b}"), ("saq", f"saq_b{b}"), ("caq", f"caq_b{b}"), ("lib", f"lib_{b}bit")):
            out[m] = fr(os.path.join(d, f + ".csv"))
    return out if out.get("ours", (None,))[0] else None


def q_of(a, t):
    """QPS at recall t per method; at 10M the base value is ours x (a0 / a5) of the ablation run"""
    q = {m: qps_at(a[m][0], t) if m in a and a[m][0] else None for m in METH}
    if "lad0" in a and a["lad0"][0] and a["lad5"][0]:
        x0, x5 = qps_at(a["lad0"][0], t), qps_at(a["lad5"][0], t)
        q["base"] = q["ours"] * x0 / x5 if q["ours"] and x0 and x5 else None
    return q


def fmt(x):
    return "-" if x is None else f"{x:.0f}"


def ratio(a, b):
    return "-" if a is None or b is None else f"{a / b:.2f}"


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "scale")
    root10 = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "10m")
    cells = []   # (n label, k, B, den, recall, ratio)
    tops = []
    print("Comparison rule: every method with one configuration per budget (ours and SAQ: the selected one; CAQ and "
          "RaBitQ-Library: B bits).\n")
    for tag, lab in SIZES:
        sel = os.path.join(root, tag, "selection.txt") if tag != "10m" else os.path.join(root10, "rq", "selection.txt")
        line = [l.strip() for l in open(sel) if l.startswith("SAQM=")] if os.path.exists(sel) else []
        print(f"## n = {lab}\n")
        if line:
            print(f"Selected on the tuning rows: `{line[-1]}`\n")
        print("| k | B | method | bytes | " + " | ".join(f"{t}" for t in TARGETS) + " | highest recall |")
        print("|---|---|---|---|" + "---|" * (len(TARGETS) + 1))
        for k in (10, 100):
            for b in sorted(BUD):
                a = load(root, root10, tag, b, k)
                if a is None:
                    continue
                qs = {t: q_of(a, t) for t in TARGETS}
                for m in METH:
                    if m == "base" and "base" not in a and not a.get("lad0", (None,))[0]:
                        continue
                    src = a.get(m, a.get("lad0") if m == "base" else None)
                    if src is None or src[0] is None:
                        continue
                    by = BUD[b] if m == "saq" else 20 + 1024 * b // 8 if m == "caq" else float(src[1][0]["bytes_per_vector"])
                    top = max(p[0] for p in src[0])
                    print(f"| {k} | B{b} | {m} | {by:.0f} | " + " | ".join(fmt(qs[t][m]) for t in TARGETS) + f" | {top:.4f} |")
                for den in ("saq", "lib", "caq", "base"):
                    rs = [ratio(qs[t]["ours"], qs[t][den]) for t in TARGETS]
                    if any(x != "-" for x in rs):
                        print(f"| {k} | B{b} | **ours / {den}** | | " + " | ".join(rs) + " | |")
                    for t, x in zip(TARGETS, rs):
                        if x != "-":
                            cells.append((lab, k, b, den, t, qs[t]["ours"] / qs[t][den]))
                if a.get("saq", (None,))[0]:
                    tops.append((lab, k, b, max(p[0] for p in a["ours"][0]), max(p[0] for p in a["saq"][0])))
        print()
    print("## Ranges per n (ours / den over all budgets, both k)\n")
    print("| den | recall | " + " | ".join(lab for _, lab in SIZES) + " |")
    print("|---|---|" + "---|" * len(SIZES))
    for den in ("saq", "lib", "caq", "base"):
        for name, lo, hi in (("0.8-0.85", 0.8, 0.85), ("0.9-0.97", 0.9, 0.97), ("all", 0.8, 0.97)):
            row = []
            for _, lab in SIZES:
                v = [c[5] for c in cells if c[0] == lab and c[3] == den and lo <= c[4] <= hi]
                row.append(f"{min(v):.2f}-{max(v):.2f} ({len(v)})" if v else "-")
            print(f"| {den} | {name} | " + " | ".join(row) + " |")
    print("\n## Geometric mean of ours / den per n and recall level (all budgets, both k; cells both methods reach)\n")
    print("| den | recall | " + " | ".join(lab for _, lab in SIZES) + " |")
    print("|---|---|" + "---|" * len(SIZES))
    for den in ("saq", "lib", "caq", "base"):
        for t in TARGETS:
            row = []
            for _, lab in SIZES:
                v = [c[5] for c in cells if c[0] == lab and c[3] == den and c[4] == t]
                row.append(f"{math.exp(sum(math.log(x) for x in v) / len(v)):.2f} ({len(v)})" if v else "-")
            print(f"| {den} | {t} | " + " | ".join(row) + " |")
    print("\n## Cells where ours is slower\n")
    for den in ("saq", "lib", "caq", "base"):
        bad = [c for c in cells if c[3] == den and c[5] < 0.995]
        tot = sum(1 for c in cells if c[3] == den)
        print(f"- against {den}: {len(bad)} of {tot} cells" + ("" if not bad else ": " + "; ".join(
            f"n={n} k={k} B{b} recall {t}: {r:.2f}" for n, k, b, _d, t, r in bad)))
    print("\n## Highest recall, ours minus SAQ\n")
    for _, lab in SIZES:
        v = [(o - s, k, b) for n, k, b, o, s in tops if n == lab]
        if v:
            print(f"- n = {lab}: {min(v)[0]:+.4f} (k={min(v)[1]} B{min(v)[2]}) to {max(v)[0]:+.4f} (k={max(v)[1]} B{max(v)[2]})")


if __name__ == "__main__":
    main()
