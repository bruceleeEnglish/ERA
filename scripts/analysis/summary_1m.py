"""Tables of the datasets other than MSMARCO-10M (scripts/run/report.sh -> <results>/1m/<dataset>/final): per k and memory
budget B, the QPS at recall 0.8, 0.85, 0.9, 0.95 and 0.97 of ERA ("ours"), its base variant (uniform one-bit first pass in
the same engine), SAQ, CAQ and RaBitQ-Library, and their ratios; the highest recall; the gain of the sketch at a fixed
nprobe.  "-" = the recall is not reached in the nprobe sweep.

Memory per vector is defined alike for every method: codes, factors and the id; no centroid tables, no rotation matrices, no
padding of the last block of a cluster.  SAQ's and CAQ's bytes follow from their index layout
(scripts/data/saq_layout.py checks it against the index files), the others are reported by the programs.  A method counts at
budget B only if it needs at most SAQ's bytes.

Every method is taken with ONE configuration per budget, the one with the most bits within it: ERA and SAQ the configuration
selected for B on the tuning queries, RaBitQ-Library and CAQ their widest code (B bits; on DEEP-96 the library's 5- and
6-bit codes fit the B4 and B5 budgets, because SAQ pads the 96 dimensions to 128).  BASELINE_RULE=fastest is the one-sided
robustness check: the two baselines may use, at every recall level, the fastest of all their configurations within the
budget, ERA and SAQ may not (narrower_config_gain.py: allowing it to every method would help ERA most).
usage: [RESULTS=logs] python3 scripts/analysis/summary_1m.py [folder] > summary.md"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT, frontier, load, qps_at  # noqa: E402

TARGETS = (0.8, 0.85, 0.9, 0.95, 0.97)
RULE = os.environ.get("BASELINE_RULE", "widest")     # widest (the paper) | fastest (robustness check)
assert RULE in ("widest", "fastest"), RULE
# dataset: (name, padded dims of CAQ, {B: SAQ's layout bytes})
SETS = [("gist1m", "GIST", 960, {2: 308, 4: 556, 5: 660}), ("openai1536", "OpenAI-1536", 1536, {2: 444, 3: 644, 4: 820, 5: 1012}),
        ("deep256", "DEEP-256", 256, {4: 164, 5: 196}), ("msmarco1m", "MSMARCO-1M", 1024, {2: 300, 3: 444, 4: 572, 5: 708}),
        ("deep10m", "DEEP-96 (10M)", 128, {2: 52, 3: 68, 4: 84, 5: 100})]


def fmt(x):
    return "-" if x is None else f"{x:.0f}"


def ratio(a, b):
    return "-" if a is None or b is None else f"{a / b:.2f}"


def best(fronts, t):
    """QPS at recall t of the fastest of several configurations (None if none of them reaches t)"""
    v = [x for x in (qps_at(f, t) for f in fronts) if x is not None]
    return max(v) if v else None


def at_nprobe(r, npb):
    for x in r:
        if int(x["nprobe"]) == npb:
            return float(x["qps"])
    return None


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "1m")
    allr, cells, tops = {}, [], []
    print("Comparison rule: " + ("every method with its widest configuration within the budget (ours and SAQ: the selected one)"
                                 if RULE == "widest" else "ours and SAQ with the selected configuration; RaBitQ-Library and CAQ at "
                                 "every recall level with the fastest of their configurations within the budget") + ".\n")
    for ds, name, dpad, bud in SETS:
        fin = {k: load(os.path.join(root, ds, "final", f"{ds}_k{k}")) for k in (10, 100)}
        if not fin[10]:
            continue
        sel = os.path.join(root, ds, "selection.txt")
        m = re.findall(r'SAQM="([^"]*)" OURSC="([^"]*)"', open(sel).read()) if os.path.exists(sel) else []
        print(f"## {name}\n")
        if m:
            print(f"Selected on the tuning rows: SAQ m per B `{m[-1][0]}`; ours `{m[-1][1]}`.\n")
        print("| k | B | bytes ours / SAQ / CAQ / lib | method | " + " | ".join(f"{t}" for t in TARGETS) + " | highest recall |")
        print("|---|---|---|---|" + "---|" * (len(TARGETS) + 1))
        for k in (10, 100):
            a = fin[k]
            for b in sorted(bud):
                if f"ours_b{b}" not in a or f"saq_b{b}" not in a:
                    continue
                libfit = {float(r[0]["bytes_per_vector"]): frontier(r) for t, r in a.items()
                          if re.match(r"lib_\d+bit$", t) and float(r[0]["bytes_per_vector"]) <= bud[b]}
                caqfit = {20 + dpad * int(t[5:]) // 8: frontier(r) for t, r in a.items()
                          if re.match(r"caq_b\d+$", t) and 20 + dpad * int(t[5:]) // 8 <= bud[b]}
                by = {"ours": float(a[f"ours_b{b}"][0]["bytes_per_vector"]), "saq": bud[b],
                      "caq": max(caqfit) if caqfit else None, "lib": max(libfit) if libfit else None}
                assert by["ours"] <= bud[b], (ds, b, by)
                fr = {"ours": [frontier(a[f"ours_b{b}"])], "saq": [frontier(a[f"saq_b{b}"])]}
                if caqfit:
                    fr["caq"] = list(caqfit.values()) if RULE == "fastest" else [caqfit[max(caqfit)]]
                if libfit:
                    fr["lib"] = list(libfit.values()) if RULE == "fastest" else [libfit[max(libfit)]]
                if f"base_b{b}" in a:
                    fr["base"] = [frontier(a[f"base_b{b}"])]
                q = {mth: [best(fs, t) for t in TARGETS] for mth, fs in fr.items()}
                top = {mth: max(p[0] for f in fs for p in f) for mth, fs in fr.items()}
                bs = f"{by['ours']:.0f} / {by['saq']:.0f} / " + " / ".join("-" if by[x] is None else f"{by[x]:.0f}" for x in ("caq", "lib"))
                for mth in ("ours", "saq", "caq", "lib", "base"):
                    if mth in q:
                        print(f"| {k} | B{b} | {bs} | {mth} | " + " | ".join(fmt(v) for v in q[mth]) + f" | {top[mth]:.4f} |")
                for num, den in (("ours", "saq"), ("ours", "lib"), ("ours", "caq"), ("base", "saq"), ("ours", "base")):
                    if num in q and den in q:
                        rs = [ratio(x, y) for x, y in zip(q[num], q[den])]
                        print(f"| {k} | B{b} | | **{num} / {den}** | " + " | ".join(rs) + " | |")
                        allr.setdefault((name, num, den), []).extend(float(x) for x in rs if x != "-")
                        allr.setdefault((name, num, den, "hi"), []).extend(float(x) for x, t in zip(rs, TARGETS) if x != "-" and t >= 0.95)
                        for x, y, t in zip(q[num], q[den], TARGETS):
                            if x is not None and y is not None:
                                cells.append((name, k, b, num, den, t, x / y))
                if "saq" in top:
                    tops.append((name, k, b, top["ours"], top["saq"]))
                if f"ablsk_b{b}" in a:
                    g = [(npb, at_nprobe(a[f"ours_b{b}"], npb), at_nprobe(a[f"ablsk_b{b}"], npb)) for npb in (32, 128, 512)]
                    print(f"| {k} | B{b} | | sketch gain at nprobe 32 / 128 / 512 | " + " / ".join(ratio(x, y) for _, x, y in g) + " |" * (len(TARGETS) + 1))
                    for npb, x, y in g:
                        if x and y:
                            allr.setdefault((name, "sketch", npb, k), []).append(x / y)
        print()
    print("## Cells where ours is slower\n")
    for den in ("saq", "lib", "caq"):
        bad = [c for c in cells if c[3] == "ours" and c[4] == den and c[6] < 0.995]
        tot = sum(1 for c in cells if c[3] == "ours" and c[4] == den)
        print(f"- against {den}: {len(bad)} of {tot} cells" + ("" if not bad else ": " + "; ".join(
            f"{n} k={k} B{b_} recall {t}: {r:.2f}" for n, k, b_, _nu, _de, t, r in bad)))
    print("\n## Ranges per dataset, k and group of recall levels (ours / den)\n")
    for den in ("saq", "lib", "base"):
        for name in dict.fromkeys(c[0] for c in cells):
            for lab, lo, hi in (("0.8-0.85", 0.8, 0.85), ("0.9-0.97", 0.9, 0.97), ("0.95-0.97", 0.95, 0.97)):
                v = [c[6] for c in cells if c[0] == name and c[3] == "ours" and c[4] == den and lo <= c[5] <= hi]
                if v:
                    print(f"- ours / {den}, {name}, recall {lab}: {min(v):.2f}-{max(v):.2f}  ({len(v)} cells)")
    for name in dict.fromkeys(c[0] for c in cells):
        for lab, lo, hi in (("0.8-0.85", 0.8, 0.85), ("0.9-0.97", 0.9, 0.97)):
            v = [c[6] for c in cells if c[0] == name and c[3] == "base" and c[4] == "saq" and lo <= c[5] <= hi]
            if v:
                print(f"- base / saq, {name}, recall {lab}: {min(v):.2f}-{max(v):.2f}  ({len(v)} cells)")
    print("\n## Highest recall, ours minus SAQ\n")
    for name in dict.fromkeys(t[0] for t in tops):
        v = [(o - s_, k, b_) for n, k, b_, o, s_ in tops if n == name]
        lo, hi = min(v), max(v)
        print(f"- {name}: {lo[0]:+.4f} (k={lo[1]} B{lo[2]}) to {hi[0]:+.4f} (k={hi[1]} B{hi[2]})")
    print("\n## Ranges\n")
    for key in sorted(allr, key=str):
        v = allr[key]
        if v:
            print(f"- {' '.join(str(x) for x in key)}: {min(v):.2f}-{max(v):.2f}  ({len(v)} cells)")


if __name__ == "__main__":
    main()
