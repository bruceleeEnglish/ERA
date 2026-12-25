"""Check of the comparison rule "one configuration per method and budget" (summary_1m.py): for every method, how much faster
is the fastest of its configurations within a budget than its widest one, at equal recall?  A narrower configuration is
sometimes faster at a low recall for every method, and most often for ERA, so the rule does not favor ERA.
usage: [RESULTS=logs] python3 scripts/analysis/narrower_config_gain.py [folder]"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT, frontier, load, qps_at  # noqa: E402
from summary_1m import SETS, TARGETS  # noqa: E402


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "1m")
    gain = {}
    for ds, name, dpad, bud in SETS:
        for k in (10, 100):
            a = load(os.path.join(root, ds, "final", f"{ds}_k{k}"))
            for b in sorted(bud):
                fam = {"ours": {}, "saq": {}, "lib": {}, "caq": {}}
                for t, r in a.items():
                    m = re.match(r"(ours|saq|caq)_b(\d+)$", t)
                    lm = re.match(r"lib_(\d+)bit$", t)
                    if m and int(m.group(2)) <= b:
                        by = (bud.get(int(m.group(2))) if m.group(1) == "saq" else 20 + dpad * int(m.group(2)) // 8
                              if m.group(1) == "caq" else float(r[0]["bytes_per_vector"]))
                        if by is not None and by <= bud[b]:
                            fam[m.group(1)][(by, int(m.group(2)))] = frontier(r)
                    elif lm and float(r[0]["bytes_per_vector"]) <= bud[b]:
                        fam["lib"][(float(r[0]["bytes_per_vector"]), int(lm.group(1)))] = frontier(r)
                for mth, arms in fam.items():
                    if not arms:
                        continue
                    wk = max(arms)                       # the widest configuration within the budget
                    for t in TARGETS:
                        w = qps_at(arms[wk], t)
                        v = [(q, key) for key, f in arms.items() for q in [qps_at(f, t)] if q is not None]
                        if w is not None and v:
                            bq, bk = max(v)
                            gain.setdefault((mth, name), []).append((bq / w, k, b, t, bk[1], wk[1]))
    print("| method | dataset | cells | a narrower configuration is faster in | largest gain |")
    print("|---|---|---|---|---|")
    for (mth, name), v in sorted(gain.items()):
        mx = max(v)
        print(f"| {mth} | {name} | {len(v)} | {sum(1 for x in v if x[0] > 1.005)} | {mx[0]:.2f} (k = {mx[1]}, B{mx[2]}, "
              f"recall {mx[3]}: {mx[4]} against {mx[5]} bits) |")
    print()
    for mth in ("ours", "saq", "lib", "caq"):
        v = [x for (m_, n_), vv in gain.items() if m_ == mth and "DEEP-96" not in n_ for x in vv]
        if not v:
            continue
        lo = [x for x in v if x[3] <= 0.9]
        print(f"- {mth}, the four multi-segment datasets: faster in {sum(1 for x in v if x[0] > 1.005)} of {len(v)} cells "
              f"({sum(1 for x in lo if x[0] > 1.005)} of {len(lo)} at recall <= 0.9), up to {max(v)[0]:.2f}x")


if __name__ == "__main__":
    main()
