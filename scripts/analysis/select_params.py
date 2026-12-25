"""Selection of the free parameters on the tuning queries (rows 0-499), one rule for SAQ and for ERA.

For every method and every budget B, the candidates are SAQ's pruning multiplier m in {2, 3, 4, 6, 8, 12} (and {16, 24} if
12, the edge of the grid, is chosen) and ERA's first pass l<L>[s<M>z2.5] (L lead planes, M sketch bits).  In this order:
  1. an ERA candidate that needs more memory than SAQ at that budget is dropped (--budget-bytes, --tol 0: strict);
  2. a candidate whose highest recall over the nprobe sweep is more than --ceiling (0.005) below the best candidate's, at
     k = 10 or at k = 100, is dropped: a parameter must not trade reachable recall for speed;
  3. of the rest, the candidate with the largest geometric mean of the QPS at recall 0.8, 0.85, 0.9 and 0.95, pooled over
     k = 10 and k = 100, is chosen.  A level counts only if every remaining candidate reaches it.
The coefficient of the sketch's bound is a constant of the method (--z 2.5), not a tuned parameter.

Amendments, each made before the report queries of the affected runs were read (docs/PROTOCOL.md):
  2026-11-27  a candidate that reaches none of the four levels at either k is dropped first;
  2026-12-05  the sketch coefficient is fixed to 2.5: the levels stop at recall 0.95, so the rule could not see that 1.9 is
              about 2% faster only because it lowers the reachable recall;
  2026-12-06  the recall-ceiling protection of step 2, for both methods, and the strict budget;
  2026-12-08  if no candidate reaches a level (DEEP-96 at B2), the one with the highest recall ceiling is taken, ties broken
              by its QPS there.  Such a budget has no entry at the reported recall levels.

usage: python3 scripts/analysis/select_params.py [--budget-bytes "B:x ..."] [--tol t] [--ceiling d] [--z c]
       <dir_k10> <dir_k100> [more directories, in the order k10, k100]        -> one line per method and budget"""
import glob
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import frontier, qps_at, rows  # noqa: E402

TARGETS = (0.8, 0.85, 0.9, 0.95)


def select(dirs, budget=None, tol=0.0, ceiling=None, zfix=None):
    """-> (report lines, {(method, B): chosen setting})"""
    budget, lines, choice = budget or {}, [], {}
    say = lines.append
    groups = {}   # (method, B) -> {setting: [frontier per k]}
    over = {}
    zdrop = {}
    for d in dirs:
        for p in glob.glob(os.path.join(d, "*.csv")):
            tag = os.path.basename(p)[:-4]
            m = re.match(r"(saq|ours)_b(\d+)_([A-Za-z0-9.]+)$", tag)
            if not m:
                continue
            r = rows(p)
            b = int(m.group(2))
            zc = re.search(r"z([\d.]+)$", m.group(3))
            if m.group(1) == "ours" and zfix is not None and zc and abs(float(zc.group(1)) - zfix) > 1e-9:
                zdrop.setdefault(b, set()).add(m.group(3))
                continue
            if m.group(1) == "ours" and b in budget and float(r[0]["bytes_per_vector"]) > (1 + tol) * budget[b]:
                over.setdefault(b, set()).add(f"{m.group(3)} ({float(r[0]['bytes_per_vector']):.0f} B > {budget[b]:.0f} B)")
                continue
            groups.setdefault((m.group(1), b), {}).setdefault(m.group(3), []).append(frontier(r))
    for b in sorted(zdrop):
        say(f"ours B{b}: sketch coefficient fixed to {zfix:g}, not candidates: " + ", ".join(sorted(zdrop[b])))
    for b in sorted(over):
        say(f"ours B{b}: over SAQ's memory, dropped: " + ", ".join(sorted(over[b])))
    for (meth, b) in sorted(groups):
        cand = groups[(meth, b)]
        dropped = [s for s, frs in cand.items() if not any(qps_at(f, t) for f in frs for t in TARGETS)]
        cand = {s: frs for s, frs in cand.items() if s not in dropped}
        if not cand:    # no candidate reaches a level
            allc = groups[(meth, b)]
            tops = {s: [max(p[0] for p in f) for f in frs] for s, frs in allc.items()}
            qtop = {s: sum(math.log(max(p[1] for p in f if p[0] >= max(q[0] for q in f) - 1e-12)) for f in frs)
                    for s, frs in allc.items()}
            best = choice[(meth, b)] = max(allc, key=lambda s: (round(sum(tops[s]), 4), qtop[s]))
            say(f"{meth} B{b}: choose {best}   no setting reaches a target recall (highest recall "
                  + ", ".join(f"{s} {'/'.join(f'{v:.4f}' for v in tops[s])}" for s in sorted(tops))
                  + "); taken by the highest recall, then by the QPS there")
            continue
        if ceiling is not None and cand:
            nk = max(len(frs) for frs in cand.values())
            top = [max(max(p[0] for p in frs[ki]) for frs in cand.values() if ki < len(frs)) for ki in range(nk)]
            low = {s: [round(max(p[0] for p in frs[ki]), 4) for ki in range(len(frs))] for s, frs in cand.items()
                   if any(max(p[0] for p in frs[ki]) < top[ki] - ceiling for ki in range(len(frs)))}
            if low:
                say(f"{meth} B{b}: recall ceiling more than {ceiling:g} below the best ({', '.join(f'{t:.4f}' for t in top)}), "
                      f"dropped: " + ", ".join(f"{s} ({'/'.join(f'{v:.4f}' for v in vs)})" for s, vs in sorted(low.items())))
                cand = {s: frs for s, frs in cand.items() if s not in low}
        scores = {}
        for s, frs in cand.items():
            logs = []
            for ki, _ in enumerate(frs):
                for t in TARGETS:
                    vals = [qps_at(c[ki], t) if ki < len(c) else None for c in cand.values()]
                    if all(vals):
                        logs.append(math.log(qps_at(frs[ki], t)))
            scores[s] = math.exp(sum(logs) / len(logs)) if logs else 0.0
        best = choice[(meth, b)] = max(scores, key=scores.get)
        say(f"{meth} B{b}: choose {best}   " + "  ".join(f"{s}={v:.0f}" for s, v in sorted(scores.items())) +
              (f"   (dropped, no target reached: {', '.join(sorted(dropped))})" if dropped else ""))

    return lines, choice


def main():
    dirs, opt = sys.argv[1:], {}
    while dirs and dirs[0] in ("--budget-bytes", "--tol", "--ceiling", "--z"):
        opt[dirs[0]] = dirs[1]
        dirs = dirs[2:]
    lines, _ = select(dirs, {int(e.split(":")[0]): float(e.split(":")[1]) for e in opt.get("--budget-bytes", "").split()},
                      float(opt.get("--tol", 0)), float(opt["--ceiling"]) if "--ceiling" in opt else None,
                      float(opt["--z"]) if "--z" in opt else None)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
