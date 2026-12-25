"""Re-applies the selection rule (select_params.py) to the logged tuning runs and compares the choices with the ones the
report runs used (the last SAQM / OURSC line of every selection*.txt).  The same for the tables of E8Q (select_e8q.py).
usage: [RESULTS=logs] python3 scripts/analysis/check_selection.py"""
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT  # noqa: E402
from select_e8q import select as select_e8q  # noqa: E402
from select_params import select  # noqa: E402


def main():
    bad = n = 0
    for f in sorted(glob.glob(os.path.join(ROOT, "*", "*", "selection*.txt"))):
        d = os.path.dirname(f)
        if os.path.basename(os.path.dirname(d)) == "e8q":
            now, logged = (x.split()[1] for x in (select_e8q(sorted(glob.glob(os.path.join(d, "tune", "*_k*")))), open(f).read()))
            bad, n = bad + (now != logged), n + 1
            print(f"{os.path.relpath(f, ROOT)}: tables of E8Q with {logged[1:]} entries" + ("" if now == logged else f", now {now[1:]}"))
            continue
        saqm, ours, bud = (dict(e.split(":") for e in x.split()) for x in
                           re.findall(r'SAQM="([^"]*)" OURSC="([^"]*)" BUDGET="([^"]*)"', open(f).read())[-1])
        # selection.txt of the held-out passages was made before SAQ's grid was extended (selection_edge.txt)
        edge = os.path.exists(os.path.join(d, "tuneAedge")) and not (os.path.basename(f) == "selection.txt" and
                                                                     os.path.exists(os.path.join(d, "selection_edge.txt")))
        diff = []
        for b in sorted(saqm):
            dirs = [x for t in ["tuneA"] + (["tuneAedge"] if edge else []) + ["tuneB"] for k in (10, 100)
                    for x in glob.glob(os.path.join(d, t, f"*_k{k}_p{b}"))]
            _, choice = select(dirs, {int(x): float(y) for x, y in bud.items()}, 0.0, 0.005, 2.5)
            got = choice[("saq", int(b))][1:], choice.get(("ours", int(b)), ours[b])     # one candidate only: not tuned
            n += 1
            if got != (saqm[b], ours[b]):
                diff.append(f"B{b}: logged m{saqm[b]} {ours[b]}, now m{got[0]} {got[1]}")
        bad += len(diff)
        print(f"{os.path.relpath(f, ROOT)}: " + (", ".join(f"B{b} m = {saqm[b]}, {ours[b]}" for b in sorted(saqm)) if not diff else "; ".join(diff)))
    print(f"{n} choices, {bad} differ from the logged ones")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
