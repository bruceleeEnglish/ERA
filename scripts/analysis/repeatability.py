"""How well the measurements repeat: arms that several processes of the logs measured on the same queries (the selected
configurations occur in the report, in the ablation, in the multiplier and in the E8Q runs), compared at equal recall; and the
spread of the timed rounds inside a process.
usage: [RESULTS=logs] python3 scripts/analysis/repeatability.py"""
import collections
import glob
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT, frontier, qps_at, rows  # noqa: E402

LEVELS = (0.8, 0.85, 0.9, 0.95, 0.97)


def show(what, v):
    v = sorted(v)
    if not v:
        return print(f"{what}: nothing to compare")
    print(f"{what}: median {100 * statistics.median(v):.1f}%, 95% of them below {100 * v[int(0.95 * len(v))]:.1f}%, largest {100 * v[-1]:.1f}%")


def main():
    arms, rounds = collections.defaultdict(list), []
    for path in glob.glob(os.path.join(ROOT, "**", "arms*.txt"), recursive=True):
        folder = os.path.dirname(path)
        parts = os.path.relpath(folder, ROOT).split(os.sep)
        if any(p.startswith(("tune", "prof")) or "_mt" in p for p in parts):      # other queries, other settings
            continue
        for arm in open(path).read().split("arms:", 1)[1].strip().split(","):
            tag, spec = arm.split("=", 1)
            f = os.path.join(folder, tag + ".csv")
            if os.path.exists(f):
                r = rows(f)
                arms[(r[0]["dataset"], r[0]["k"], spec)].append(frontier(r))
                rounds += [float(x["time_max_s"]) / float(x["time_min_s"]) - 1 for x in r]
    spread, n = [], 0
    for curves in arms.values():
        if len(curves) > 1:
            n += 1
            for t in LEVELS:
                q = [x for x in (qps_at(c, t) for c in curves) if x]
                if len(q) > 1:
                    spread.append(max(q) / min(q) - 1)
    show(f"{n} arms in two or more processes, {len(spread)} recall levels, largest over smallest QPS - 1", spread)
    show(f"{len(rounds)} measurements, slowest over fastest round of a process - 1", rounds)


if __name__ == "__main__":
    main()
