"""The simulator (simulate_scan.py) against the counters of the engine (scripts/run/simulator.sh): the fraction of blocks that
survive stage 0, 1, ... and the refined vectors per query, at every k and nprobe of both.  Behind the bar: recall, QPS and the
cycles of the engine.
usage: python3 scripts/model/compare_counters.py <file with the lines of the engine runs> <dataset> <simulator json> <tag>=<first pass> ..."""
import json
import re
import sys


def main():
    log, ds, sim = sys.argv[1:4]
    runs = {}
    for line in open(log):
        m = re.match(r"(\S+) (\S+) k=(\d+) nprobe=(\d+) \| \[(?:era|seg2) stats\] blocks (\d+); abandoned after (?:segment|stage): (.*?); reached refinement ([\d.]+) \| "
                     r"\[(?:era|seg2) prof\] kcycles/query: (.*?) \| recall=([\d.]+) qps=([\d.]+) scanned=([\d.]+) refined=([\d.]+)", line)
        if m:
            runs[m.group(1), m.group(2), int(m.group(3)), int(m.group(4))] = {
                "left": [float(x.split(":")[1]) for x in m.group(6).split()], "cycles": {k: float(v) for k, v in (x.split("=") for x in m.group(8).split())},
                "recall": float(m.group(9)), "qps": float(m.group(10)), "refined": float(m.group(12))}
    designs, worst = {d["name"]: d["res"] for d in json.load(open(sim))["designs"]}, 0.0
    for tag, name in (x.split("=", 1) for x in sys.argv[4:]):
        for k in (10, 100):
            for p in (16, 64, 256):
                e, r = runs.get((ds, tag, k, p)), designs.get(name, {}).get(f"k{k}_np{p}")
                if e is None or r is None:
                    continue
                predicted = [x / r["blocks"][0] for x in r["blocks"][1:]]
                alive, measured = 1.0, []
                for x in e["left"][:-1]:
                    alive -= x
                    measured.append(alive)
                worst = max([worst] + [abs(x - y) for x, y in zip(measured, predicted)])
                c = e["cycles"]
                print(f"{ds} {tag:12s} k={k:3d} np={p:3d}: engine {' '.join(f'{x:.3f}' for x in measured)} ref {e['refined']:7.1f} | sim "
                      f"{' '.join(f'{x:.3f}' for x in predicted)} ref {r['refined']:7.1f} | recall {e['recall']:.4f} qps {e['qps']:6.0f} "
                      f"lead {c['lead-stage']:5.0f} other {c['other-stages']:5.0f} refine {c['refine']:4.0f}")
    print(f"largest |engine - simulator| stage fraction: {worst:.3f}")


if __name__ == "__main__":
    main()
