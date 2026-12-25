"""Time breakdown and stage survival on MSMARCO-10M, from the lines that scripts/run/profile.sh prints: per budget and
nprobe, for ERA (era) and for the uniform one-bit first pass in the same engine (uni),
  the share of the 32-vector blocks abandoned after each stage and reaching the refinement (engine counters, ERA_STATS);
  the cycles per query: fixed part (query transform, lookup tables, routing, per-cluster setup), stage 0, later stages and
  refinement (ERA_PROF), and the share of the first pass (stage 0 and later stages);
  the ratios uni / era of the first-pass cycles and of all cycles.
usage: [RESULTS=logs] python3 scripts/analysis/profile_10m.py [file with the lines]"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT  # noqa: E402

path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "10m", "prof_lines.txt")
rows = {}
for line in open(path):
    m = re.match(r"\S+ b(\d)_(era|uni) nprobe=(\d+) \| \[(?:seg2|era) stats\] blocks (\d+); abandoned after segment:((?: \d+:[\d.]+)+); "
                 r"reached refinement ([\d.]+) \| \[(?:seg2|era) prof\] kcycles/query:(.*?) \| recall=([\d.]+) qps=([\d.]+) scanned=([\d.]+) refined=([\d.]+)", line)
    if not m:
        continue
    b, arm, np_ = int(m.group(1)), m.group(2), int(m.group(3))
    ab = [float(x.split(":")[1]) for x in m.group(5).split()]
    cyc = {k: float(v) for k, v in (x.split("=") for x in m.group(7).split())}
    rows[(b, np_, arm)] = dict(ab=ab, ref=float(m.group(6)), cyc=cyc, recall=float(m.group(8)), qps=float(m.group(9)),
                               scanned=float(m.group(10)), refined=float(m.group(11)))

print("| B | nprobe | arm | recall | abandoned after stage 0 / 1 / 2 ... | reach refinement | refined per query | "
      "Mcycles: fixed | stage 0 | later stages | refine | total | first pass share | stage 0 share |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for (b, np_, arm), r in sorted(rows.items()):
    c = r["cyc"]
    fixed = c["pca"] + c["seg-prepare"] + c["routing"] + c["probe-setup"]
    fp = c["lead-stage"] + c["other-stages"]
    tot = fixed + fp + c["refine"]
    r.update(fixed=fixed, fp=fp, tot=tot)
    print(f"| B{b} | {np_} | {arm} | {r['recall']:.4f} | {' / '.join(f'{100 * x:.1f}%' for x in r['ab'])} | {100 * r['ref']:.1f}% | "
          f"{r['refined']:.0f} | {fixed / 1e3:.2f} | {c['lead-stage'] / 1e3:.2f} | {c['other-stages'] / 1e3:.2f} | {c['refine'] / 1e3:.2f} | "
          f"{tot / 1e3:.2f} | {100 * fp / tot:.1f}% | {100 * c['lead-stage'] / tot:.1f}% |")
print()
print("| B | nprobe | first pass uni / era | later stages uni / era | all cycles uni / era | routing share era | transform share era |")
print("|---|---|---|---|---|---|---|")
for (b, np_, arm), r in sorted(rows.items()):
    if arm != "era" or (b, np_, "uni") not in rows:
        continue
    u = rows[(b, np_, "uni")]
    print(f"| B{b} | {np_} | {u['fp'] / r['fp']:.2f} | {u['cyc']['other-stages'] / r['cyc']['other-stages']:.1f} | {u['tot'] / r['tot']:.2f} | "
          f"{100 * r['cyc']['routing'] / r['tot']:.1f}% | {100 * r['cyc']['pca'] / r['tot']:.1f}% |")
