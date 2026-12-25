"""Tables of MSMARCO-10M (scripts/run/report.sh -> <results>/10m/{rq,ho}): per query set (rq: the TREC-DL queries, ho:
held-out passages), thread count, k and memory budget B, the QPS at recall 0.8, 0.85, 0.9, 0.95 and 0.97 of ERA ("ours"),
SAQ, CAQ and RaBitQ-Library, and the ratios.  "-" = the recall is not reached in the nprobe sweep; "oursn / saqn" = the PCA
of the query is done before the timed region (the protocol of SAQ's paper; held-out passages only).

Memory per vector is defined alike for every method: codes, factors and the id; no centroid tables, no rotation matrices, no
padding of the last block of a cluster.  A method counts at budget B only if it needs at most SAQ's bytes.  Every method is
taken with ONE configuration per budget, the one with the most bits within it: ERA and SAQ the configuration selected for B
on the tuning queries, CAQ and RaBitQ-Library B bits.  BASELINE_RULE=fastest is the one-sided robustness check: the two
baselines may use, at every recall level, the fastest of all their configurations within the budget, ERA and SAQ may not.
A budget that was run again after SAQ's grid of m was extended (ho/final_edge) is read from there only, all of its arms.
usage: [RESULTS=logs] python3 scripts/analysis/summary_10m.py [folder] > summary.md"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT, frontier, load, qps_at  # noqa: E402

TARGETS = (0.8, 0.85, 0.9, 0.95, 0.97)
RULE = os.environ.get("BASELINE_RULE", "widest")     # widest (the paper) | fastest (robustness check)
assert RULE in ("widest", "fastest"), RULE
D = 1024
SAQ_BYTES = {2: 300, 3: 444, 4: 572, 5: 708}        # SAQ's index layout with its plans (scripts/data/saq_layout.py)


def caq_bytes(b):
    """CAQ's index layout: one segment, b bits per dimension, 16 B of factors, 4 B id"""
    return 20 + D * b // 8


def fmt(x):
    return "-" if x is None else f"{x:.0f}"


def ratio(a, b):
    return "-" if a is None or b is None else f"{a / b:.2f}"


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "10m")
    print("Comparison rule: " + ("every method with its widest configuration within the budget (ours and SAQ: the selected one)"
                                 if RULE == "widest" else "ours and SAQ with the selected configuration; RaBitQ-Library and CAQ at "
                                 "every recall level with the fastest of their configurations within the budget") + ".\n")
    for qs, ds, name in (("rq", "msmarco10m_rq", "TREC-DL queries (report rows 500-1676)"),
                         ("ho", "msmarco10m", "held-out passages (report rows 500-999)")):
        if not os.path.isdir(os.path.join(root, qs)):
            continue
        budget = SAQ_BYTES
        sel = open(os.path.join(root, qs, "selection.txt")).read() if os.path.exists(os.path.join(root, qs, "selection.txt")) else ""
        print(f"## MSMARCO-10M, {name}\n")
        m = re.search(r'SAQM="([^"]*)" OURSC="([^"]*)"', sel)
        if m:
            print(f"Selected on the tuning rows: SAQ m per B `{m.group(1)}`; ours `{m.group(2)}`.\n")
        se = os.path.join(root, qs, "selection_edge.txt")
        me = re.findall(r'SAQM="([^"]*)" OURSC="([^"]*)"', open(se).read()) if os.path.exists(se) else []
        if me:
            print(f"With SAQ's m grid extended by 16 and 24 (selection_edge.txt): SAQ m per B `{me[-1][0]}`.\n")
        print("Memory budget per B (SAQ's bytes per vector): " + ", ".join(f"B{b} {v} B" for b, v in sorted(budget.items())) + "\n")
        redone = [b for b in sorted(budget) if os.path.exists(os.path.join(root, qs, "final_edge", f"{ds}_k100", f"ours_b{b}.csv"))]
        if redone:
            print(f"Redone with SAQ's extended grid of m (10m/{qs}/final_edge, every arm again in one process): "
                  + ", ".join(f"B{b}" for b in redone) + f"; the other B from 10m/{qs}/final.\n")
        for mode, suf in (("one query thread", ""), ("16 query threads", "_mt16")):
            for k in (10, 100):
                first = load(os.path.join(root, qs, "final", f"{ds}{suf}_k{k}"))
                edge = load(os.path.join(root, qs, "final_edge", f"{ds}{suf}_k{k}"))
                if not first and not edge:
                    continue
                print(f"### {mode}, k = {k}\n")
                print("| B | method | B/vector | max recall | " + " | ".join(f"QPS@{t}" for t in TARGETS) + " |")
                print("|---|---|---|---|" + "---|" * len(TARGETS))
                ratios = []
                for b in sorted(budget):
                    # a B redone in final_edge is read from there only (its arms ran together in one process)
                    arms = edge if b in redone else first
                    fam, narrower = {}, {"lib": [], "caq": []}
                    for tag, r in arms.items():
                        mm = re.match(r"(ours|oursn|saq|saqn|caq)_b(\d+)$", tag)
                        lm = re.match(r"lib_(\d+)bit$", tag)
                        if mm and int(mm.group(2)) == b:
                            meth = mm.group(1)
                            by = (budget[b] if meth in ("saq", "saqn") else caq_bytes(b)
                                  if meth == "caq" else float(r[0]["bytes_per_vector"]))
                            fam[meth] = (r, by)
                        elif mm and mm.group(1) == "caq" and int(mm.group(2)) < b:
                            if caq_bytes(int(mm.group(2))) <= budget[b]:
                                narrower["caq"].append(r)     # CAQ with fewer bits: also within this budget
                        elif lm and float(r[0]["bytes_per_vector"]) <= budget[b]:
                            # the library: every bit width within this budget; the row shows the largest
                            narrower["lib"].append(r)
                            if "lib" not in fam or float(fam["lib"][0][0]["bytes_per_vector"]) < float(r[0]["bytes_per_vector"]):
                                fam["lib"] = (r, float(r[0]["bytes_per_vector"]))
                    if not any(mt in fam for mt in ("ours", "saq", "caq")):
                        continue   # this B has not run yet (the library arms alone are not tied to a B)
                    q = {}
                    for meth in ("ours", "saq", "caq", "lib", "oursn", "saqn"):
                        if meth not in fam:
                            continue
                        r, by = fam[meth]
                        fr = frontier(r)
                        q[meth] = [qps_at(fr, t) for t in TARGETS]
                        if RULE == "fastest" and meth in narrower and not (by is not None and by > budget[b] + 1e-9):
                            # the fastest configuration within the budget at each recall level
                            for r2 in narrower[meth]:
                                q2 = [qps_at(frontier(r2), t) for t in TARGETS]
                                q[meth] = [y if x is None else x if y is None else max(x, y) for x, y in zip(q[meth], q2)]
                        over = by is not None and by > budget[b] + 1e-9
                        label = {"lib": f"RaBitQ-Library ({r[0].get('bits_per_dim', '?')} bit)"}.get(meth, meth)
                        print(f"| B{b} | {label}{' (over budget)' if over else ''} | {fmt(by)} | {max(p[0] for p in fr):.4f} | "
                              + " | ".join(fmt(v) for v in q[meth]) + " |")
                    for other in ("saq", "caq", "lib"):
                        if "ours" in q and other in q:
                            ratios.append((b, other, [ratio(x, y) for x, y in zip(q["ours"], q[other])]))
                    if "oursn" in q and "saqn" in q:
                        ratios.append((b, "saq, PCA untimed", [ratio(x, y) for x, y in zip(q["oursn"], q["saqn"])]))
                print()
                print("| B | ours / | " + " | ".join(f"@{t}" for t in TARGETS) + " |")
                print("|---|---|" + "---|" * len(TARGETS))
                for b, other, rs in ratios:
                    print(f"| B{b} | {other} | " + " | ".join(rs) + " |")
                print()


if __name__ == "__main__":
    main()
