"""Chooses the length of E8Q's lookup tables (16, 32 or 64 entries) from the tuning queries (scripts/run/e8q.sh): the one with
the highest geometric mean of the QPS over all nprobe values and both k.  The codes are the same, so the recall of the three
must agree up to the rounding of the tables; the largest difference is printed, with a warning if it is 0.01 or more.
usage: python3 scripts/analysis/select_e8q.py <dir k = 10> <dir k = 100>  ->  "choose e16   e16=...  e32=...  e64=..." (QPS)"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import geomean, load  # noqa: E402


def select(folders):
    """the report, whose first line starts with "choose e<entries>\""""
    qps, rec = {}, {}
    for folder in folders:
        for tag, rs in load(folder).items():
            e = tag.rsplit("_", 1)[1]
            for r in rs:
                qps.setdefault(e, {})[r["k"], r["nprobe"]] = float(r["qps"])
                rec.setdefault(e, {})[r["k"], r["nprobe"]] = float(r["recall"])
    if set(qps) != {"e16", "e32", "e64"} or len({frozenset(v) for v in qps.values()}) != 1:
        sys.exit("incomplete tuning run")
    score = {e: geomean(list(v.values())) for e, v in qps.items()}
    spread = max(max(r[key] for r in rec.values()) - min(r[key] for r in rec.values()) for key in rec["e16"])
    best = max(score, key=score.get)
    report = (f"choose {best}   " + "  ".join(f"{e}={v:.0f}" for e, v in sorted(score.items()))
              + f"   (geometric mean of the QPS over {len(qps[best])} points; largest difference in recall {spread:.4f})")
    if spread >= 0.01:
        report += "\nWARNING: the codes are the same, so the recall of the three layouts should be too; look at the tuning run"
    return report


if __name__ == "__main__":
    print(select(sys.argv[1:]))
