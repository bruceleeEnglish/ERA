"""Reading of the result files and interpolation on QPS-recall curves, shared by all analysis scripts.

A result file is one CSV per arm (docs/LOGS.md).  The curve of an arm is the Pareto frontier of its (recall, QPS) points
over the nprobe sweep; the QPS at a recall level is interpolated on it, linearly in log QPS between neighboring points."""
import csv
import math
import os

# the folder that holds 10m/, 1m/, scale/, saqm/, variance/, codes/: the shipped logs, or RESULTS=runs for new runs
ROOT = os.environ.get("RESULTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "logs"))


def rows(path):
    """list of dicts, one per nprobe value (the method field may contain commas)"""
    rd = csv.reader(open(path))
    head = next(rd)
    out = []
    for r in rd:
        extra = len(r) - len(head)
        if extra > 0:
            r = r[:1] + [",".join(r[1:2 + extra])] + r[2 + extra:]
        out.append(dict(zip(head, r)))
    return out


def frontier(rs):
    """Pareto frontier of (recall, QPS, row), by increasing recall"""
    pts = sorted(((float(r["recall"]), float(r["qps"]), r) for r in rs), key=lambda p: (-p[0], -p[1]))
    out, best = [], -1.0
    for rec, qps, r in pts:
        if qps > best:
            out.append((rec, qps, r))
            best = qps
    return sorted(out, key=lambda p: p[0])


def qps_at(front, target):
    """QPS at a recall level, None if the curve does not reach it"""
    if not front or front[-1][0] < target:
        return None
    for i, (rec, qps, _) in enumerate(front):
        if rec >= target:
            if i == 0:
                return qps
            r0, q0, _ = front[i - 1]
            f = (target - r0) / max(rec - r0, 1e-12)
            return math.exp(math.log(q0) + f * (math.log(qps) - math.log(q0)))
    return None


def geomean(v):
    return math.exp(sum(map(math.log, v)) / len(v))


def load(folder):
    """{arm tag: rows} of one result folder"""
    out = {}
    if os.path.isdir(folder):
        for f in sorted(os.listdir(folder)):
            if f.endswith(".csv"):
                r = rows(os.path.join(folder, f))
                if r:
                    out[f[:-4]] = r
    return out
