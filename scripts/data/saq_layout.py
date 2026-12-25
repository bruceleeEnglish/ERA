"""SAQ's index files against the numbers that the experiments use: the segment plans (read from the files, which store the
dimensions and the bits of every segment) and the bytes per vector (scripts/model/layout.py), checked with the size of the file.

A file holds, for a plan with S segments (0-bit segments included) and vectors in blocks of 32:
  per slot of a block   8 B of factors per segment and d/8 B of one-bit code per coded segment
  per vector            the other planes, d (b - 1)/8 B per coded segment, rounded up to 16 B (one segment, CAQ: not rounded),
                        8 B of factors per segment, 4 B id
  once                  the routing table, the centroids and rotations of the segments, the variances, the cluster sizes
"residual" is the size of the file minus this model: a few hundred bytes of configuration.

usage: python scripts/data/saq_layout.py <SAQ's data folder of a dataset> [--plans "B:plan ..." --bytes "B:n ..."]
With --plans and --bytes, exit code 1 if an existing file differs from them.  The plans are those of ERA, whose codes have at most
9 bits per dimension: a segment for which SAQ stores more (GIST1M, B = 4 and 5) has 9."""
import argparse
import glob
import os
import re
import struct
import sys

import numpy as np

import vecs

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "model"))
from layout import caq_bytes, saq_bytes, up  # noqa: E402

NLIST = 4096
ERA_MAX_BITS = 9      # methods/era/plan.hpp


def read_plan(path, D):
    """[(dimensions, bits)]: per segment two 8-byte integers, followed by its rotation"""
    with open(path, "rb") as f:
        f.seek(24 + NLIST * D * 4 - 4096)      # shortly before the end of the routing table
        buf = f.read(12 << 20)
    segs, pos = [], 0
    while sum(d for d, _ in segs) < D:
        best = None
        for d in range(64, D - sum(x for x, _ in segs) + 1, 64):
            i = buf.find(struct.pack("<Q", d), pos)
            while i >= 0 and struct.unpack_from("<Q", buf, i + 8)[0] > 16:
                i = buf.find(struct.pack("<Q", d), i + 1)
            if i >= 0 and (best is None or i < best[0]):
                best = (i, d, struct.unpack_from("<Q", buf, i + 8)[0])
        if best is None:
            raise ValueError(f"{path}: no plan found")
        segs.append(best[1:])
        pos = best[0] + 16 + 4 * best[1] ** 2
    return segs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder")
    ap.add_argument("--plans", default="")
    ap.add_argument("--bytes", default="")
    a = ap.parse_args()
    plans, budget = (dict(e.split(":", 1) for e in x.split()) for x in (a.plans, a.bytes))
    name = os.path.basename(a.folder.rstrip("/"))
    D = vecs.shape(os.path.join(a.folder, name + "_base.fvecs"))[1]
    sizes = np.bincount(vecs.rows(os.path.join(a.folder, f"{name}_cluster_id_{NLIST}.ivecs"), dtype=np.int32)[:, 0], minlength=NLIST)
    n, slots = int(sizes.sum()), int(((sizes + 31) // 32).sum()) * 32
    bad = 0
    for path in sorted(glob.glob(os.path.join(a.folder, f"ivf{NLIST}_b*_caq_adj*pca.index"))):
        b, saq = re.search(r"_b(\d+)_", path).group(1), "_seg_" in path
        segs = read_plan(path, D)
        S, plan = len(segs), "-".join(f"{d}x{bits}" for d, bits in segs)
        era_plan = "-".join(f"{d}x{min(bits, ERA_MAX_BITS)}" for d, bits in segs)
        slot = 8 * S + sum(d // 8 for d, bits in segs if bits > 0)
        record = 8 * S + 4 + sum(d * (bits - 1) // 8 if S == 1 else up(d * (bits - 1) // 8, 16) for d, bits in segs if bits > 0)
        model = 24 + NLIST * D * 4 + D * 4 + 8 * NLIST + slots * slot + n * record + NLIST * D * 4 + 4 * sum(d * d for d, _ in segs)
        wrong = []
        if slot + record != (saq_bytes(plan) if saq else caq_bytes(D, segs[0][1])):
            wrong.append("scripts/model/layout.py computes other bytes")
        if saq and plans.get(b, era_plan) != era_plan:
            wrong.append("the experiments use " + plans[b])
        if saq and int(budget.get(b, slot + record)) != slot + record:
            wrong.append(f"the experiments use {budget[b]} B")
        if not 0 <= os.path.getsize(path) - model < 1024:
            wrong.append("the file has another layout")
        bad += len(wrong)
        print(f"{name} {'SAQ' if saq else 'CAQ'} B{b}: {plan}, {slot + record} B per vector; file {os.path.getsize(path)} B, "
              f"residual {os.path.getsize(path) - model} B" + "".join("  WRONG: " + w for w in wrong))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
