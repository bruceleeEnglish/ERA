"""Bytes per vector of the index layouts, computed from the segment plan alone.

The memory of an index is defined alike for every method: codes, factors and the id of a vector; no centroid tables, no
rotation matrices, no padding of the last block of a cluster.  A plan is written "192x8-384x5-256x2-192x0": segments of
<dimensions>x<bits per dimension>, 0 bits = the segment is not coded.

  ERA, base   methods/era/era_index.hpp.  Blocks of 32 vectors hold what a scan stage reads, records what a refinement reads:
                first stage   L planes of the lead, the sketch, their factors, the energy of the dimensions without a code
                later stages  one plane per segment with its factors
                record        the remaining planes of every segment with two factors, the first plane of the lead's code if
                              the first stage holds a separate L-plane code of the lead (L >= 2), the id
  SAQ         saqlib/quantization/cluster_data.hpp: per segment (0-bit segments included) 16 B of factors, per coded segment
              d/8 B of one-bit code and the other planes rounded up to 16 B, 4 B id; checked against its index files by
              scripts/data/saq_layout.py
  CAQ         the same with one segment, whose other planes are not rounded

usage: python3 scripts/model/layout.py <plan> [...]        layouts of a plan: base, ERA with L = 1..3, SAQ with this plan
       python3 scripts/model/layout.py --check [logs]      recomputes the bytes of every ERA and base arm in the result files"""
import csv
import glob
import os
import re
import sys


def up(x, m):
    return -(-x // m) * m


def parse_plan(plan):
    """[(dimensions, bits, stored dimensions)]; "96x4p128" stores 96 dimensions in a 128-d rotation"""
    out = []
    for s in plan.split("-"):
        m = re.fullmatch(r"(\d+)x(\d+)(?:p(\d+))?", s)
        if not m:
            raise ValueError(f"segment {s!r}")
        d, b, p = int(m.group(1)), int(m.group(2)), m.group(3)
        out.append((d, b, int(p) if p else up(d, 32)))
    return out


def era_bytes(plan, lead_planes=1, sketch_bits=0, half_factors=True):
    """bytes per vector of ERA (half_factors: first-pass factors in 16 bits); lead_planes = 1 without a sketch and with 32-bit
    factors is the base variant, which stores the same codes"""
    segs = parse_plan(plan)
    coded = [(p, b) for _, b, p in segs if b > 0]
    dropped = any(b == 0 for _, b, _ in segs)
    h = 2 if half_factors else 4
    first = 4 * lead_planes * coded[0][0] + 96 * h + (128 if dropped else 0)
    first += 4 * sketch_bits + 96 * h if sketch_bits else 128 * (len(coded) - 1)          # without a sketch: the tail norms
    block = up(first, 64)
    for i, (p, _) in enumerate(coded[1:]):
        norms = 128 * (len(coded) - 2) if sketch_bits and i == 0 else 0                    # with a sketch: one stage later
        block += up(4 * p + 96 * h + norms, 64)
    record = sum(p * (b - 1) // 8 + 8 for p, b in coded if b > 1) + (coded[0][0] // 8 if lead_planes >= 2 else 0) + 4
    return block / 32 + record


def saq_bytes(plan):
    segs = parse_plan(plan)
    coded = [(d, b) for d, b, _ in segs if b > 0]
    return 16 * len(segs) + sum(d // 8 + up(d * (b - 1) // 8, 16) for d, b in coded) + 4


def caq_bytes(dims, bits):
    return 16 + dims * bits // 8 + 4


def arm_layout(arm):
    """(plan, L, M, half factors) of an arm of ann_interleaved in any of its spellings (methods/era/era_arm.hpp), or None"""
    f = arm.split(":")
    if f[0] == "era":
        return f[1], int(f[2]), int(f[3]), len(f) < 5 or "h" in f[4]
    if f[0] == "base":
        return f[1], 1, 0, len(f) > 2 and "h" in f[2]
    if f[0] == "seg2x":
        flags, plan, mode = f[1], f[2], f[3] if len(f) > 3 else "p1"
        lead = int((re.findall(r"[2-6]", flags) or ["3"])[0]) if mode == "p1" else 1
        m = re.match(r"t[gcs](\d+)", f[4]) if len(f) > 4 else None
        return plan, lead, int(m.group(1)) if m else 0, "h" in flags
    return None


def check(root):
    """every arm of every result folder: the bytes in its CSV file against era_bytes"""
    seen, bad, files = set(), 0, 0
    for path in glob.glob(os.path.join(root, "**", "arms*.txt"), recursive=True):
        for arm in open(path).read().split("arms:", 1)[1].strip().split(","):
            tag, spec = arm.split("=", 1)
            layout, f = arm_layout(spec), os.path.join(os.path.dirname(path), tag + ".csv")
            if layout is None or not os.path.exists(f):
                continue
            head, first = list(csv.reader(open(f)))[:2]
            first = first[len(first) - len(head):]          # the method name may contain commas
            logged, files = float(first[head.index("bytes_per_vector")]), files + 1
            seen.add(layout)
            if abs(era_bytes(*layout) - logged) > 1e-6:
                bad += 1
                print(f"{f}: logged {logged}, computed {era_bytes(*layout)} for {layout}")
    print(f"{files} result files of ERA and the base variant, {len(seen)} different layouts, {bad} differ from the computed bytes")
    return 1 if bad or not files else 0


def main():
    if sys.argv[1:2] == ["--check"]:
        return check(sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "logs"))
    if len(sys.argv) < 2:
        print(__doc__)
        return 1
    for plan in sys.argv[1:]:
        lead = (1, 2, 3)
        print(f"{plan}: SAQ {saq_bytes(plan)} B, base variant {era_bytes(plan, half_factors=False):g} B, ERA without a sketch "
              + ", ".join(f"L = {L}: {era_bytes(plan, L):g} B" for L in lead)
              + (", with 64 sketch bits " + ", ".join(f"{era_bytes(plan, L, 64):g} B" for L in lead) if sum(b > 0 for _, b, _ in parse_plan(plan)) > 1 else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
