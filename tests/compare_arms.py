"""Compares the arm files of two result folders, arm by arm (order, tags and configurations).
usage: python3 tests/compare_arms.py <logs> <dry run>"""
import glob
import os
import re
import sys


def canonical(arm):
    """configuration of an arm, independent of its spelling (methods/era/era_arm.hpp)"""
    f = arm.split(":")
    if f[0] == "saq":
        return "saq", f[1], tuple(sorted(f[2:]))
    if f[0] not in ("era", "base", "seg2x"):
        return tuple(f)
    if f[0] == "era":
        plan, L, M, flags = f[1], int(f[2]), int(f[3]), f[4] if len(f) > 4 else "csr8h"
        mode, sketch = "pooled", f"ts{M}z2.5" if M else ""
    elif f[0] == "base":
        plan, L, mode, sketch, flags = f[1], 1, "base", "", f[2] if len(f) > 2 else "csr8"
    else:
        flags, plan, mode, sketch = f[1], f[2], f[3] if len(f) > 3 else "p1", f[4] if len(f) > 4 else ""
        L = int((re.findall("[2-6]", flags) or ["3"])[0]) if mode == "p1" else 1
        mode, flags = "base" if mode == "saq" else "pooled", re.sub("[2-6gq0]", "", flags)
    return plan, L, mode, sketch, "".join(sorted(flags))


def arms(path):
    text = open(path).read().split("arms:", 1)[1].strip()
    return [(tag, canonical(arm)) for tag, arm in (x.split("=", 1) for x in text.split(","))]


def main():
    logs, dry = sys.argv[1:3]
    n = bad = 0
    used = set()
    for f in sorted(glob.glob(os.path.join(logs, "**", "arms*.txt"), recursive=True)):
        rel = os.path.relpath(f, logs)
        if re.match(r"10m/ho/final/.*arms_b[235]\.txt", rel):
            continue                                              # superseded by final_edge (docs/LOGS.md)
        new = rel.replace("final_edge", "final").replace("final_repeat", "final").replace("arms.txt", "arms_all.txt")
        n += 1
        used.add(new)
        g = os.path.join(dry, new)
        if not os.path.exists(g):
            bad += 1
            print("missing in the dry run:", new)
        elif arms(f) != arms(g):
            bad += 1
            print("different:", rel)
            for x, y in zip(arms(f), arms(g)):
                if x != y:
                    print("   logged", x, "\n   now   ", y)
                    break
    extra = [r for r in (os.path.relpath(x, dry) for x in glob.glob(os.path.join(dry, "**", "arms*.txt"), recursive=True))
             if r not in used and "/prof/" not in r]
    print(f"{n} logged arm files, {bad} differ; {len(extra)} runs of the dry run without a logged arm file" + "".join("\n   " + x for x in sorted(extra)))
    return 1 if bad or extra else 0


if __name__ == "__main__":
    sys.exit(main())
