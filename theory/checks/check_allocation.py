"""The optimal read allocation against exhaustive search.
  1. the staircase rho(lambda) attains the minimum of delta^2 K(rho) + lambda rho over the whole menu, for random energy
     densities and prices, for both menus in use (sign prefix and simplex code below one bit, grid planes above)
  2. one bit per dimension everywhere is of this form exactly if max delta^2 / min delta^2 < theta_2 / theta_1
  3. "L planes of the lead and M bits of the tail" is of this form exactly in the interval of the design rule
  4. budgets between the steps (theory/README.md, section 5): for the measured scales of every segment plan of the paper, the
     exact optimum over all allocations of whole bits against the best rho(lambda) within the same budget
  5. stage 0 of ERA (whole planes of the lead, a simplex sketch of the tail) against the best split of the same number of bits
     between lead and tail, for the selected configurations with a sketch
usage: python3 theory/checks/check_allocation.py [logs/variance]          (numpy; about half a minute)"""
import json
import math
import os
import sys

import numpy as np

KAPPA = {1: math.pi / 2 - 1, 2: 0.131, 3: 0.0355, 4: 0.0100}
NAMES = [("gist", "GIST"), ("openai", "OpenAI-1536"), ("deep256", "DEEP-256"), ("msmarco1m_b23", "MSMARCO-1M"), ("msmarco1m", "MSMARCO-1M"),
         ("msmarco10m", "MSMARCO-10M")]
# the selected configurations with a sketch: dataset, budget, plan, L, M
STAGE0 = [("gist", "GIST", 2, "64x8-192x4-256x2-448x0", 2, 64), ("gist", "GIST", 4, "64x9-192x6-320x4-256x2-128x0", 3, 96),
          ("openai", "OpenAI-1536", 2, "128x6-256x4-576x2-576x0", 1, 128), ("openai", "OpenAI-1536", 3, "128x7-256x5-448x3-448x2-256x0", 1, 96),
          ("msmarco1m", "MSMARCO-1M", 4, "192x8-384x5-256x2-192x0", 1, 128), ("msmarco10m", "MSMARCO-10M", 2, "128x5-448x3-448x0", 1, 64),
          ("msmarco10m", "MSMARCO-10M", 3, "192x6-384x4-128x2-320x0", 1, 64), ("msmarco10m", "MSMARCO-10M", 4, "192x8-384x5-256x2-192x0", 1, 64),
          ("msmarco10m", "MSMARCO-10M", 5, "128x9-256x7-320x5-192x2-128x0", 1, 96)]
rng = np.random.default_rng(0)


def thresholds(c, rho0):
    gain = [(c / rho0 - 1 - KAPPA[1]) / (1 - rho0) if rho0 < 1 else c] + [KAPPA[L - 1] - KAPPA[L] for L in (2, 3, 4)]
    assert c / rho0 ** 2 >= gain[0] >= gain[1] >= gain[2] >= gain[3] > 0
    return [rho0 ** 2 / c] + [1 / g for g in gain] + [math.inf]


def staircase(delta, lam, c, rho0, th):
    t = delta ** 2 / lam
    if t < th[0]:
        return delta * math.sqrt(c / lam)
    return rho0 if t < th[1] else max(L for L in (1, 2, 3, 4) if t >= th[L])


def variance_factor(rho, c):
    return KAPPA[rho] if isinstance(rho, int) else c / rho - 1


def exhaustive(scales, dims, budget, c):
    """smallest variance for every number of bits up to the budget: sum_s w_s^2 K / (d_s - 1) by dynamic programming"""
    best = None
    for m2, d in zip(scales, dims):
        options = [(i, m2 * (c * d / i - 1) / (d - 1)) for i in range(1, min(d, budget) + 1)]
        options += [(L * d, m2 * KAPPA[L] / (d - 1)) for L in (2, 3, 4) if L * d <= budget]
        new = np.full(budget + 1, np.inf)
        for i, v in options:
            new[i:] = np.minimum(new[i:], v if best is None else best[:budget + 1 - i] + v)
        best = new
    return best


def main():
    for c, rho0 in ((math.pi / 2, 1.0), (1.2024, 0.25)):
        th, grid, worst = thresholds(c, rho0), np.linspace(1e-4, rho0, 20001), -math.inf
        for _ in range(4000):
            delta, lam = 10 ** rng.uniform(-2, 1), 10 ** rng.uniform(-3, 2)
            r = staircase(delta, lam, c, rho0, th)
            brute = min(float((delta ** 2 * (c / grid - 1) + lam * grid).min()), min(delta ** 2 * KAPPA[L] + lam * L for L in KAPPA))
            worst = max(worst, (delta ** 2 * variance_factor(r, c) + lam * r) / brute - 1)
        print(f"1. c = {c:.4f}, rho_0 = {rho0}: theta_0..theta_4 = {[round(x, 3) for x in th[:5]]}; staircase / exhaustive search - 1 is at most {worst:.1e}")
    th, wrong = thresholds(math.pi / 2, 1.0), 0
    for _ in range(20000):
        d2 = 10 ** rng.uniform(-2, 2, rng.integers(2, 6))
        wrong += (d2.max() / th[2] < d2.min() / th[1]) != (d2.max() / d2.min() < th[2] / th[1])
    print(f"2. one bit everywhere is optimal at some price iff the densities differ by less than {math.sqrt(th[2] / th[1]):.3f}: {wrong} mismatches in 20000")
    wrong = n = 0
    for _ in range(20000):
        d1, WT, lam = rng.integers(32, 257), 10 ** rng.uniform(-1, 0.5), 10 ** rng.uniform(-9, -1)
        M, r = WT * math.sqrt(1.2024 / lam), staircase(1 / d1, lam, math.pi / 2, 1.0, th)
        if isinstance(r, int):
            n += 1
            wrong += not math.sqrt(1.2024 * th[r]) * (1 - 1e-12) <= M / (d1 * WT) < math.sqrt(1.2024 * th[r + 1])
    print(f"3. interval of the sketch size: {wrong} mismatches in {n} random instances")

    root = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "logs", "variance")
    print("4. measured scales, budget D_C bits.  Variance relative to one rotation of all coded dimensions with one bit each, and bits\n"
          "   needed for the variance of one bit per dimension of every segment\n"
          "   | dataset | plan | D_C | exact optimum | best rho(lambda), its bits | saving, exact | saving, rho(lambda) |\n   |---|---|---:|---:|---:|---:|---:|")
    c = math.pi / 2
    for tag, name in NAMES:
        seen = set()
        for run in json.load(open(os.path.join(root, tag + ".json")))["runs"]:
            if run["plan"] in seen:
                continue
            seen.add(run["plan"])
            dims, scales, dc = [x[0] for x in run["coded"]], run["ms_w"], run["DC"]
            single, uniform = run["ms_wg"] * KAPPA[1] / (dc - 1), sum(m2 * KAPPA[1] / (d - 1) for m2, d in zip(scales, dims))
            exact, density = exhaustive(scales, dims, dc, c), [math.sqrt(m2) / d for m2, d in zip(scales, dims)]
            points = []
            for lam in np.geomspace(min(density) ** 2 / 60, max(density) ** 2 * 2000, 20000):
                r = [staircase(x, lam, c, 1.0, th) for x in density]
                points.append((sum(p * d for p, d in zip(r, dims)), sum(m2 * variance_factor(p, c) / (d - 1) for m2, p, d in zip(scales, r, dims))))
            v, bits = min((v, b) for b, v in points if b <= dc)
            print(f"   | {name} | `{run['plan']}` | {dc} | {exact[dc] / single:.2f} | {v / single:.2f} ({bits:.0f}) | {dc / int(np.argmax(exact <= uniform)):.2f}x | "
                  f"{dc / min(b for b, x in points if x <= uniform):.2f}x |")

    print("5. stage 0 of ERA against the best split of its bits\n   | dataset | budget | stage 0 | best split | variance, stage 0 / best |\n   |---|---|---|---|---:|")
    for tag, name, b, plan, L, M in STAGE0:
        run = next(r for r in json.load(open(os.path.join(root, tag + ".json")))["runs"] if r["plan"] == plan)
        d1, dt, lead, tail = run["coded"][0][0], sum(x[0] for x in run["coded"][1:]), run["ms_w"][0], run["ms_WT"]

        def sketch(m):                          # the best code that fits: simplex with 16 coordinates per lookup, else cross-polytope, sign
            c = 1.2024 if 4 * m <= dt else 1.2577 if 2 * m <= dt else math.pi / 2
            return tail * (c * dt / m - 1) / (dt - 1)
        bits, splits = L * d1 + M, []
        for i in range(1, bits - 3):
            if i <= d1 or i % d1 == 0 and i // d1 <= 4:
                splits.append((lead * (math.pi / 2 * d1 / i - 1 if i <= d1 else KAPPA[i // d1]) / (d1 - 1) + sketch(bits - i), i))
        v, i = min(splits)
        print(f"   | {name} | B{b} | {L} x {d1} + {M} = {bits} bits | {i} + {bits - i} ({i / d1:.2f} bits per lead dimension) | "
              f"{(lead * KAPPA[L] / (d1 - 1) + sketch(M)) / v:.3f} |")


if __name__ == "__main__":
    main()
