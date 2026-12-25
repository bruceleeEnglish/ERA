"""Size of the tail sketch from the data alone, before any search.

The optimal allocation reads L planes of the leading segment and M bits of the tail (all other coded segments) exactly if
    a_L <= M / (s d_1 W_T / w_1) < a_{L+1},      a = (1.00, 1.89, 4.06, 7.85),   s = 0.875 (simplex code) or 1 (sign bits),
with the dimension d_1 of the leading segment and the scales w = 2 |u| |v| of the lead and of the tail (u: vector minus
centroid, v: query minus centroid).  The rule takes the geometric mean of the two ends.

The scales are measured on pairs of a tuning query and a vector of one of its nearest clusters.  Two averages are printed:
the ratio of the mean scales, which fixed the candidates of the experiments ("rule M", "interval of M"), and the ratio of
the root mean squares, which is optimal for one allocation shared by all pairs and is the one the paper states ("rms").

usage: python scripts/model/design_rule.py --data data/<ds> --saq third_party/SAQ/data/<name>/<name> --plan <plan> [...]"""
import argparse

import numpy as np

from common import sample_pairs, segments

A = {1: 1.00, 2: 1.89, 3: 4.06, 4: 7.85}     # sqrt(pi / 2 * theta_L)
MID = {1: 1.37, 2: 2.77, 3: 5.64}            # geometric mean of A[L] and A[L + 1]
SIMPLEX = 0.875                              # sqrt(1.2024 / (pi / 2))


def norm(X):
    return np.sqrt((X ** 2).sum(1))


def rms(x):
    return float(np.sqrt((x ** 2).mean()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True)
    ap.add_argument("--saq", required=True, help="prefix of <prefix>_base_pca.fvecs, _centroid_4096_pca.fvecs, _query_pca.fvecs")
    ap.add_argument("--plan", required=True, nargs="+")
    ap.add_argument("--nq", type=int, default=200, help="number of queries, from the first tuning query on")
    ap.add_argument("--nprobe", type=int, default=16)
    ap.add_argument("--per-cluster", type=int, default=64)
    a = ap.parse_args()
    U, V = sample_pairs(a.data, a.saq, 0, a.nq, a.nprobe, a.per_cluster)
    print(f"{a.data}: {len(U)} (query, vector) pairs; mean |u|^2 = {(U * U).sum(1).mean():.4f}, mean |v|^2 = {(V * V).sum(1).mean():.4f}")
    for plan in a.plan:
        segs, o, scale, energy = segments(plan), 0, [], []
        for d, _ in segs:
            nu = norm(U[:, o:o + d])
            scale.append(2 * nu * norm(V[:, o:o + d]))
            energy.append(float((nu * nu).mean()))
            o += d
        S = sum(b > 0 for _, b in segs)                      # coded segments, the first S
        d1, dc = segs[0][0], sum(d for d, _ in segs[:S])
        nu = norm(U[:, d1:dc])
        tail, w = 2 * nu * norm(V[:, d1:dc]), scale[:S]
        w1, WT = float(w[0].mean()), float(tail.mean())
        print(f"plan {plan}: lead {d1} d, coded tail {dc - d1} d; W_T/w_0 = {WT / w1:.3f} (data energy ratio E_T/E_0 = "
              f"{float((nu * nu).mean()) / energy[0]:.3f}); global rotation penalty (W_T / sum w_t)^2 = {(WT / sum(float(x.mean()) for x in w[1:])) ** 2:.3f}")
        print("   segment w_s / w_0: " + "  ".join(f"{d}x{b}: {float(x.mean()) / w1:.3f}" for (d, b), x in zip(segs, scale)))
        ratio, r1, rT = WT / w1, rms(w[0]), rms(tail)
        print(f"   population: rms W_T / rms w_0 = {rT / r1:.3f} (mean ratio {ratio:.3f}); global tail sketch vs best fixed per-segment allocation "
              f"E[W_T^2] / (sum rms w_t)^2 = {(rT / sum(rms(x) for x in w[1:])) ** 2:.3f}; proportionality of the profiles over all coded segments, "
              f"mean (sum w_s / w_g)^2 = {float(((sum(w) / (2 * norm(U[:, :dc]) * norm(V[:, :dc]))) ** 2).mean()):.3f}")
        for name, r in (("", ratio), ("rms ", rT / r1)):
            print(f"   {name}rule M (simplex code): " + "  ".join(f"L{L}: {SIMPLEX * c * d1 * r:.0f}" for L, c in MID.items())
                  + "   (sign code: " + "  ".join(f"L{L}: {c * d1 * r:.0f}" for L, c in MID.items()) + ")")
            print(f"   {name}interval of M (simplex code): " + "  ".join(f"L{L}: {SIMPLEX * A[L] * d1 * r:.0f}-{SIMPLEX * A[L + 1] * d1 * r:.0f}" for L in MID))


if __name__ == "__main__":
    main()
