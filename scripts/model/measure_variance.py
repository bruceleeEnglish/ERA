"""Measured variance of the first-pass estimate against the bits it reads (Exp-1, Exp-2, Table 4, Figure 3 of the paper),
on real pairs of a report query and a vector of one of its nearest clusters.  numpy only: no engine, no search.

  codes     every group of dimensions has its own Haar rotation P; with x = P u / |u| and y = P v / |v| (u: vector minus
            centroid, v: query minus centroid) a code word c(x) estimates the cosine <x, y> by <c, y> / <c, x>
              sign     signs of the first m rotated coordinates (m = d: the one-bit code)
              grid     the L-bit grid code
              simplex  m bits = m / 4 groups of 16 rotated coordinates, the index of the largest, code word e_i - 1/16
  designs   global   one rotation of all coded dimensions, a prefix of its signs (or 2 planes)
            uniform  every segment at the same rate; rate 1 = the uniform one-bit first pass
            optimal  the allocation rho(lambda) of the theorem, from the mean squares of the segment scales, over a sweep of lambda
            era      L planes of the leading segment and a sketch of M bits (sign or simplex) of the rotated tail
  output    per design and budget: bits read, mean squared error of the estimated distance, bias, and two predictions:
              lemma  the error law with the stored factors, mean of sum_s w_s^2 (1 - eta_s^2) tan^2(phi_s) / (d_s - 1)
              model  sum_s E[w_s^2] K(rho_s) / (d_s - 1) with the variance factors K of the theory

usage: python scripts/model/measure_variance.py --data data/<ds> --saq third_party/SAQ/data/<name>/<name> --plan <plan> [...] --out <json>"""
import argparse
import json
import math
import time

import numpy as np

from common import C_SIGN, KAPPA, THETA, sample_pairs, segments

C_SIMPLEX = 1.202     # rounded as in the logged runs
MIN_PREFIX = 8        # a sign prefix shorter than this has a heavy-tailed tan^2 (E[1 / <c, x>^2] diverges for m <= 2)
CHUNK = 16384


def haar(rng, d):
    q, r = np.linalg.qr(rng.standard_normal((d, d)))
    return (q * np.sign(np.diag(r))[None, :]).astype(np.float32)


def grid_code(y, L):
    """L-bit codes (odd integers) of the rows of y, coordinates of unit variance: the scale with the largest cosine, as in the engine"""
    half = (1 << L) - 1
    n, d = y.shape
    best, code = np.full(n, -2.0, dtype=np.float32), np.zeros((n, d), dtype=np.int8)
    yn = np.sqrt((y * y).sum(axis=1))
    for i in range(32):
        t = 2.0 ** (L - 3) * 0.3 * 10.0 ** (i / 31.0)
        c = np.clip(2 * np.floor(t * y) + 1, -half, half)
        cs = (c * y).sum(axis=1) / (np.sqrt((c * c).sum(axis=1)) * yn + 1e-30)
        up = cs > best
        best[up] = cs[up]
        code[up] = c[up].astype(np.int8)
    return code


def model_k(kind, m, d):
    if kind == "sign":
        return C_SIGN * d / m - 1
    if kind == "simplex":
        return C_SIMPLEX * d / m - 1
    return KAPPA[m]


def bits_of(kind, m, d):
    return m * d if kind == "grid" else m


class Part:
    """One rotated group of dimensions: unit directions of the vector and query residuals after a Haar rotation"""

    def __init__(self, U, V, rng):
        self.n, self.d = U.shape
        nu = np.sqrt((U * U).sum(1, dtype=np.float64))
        nv = np.sqrt((V * V).sum(1, dtype=np.float64))
        P = haar(rng, self.d)
        self.X = np.ascontiguousarray(U) @ P.T
        self.X /= np.maximum(nu, 1e-30).astype(np.float32)[:, None]
        self.Y = np.ascontiguousarray(V) @ P.T
        self.Y /= np.maximum(nv, 1e-30).astype(np.float32)[:, None]
        self.w = 2 * nu * nv
        self.eta = np.clip((self.X * self.Y).sum(1, dtype=np.float64), -1.0, 1.0)
        self.ok = (nu > 1e-12) & (nv > 1e-12)
        self.cache = {}

    def read(self, kind, m):
        """-> (error, variance of the error law, tan^2) per pair, for the code `kind` read at m (prefix length, planes or bits)"""
        key = (kind, m)
        if key in self.cache:
            return self.cache[key]
        X, Y = self.X, self.Y
        if kind == "sign":
            Xm, Ym = X[:, :m], Y[:, :m]
            ipx = np.abs(Xm).sum(1, dtype=np.float64)
            ipy = (np.where(Xm > 0, Ym, -Ym)).sum(1, dtype=np.float64)
            n2 = float(m)
        elif kind == "simplex":
            G = m // 4
            x3 = X[:, :16 * G].reshape(self.n, G, 16)
            y3 = Y[:, :16 * G].reshape(self.n, G, 16)
            ia = x3.argmax(2)[:, :, None]
            ipx = (np.take_along_axis(x3, ia, 2)[:, :, 0] - x3.mean(2)).sum(1, dtype=np.float64)
            ipy = (np.take_along_axis(y3, ia, 2)[:, :, 0] - y3.mean(2)).sum(1, dtype=np.float64)
            n2 = G * 15.0 / 16.0
        else:
            ipx, ipy, n2 = np.empty(self.n), np.empty(self.n), np.empty(self.n)
            sq = math.sqrt(self.d)
            for i in range(0, self.n, CHUNK):
                c = grid_code(X[i:i + CHUNK] * sq, m).astype(np.float32)
                ipx[i:i + CHUNK] = (c * X[i:i + CHUNK]).sum(1, dtype=np.float64)
                ipy[i:i + CHUNK] = (c * Y[i:i + CHUNK]).sum(1, dtype=np.float64)
                n2[i:i + CHUNK] = (c * c).sum(1, dtype=np.float64)
        ipx = np.maximum(ipx, 1e-30)
        tan2 = np.maximum(n2 / (ipx * ipx) - 1.0, 0.0)
        err = np.where(self.ok, self.w * (ipy / ipx - self.eta), 0.0)
        law = np.where(self.ok, self.w ** 2 * (1 - self.eta ** 2) * tan2 / (self.d - 1), 0.0)
        self.cache[key] = (err, law, tan2)
        return self.cache[key]


def measure(parts):
    """parts: list of (Part, kind, m, mean square of the scale) -> the measured and the predicted variance"""
    err = law = 0.0
    model = bits = 0.0
    rates, tans = [], []
    for part, kind, m, msw in parts:
        e, l, t2 = part.read(kind, m)
        err, law = err + e, law + l
        model += msw * model_k(kind, m, part.d) / (part.d - 1)
        bits += bits_of(kind, m, part.d)
        rates.append(f"{kind}:{m}/{part.d}")
        tans.append([float(np.median(t2)), float(t2.mean()), float(model_k(kind, m, part.d))])
    return {"bits": int(bits), "mse": float((err * err).mean()), "bias": float(err.mean()), "lemma": float(law.mean()),
            "model": float(model), "rates": rates, "tan2_median_mean_model": tans}


def staircase(delta2, lam, B):
    """rate of one segment in rho(lambda): a sign prefix below one bit, then whole planes up to B"""
    t = delta2 / lam
    if t < THETA[1]:
        return math.sqrt(t * C_SIGN)
    L = 1
    while L < B and t >= THETA[L + 1]:
        L += 1
    return float(L)


def run_plan(U, V, plan, a, seed):
    segs = segments(plan)
    coded = [(d, b) for d, b in segs if b > 0]
    if [b > 0 for _, b in segs] != sorted([b > 0 for _, b in segs], reverse=True):
        raise SystemExit("coded segments must precede the dropped ones")
    DC = sum(d for d, _ in coded)
    rng = np.random.default_rng(seed)
    S, o = [], 0
    for d, _ in coded:
        S.append(Part(U[:, o:o + d], V[:, o:o + d], rng))
        o += d
    G = Part(U[:, :DC], V[:, :DC], rng)
    msw = [float((s.w ** 2).mean()) for s in S]
    ms_g = float((G.w ** 2).mean())
    W = sum(s.w for s in S)
    info = {"plan": plan, "coded": coded, "DC": DC, "ms_w": msw, "mean_w": [float(s.w.mean()) for s in S], "ms_wg": ms_g,
            "mean_wg": float(G.w.mean()), "ms_W": float((W ** 2).mean()), "mean_W_over_wg_sq": float(((W / np.maximum(G.w, 1e-30)) ** 2).mean()),
            "seed": seed, "points": []}

    def add(design, label, parts):
        r = measure(parts)
        r.update(design=design, label=label)
        info["points"].append(r)

    rates = (1 / 16, 1 / 8, 1 / 4, 1 / 2, 1)
    for f in rates:
        add("global", f"sign {f:g}", [(G, "sign", max(MIN_PREFIX, round(f * DC)), ms_g)])
    add("global", "2 planes", [(G, "grid", 2, ms_g)])
    for f in rates:
        add("uniform", f"sign {f:g}", [(s, "sign", min(s.d, max(MIN_PREFIX, round(f * s.d))), w2) for s, w2 in zip(S, msw)])
    if min(b for _, b in coded) >= 2:
        add("uniform", "2 planes", [(s, "grid", 2, w2) for s, w2 in zip(S, msw)])
    # The allocation of the theorem over a sweep of lambda, thinned to steps of 10% in the bits, except near the variance of
    # the uniform one-bit first pass, where every distinct allocation (steps of 1%) is measured: the frontier jumps where a
    # segment gains a plane, so the bits at equal variance are read off at a measured allocation, not interpolated.
    delta2 = [w2 / (s.d * (s.d - 1)) for s, w2 in zip(S, msw)]
    Bs = [min(b, 4) for _, b in coded]
    lam_hi = C_SIGN * (sum(s.d * math.sqrt(x) for s, x in zip(S, delta2)) * 16 / DC) ** 2
    lam_lo = 0.9 * min(delta2) / THETA[4]
    v_uni = sum(w2 * KAPPA[1] / (s.d - 1) for s, w2 in zip(S, msw))
    seen, last = set(), 0
    for lam in np.geomspace(lam_hi, lam_lo, 1200):
        alloc = []
        for s, x, B in zip(S, delta2, Bs):
            r = staircase(x, lam, B)
            if r < 1:
                alloc.append(("sign", min(s.d, max(MIN_PREFIX, round(r * s.d)))))
            else:
                alloc.append(("sign", s.d) if r == 1 else ("grid", int(r)))
        key = tuple(alloc)
        bits = sum(bits_of(k, m, s.d) for (k, m), s in zip(alloc, S))
        v_mod = sum(w2 * model_k(k, m, s.d) / (s.d - 1) for (k, m), s, w2 in zip(alloc, S, msw))
        near = 0.6 * v_uni <= v_mod <= 1.6 * v_uni
        if key in seen or bits < (1.01 if near else 1.1) * last:
            continue
        seen.add(key)
        last = bits
        add("optimal", f"lambda {lam:.4g}", [(s, k, m, w2) for (k, m), s, w2 in zip(alloc, S, msw)])
    # stage 0 of ERA: planes of the leading segment and a sketch of the coded tail under one rotation
    if len(S) >= 2:
        d1 = S[0].d
        T = Part(U[:, d1:DC], V[:, d1:DC], rng)
        ms_t = float((T.w ** 2).mean())
        info["ms_WT"], info["mean_WT"] = ms_t, float(T.w.mean())
        for L in range(1, min(coded[0][1], 3) + 1):
            lead = (S[0], "sign", d1, msw[0]) if L == 1 else (S[0], "grid", L, msw[0])
            for M in (16, 32, 64, 96, 128, 192, 256, 384, 512):
                if M <= T.d:
                    add("era", f"L{L} sign {M}", [lead, (T, "sign", M, ms_t)])
                if 4 * M <= T.d:
                    add("era", f"L{L} simplex {M}", [lead, (T, "simplex", M, ms_t)])
    return info


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True)
    ap.add_argument("--saq", required=True, help="prefix of <prefix>_base_pca.fvecs, _centroid_4096_pca.fvecs, _query_pca.fvecs")
    ap.add_argument("--plan", required=True, nargs="+")
    ap.add_argument("--q-begin", type=int, default=500)
    ap.add_argument("--nq", type=int, default=200)
    ap.add_argument("--nprobe", type=int, default=16)
    ap.add_argument("--per-cluster", type=int, default=32)
    ap.add_argument("--seed", type=int, default=7, help="seed of the sample of pairs")
    ap.add_argument("--rot-seeds", default="11,12", help="seeds of the rotations, one full measurement per seed")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.time()
    U, V = sample_pairs(a.data, a.saq, a.q_begin, a.nq, a.nprobe, a.per_cluster, a.seed)
    print(f"[var] {a.data}: {len(U)} pairs of queries {a.q_begin}..{a.q_begin + a.nq - 1} ({time.time() - t0:.0f} s)", flush=True)
    out = {"data": a.data, "pairs": int(len(U)), "q_begin": a.q_begin, "nq": a.nq, "nprobe": a.nprobe, "per_cluster": a.per_cluster, "runs": []}
    for plan in a.plan:
        for seed in [int(x) for x in a.rot_seeds.split(",")]:
            info = run_plan(U, V, plan, a, seed)
            out["runs"].append(info)
            p = {(x["design"], x["label"]): x for x in info["points"]}
            u1, g1 = p[("uniform", "sign 1")], p[("global", "sign 1")]
            pred = (info["DC"] - 1) * sum(w2 / (d - 1) for w2, (d, _) in zip(info["ms_w"], info["coded"])) / info["ms_wg"]
            opt = sorted((x for x in info["points"] if x["design"] == "optimal"), key=lambda x: x["bits"])
            hit = next((x for x in opt if x["mse"] <= u1["mse"]), None)
            hitm = next((x for x in opt if x["model"] <= u1["model"]), None)
            eq = "-" if hit is None else f"{hit['bits']} bits [{' '.join(hit['rates'])}]"
            eqm = "-" if hitm is None else f"{hitm['bits']}"
            print(f"[var] {plan} seed {seed}: uniform/global at one bit measured {u1['mse'] / g1['mse']:.3f}, predicted {pred:.3f}; "
                  f"measured/lemma uniform {u1['mse'] / u1['lemma']:.3f} global {g1['mse'] / g1['lemma']:.3f}; "
                  f"first optimal point at or below the uniform variance: measured {eq}, model {eqm}, of {info['DC']} bits "
                  f"({time.time() - t0:.0f} s)", flush=True)
            with open(a.out, "w") as f:
                json.dump(out, f)
    print("[var] written", a.out, flush=True)


if __name__ == "__main__":
    main()
