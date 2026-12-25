"""A simulator of the first pass (Exp-4 of the paper), to test whether the model predicts what the engine does.

It replays the scan in numpy on the real vectors, queries and clusters, with the block rule of the engine: 32 vectors at a
time, nearest cluster first, and a block is abandoned as soon as none of its lower bounds is below the k-th distance found
so far.  One difference: with a sketch, every stage here tests the larger of its own bound and the one that uses the sketch; the
engine tests the latter alone at stage 0 and again only before the refinement, so slightly more blocks are skipped here.  It
shares no code with the engine and draws its own rotations.  Codes, estimates and margins are those of the paper:
the error law gives the margin 2 z |u| |v| tan(phi) / sqrt(d - 1) of a rotated part, and the margins of the parts read so far
are pooled.  Segments that are not read yet enter with the bound (|u_s| - |v_s|)^2.  A refined vector gets its distance
without quantization error, so only the first pass is simulated.

Three first passes over the same segments:
  base     one bit per dimension of every segment, stage by stage, margins added
  pooled   the same codes with the pooled margin
  era      L planes of the leading segment and an M-bit simplex sketch of the tail, then one bit per dimension of every segment
Output (JSON), for every first pass, k and nprobe: the blocks entering every stage, the refined and the scanned vectors per query,
the recall, and "loss", the share of the top k lost to false pruning.

usage: python scripts/model/simulate_scan.py --data data/<ds> --pca <prefix> --plan <plan> --lead-planes L --sketch-bits M --out <json>"""
import argparse
import heapq
import json
import math
import time

import numpy as np

from common import fvecs, ivecs, segments
from measure_variance import grid_code

Z, Z_TAIL = 1.9, 2.5         # confidence coefficients of the segment codes and of the sketch, constants of the method
LANES, CHUNK = 32, 50000


def rotation(rng, d):
    return np.linalg.qr(rng.standard_normal((d, d)))[0].astype(np.float32)


def bound_part(nu, nv, ip, cos, d, z):
    """(estimated distance of a part, its margin) from an estimated inner product and the cosine of the code"""
    margin = z * 2.0 * nu * nv * np.sqrt(np.maximum(1.0 / (cos * cos) - 1.0, 0.0)) / math.sqrt(d - 1)
    return nu * nu + nv * nv - 2.0 * ip, margin


class Index:
    def __init__(self, a):
        X = np.asarray(fvecs(a.data + "/base.fvecs"))
        C = np.asarray(fvecs(a.data + "/centroids.fvecs"))
        lab = ivecs(a.data + "/labels.ivecs")[:, 0]
        self.A, self.mean = np.asarray(fvecs(a.pca + "_pca_matrix.fvecs")), np.asarray(fvecs(a.pca + "_pca_mean.fvecs"))[0]
        n = len(X)
        order = np.argsort(lab, kind="stable")
        self.ids, lab = order.astype(np.int64), lab[order]
        self.starts = np.searchsorted(lab, np.arange(len(C) + 1))
        self.C = (C - self.mean) @ self.A.T
        U = np.empty_like(X)
        for i in range(0, n, CHUNK):                      # residuals in PCA coordinates, cluster by cluster
            U[i:i + CHUNK] = (X[order[i:i + CHUNK]] - self.mean) @ self.A.T - self.C[lab[i:i + CHUNK]]
        del X
        rng = np.random.default_rng(a.seed)
        segs, o, self.coded = segments(a.plan), 0, []
        for d, b in segs:
            if b > 0:
                self.coded.append(slice(o, o + d))
            o += d
        if o != U.shape[1]:
            raise SystemExit("the plan does not cover the dimensions")
        self.dc = self.coded[-1].stop
        self.L, self.M, self.sketch = a.lead_planes, a.sketch_bits, None
        if self.M:                                        # sketch: one rotation of the tail, argmax of every 16 coordinates
            T, G = slice(self.coded[1].start, self.dc), self.M // 4
            self.T, self.DT = T, T.stop - T.start
            self.RT = rotation(rng, self.DT)[:16 * G]
            code, cu, nu = np.empty((n, G), dtype=np.int64), np.empty(n, dtype=np.float32), np.empty(n, dtype=np.float32)
            for i in range(0, n, CHUNK):
                u = U[i:i + CHUNK, T]
                nu[i:i + CHUNK] = np.sqrt((u * u).sum(axis=1))
                b3 = (u @ self.RT.T).reshape(len(u), G, 16)
                ia = b3.argmax(axis=2)
                cu[i:i + CHUNK] = (np.take_along_axis(b3, ia[:, :, None], axis=2)[:, :, 0] - b3.mean(axis=2)).sum(axis=1)
                code[i:i + CHUNK] = ia
            self.sketch = code, np.maximum(cu, 1e-20), np.maximum(nu, 1e-20)
        self.R, self.abs, self.nu = [], [], []
        for s in self.coded:                              # one-bit codes: the rotated residuals replace the residuals
            R = rotation(rng, s.stop - s.start)
            ab, nu = np.empty(n, dtype=np.float32), np.empty(n, dtype=np.float32)
            for i in range(0, n, CHUNK):
                u = U[i:i + CHUNK, s] @ R.T
                U[i:i + CHUNK, s] = u
                ab[i:i + CHUNK], nu[i:i + CHUNK] = np.abs(u).sum(axis=1), np.sqrt((u * u).sum(axis=1))
            self.R.append(R)
            self.abs.append(np.maximum(ab, 1e-20))
            self.nu.append(np.maximum(nu, 1e-20))
        self.dropped = np.zeros(n, dtype=np.float32)
        for i in range(0, n, CHUNK):
            self.dropped[i:i + CHUNK] = (U[i:i + CHUNK, self.dc:] ** 2).sum(axis=1)
        self.lead = None
        if self.L > 1:                                    # grid code of the leading segment
            s, d = self.coded[0], self.coded[0].stop
            code, cu, cc = np.empty((n, d), dtype=np.int8), np.empty(n, dtype=np.float32), np.empty(n, dtype=np.float32)
            for i in range(0, n, CHUNK):
                u = U[i:i + CHUNK, s]
                c = grid_code(u * (math.sqrt(d) / self.nu[0][i:i + CHUNK, None]), self.L)
                code[i:i + CHUNK], c = c, c.astype(np.float32)
                cu[i:i + CHUNK], cc[i:i + CHUNK] = (c * u).sum(axis=1), (c * c).sum(axis=1)
            self.lead = code, np.maximum(cu, 1e-20), cc
        self.U = U

    def cluster(self, q, c):
        """-> (first row, distances of the coded dimensions, {first pass: [lower bounds after every stage]}) for one cluster"""
        r = slice(int(self.starts[c]), int(self.starts[c + 1]))
        U, v = self.U[r], q - self.C[c]
        rest = self.dropped[r] + float(v[self.dc:] @ v[self.dc:])       # dimensions without a code: both energies
        dist, bits, unread = rest.copy(), [], []
        for s, R, ab, nu in zip(self.coded, self.R, self.abs, self.nu):
            d, vs, nu, ab = s.stop - s.start, R @ v[s], nu[r], ab[r]
            nv = float(np.sqrt(vs @ vs))
            dist += nu * nu + nv * nv - 2.0 * (U[:, s] @ vs)
            signs = np.where(U[:, s] > 0, vs, -vs).sum(axis=1)
            bits.append(bound_part(nu, nv, nu * nu * signs / ab, np.minimum(ab / (math.sqrt(d) * nu), 1.0), d, Z))
            unread.append((nu - nv) ** 2)
        lead = bits[0]
        if self.lead is not None:
            code, cu, cc = (x[r] for x in self.lead)
            s = self.coded[0]
            vs = self.R[0] @ v[s]
            nu, nv = self.nu[0][r], float(np.sqrt(vs @ vs))
            lead = bound_part(nu, nv, nu * nu * (code.astype(np.float32) @ vs) / cu, np.minimum(cu / (np.sqrt(cc) * nu), 1.0), s.stop, Z)

        def stages(first, pooled, floor=None):
            out = []
            for j in range(len(bits)):
                read = [first] + bits[1:j + 1]
                m = [x[1].astype(np.float64) for x in read]
                lb = sum(x[0] for x in read) - (np.sqrt(sum(x * x for x in m)) if pooled else sum(m)) + sum(unread[j + 1:]) + rest
                out.append(lb if floor is None else np.maximum(lb, floor))
            return out
        floor = None
        if self.sketch is not None:
            code, cu, nu = (x[r] for x in self.sketch)
            vt = v[self.T]
            t = (self.RT @ vt).reshape(-1, 16)
            t = t - t.mean(axis=1, keepdims=True)
            ip = t[np.arange(len(t))[None, :], code].sum(axis=1)
            cos = np.minimum(cu / (math.sqrt(self.M / 4 * 15 / 16) * nu), 1.0)
            e, m = bound_part(nu, float(np.sqrt(vt @ vt)), nu * nu * ip / cu, cos, self.DT, Z_TAIL)
            floor = lead[0] + e - np.sqrt(lead[1].astype(np.float64) ** 2 + m.astype(np.float64) ** 2) + rest
        return r.start, dist, {"base": stages(bits[0], False), "pooled": stages(bits[0], True), "era": stages(lead, True, floor)}


def scan(clusters, name, k, nprobes, S):
    """one query, one first pass -> [(blocks entering every stage + refined + scanned, rows of the top k)] at every nprobe"""
    heap, count, out, dk = [], np.zeros(S + 2), [], np.inf
    for ci, (start, dist, bounds) in enumerate(clusters):
        lb = [np.full(len(dist), -np.inf)] if name == "exact" else bounds[name]
        blocks = np.arange(0, len(dist), LANES)
        low = [np.minimum.reduceat(x, blocks) for x in lb]
        for bi, b0 in enumerate(blocks):
            alive = True
            for j, x in enumerate(low):
                count[j] += 1
                if not x[bi] < dk:
                    alive = False
                    break
            if not alive:
                continue
            for i in b0 + np.nonzero(lb[-1][b0:b0 + LANES] < dk)[0]:
                if lb[-1][i] < dk:
                    count[S] += 1
                    dv = float(dist[i])
                    if len(heap) < k:
                        heapq.heappush(heap, (-dv, start + int(i)))
                        if len(heap) == k:
                            dk = -heap[0][0]
                    elif dv < dk:
                        heapq.heapreplace(heap, (-dv, start + int(i)))
                        dk = -heap[0][0]
        count[S + 1] += len(dist)
        if ci + 1 in nprobes:
            out.append((count.copy(), {h[1] for h in heap}))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True)
    ap.add_argument("--pca", required=True, help="prefix of <prefix>_pca_matrix.fvecs and <prefix>_pca_mean.fvecs")
    ap.add_argument("--plan", required=True)
    ap.add_argument("--lead-planes", type=int, default=1)
    ap.add_argument("--sketch-bits", type=int, default=0)
    ap.add_argument("--k", default="10,100")
    ap.add_argument("--nprobe", default="16,64,256")
    ap.add_argument("--nq", type=int, default=100, help="number of queries, from the first tuning query on")
    ap.add_argument("--seed", type=int, default=7, help="seed of the rotations")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.time()
    ix = Index(a)
    print(f"[sim] index ready in {time.time() - t0:.0f} s", flush=True)
    Q = (np.asarray(fvecs(a.data + "/query.fvecs")[:a.nq]) - ix.mean) @ ix.A.T
    truth = ivecs(a.data + "/gt.ivecs")[:a.nq]
    ks, nprobes = ([int(x) for x in s.split(",")] for s in (a.k, a.nprobe))
    names, S = ("exact", "base", "pooled", "era"), len(ix.coded)
    total = {(n, k, p): np.zeros(S + 4) for n in names for k in ks for p in nprobes}
    for qi, q in enumerate(Q):
        near = np.argsort(((ix.C - q) ** 2).sum(axis=1), kind="stable")[:max(nprobes)]
        clusters = [ix.cluster(q, int(c)) for c in near]
        for k in ks:
            res = {n: scan(clusters, n, k, nprobes, S) for n in names}
            gt = set(truth[qi][:k].tolist())
            for n in names:
                for p, (count, top), (_, ideal) in zip(nprobes, res[n], res["exact"]):
                    total[n, k, p] += [*count, 1.0 - len(top & ideal) / k, len({int(ix.ids[i]) for i in top} & gt) / k]
        if (qi + 1) % 10 == 0:
            print(f"[sim] {qi + 1} queries, {time.time() - t0:.0f} s", flush=True)
    out = {"plan": a.plan, "data": a.data, "nq": len(Q), "nprobe": nprobes, "designs": []}
    for n in names:
        res = {}
        for k in ks:
            for p in nprobes:
                t = total[n, k, p] / len(Q)
                res[f"k{k}_np{p}"] = {"blocks": [round(float(x), 1) for x in t[:1 if n == "exact" else S]], "refined": round(float(t[S]), 1),
                                      "scanned": round(float(t[S + 1]), 1), "loss": round(float(t[S + 2]), 5), "recall_gt": round(float(t[S + 3]), 4)}
        out["designs"].append({"name": n, "res": res})
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1)
    print("[sim] written", a.out, flush=True)


if __name__ == "__main__":
    main()
