"""The three sketch codes on real data (Exp-3, Figure 4 of the paper).  For the vectors of the clusters nearest to each query:
the tail residuals, one random rotation, a sketch of M bits of each kind,
  sign      4 rotated coordinates per lookup, their signs
  cp        8 coordinates per lookup, index and sign of the largest magnitude
  simplex   16 coordinates per lookup, index of the largest
Printed per size and kind: tan^2(phi) (mean over the vectors) against the prediction c D / M - 1, the standard deviation of the
errors scaled by the error law (should be 1), the rate of scaled errors above 1.9 on one side and on both (a Gaussian: 2.87%
and 5.74%), and the mean margin relative to the sign code.  Only the probed clusters are read.

usage: python scripts/model/verify_sketch_codes.py --data data/gist1m --pca third_party/SAQ/data/gist/gist --tail 64:768 --bits 32,64,96"""
import argparse
import math

import numpy as np

from common import C_CROSS, C_SIGN, C_SIMPLEX, fvecs, ivecs

Z = 1.9
C = {"sign": C_SIGN, "cp": C_CROSS, "simplex": C_SIMPLEX}
BLOCK = {"sign": 4, "cp": 8, "simplex": 16}      # rotated coordinates per lookup of 4 bits


def encode(X, kind, G):
    """codes of the rows of X (rotated tail residuals) with G lookups -> (<c, x>, |c|^2, function q -> <c, q>)"""
    n, nb = len(X), BLOCK[kind]
    b3 = X[:, :G * nb].reshape(n, G, nb)
    if kind == "sign":
        sg = np.where(b3 > 0, 1.0, -1.0).astype(np.float32)
        return np.abs(b3).sum(axis=(1, 2)), 4.0 * G, lambda q: (sg * q[:G * nb].reshape(G, nb)).sum(axis=(1, 2))
    if kind == "cp":
        ia = np.abs(b3).argmax(axis=2)
        val = np.take_along_axis(b3, ia[:, :, None], axis=2)[:, :, 0]
        sg = np.where(val > 0, 1.0, -1.0)
        return np.abs(val).sum(axis=1), float(G), lambda q: (sg * q[:G * nb].reshape(G, nb)[np.arange(G)[None, :], ia]).sum(axis=1)
    ia = b3.argmax(axis=2)
    val = np.take_along_axis(b3, ia[:, :, None], axis=2)[:, :, 0] - b3.mean(axis=2)

    def product(q):
        q2 = q[:G * nb].reshape(G, nb)
        q2 = q2 - q2.mean(axis=1, keepdims=True)
        return q2[np.arange(G)[None, :], ia].sum(axis=1)
    return val.sum(axis=1), G * 15.0 / 16.0, product


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True)
    ap.add_argument("--pca", required=True, help="prefix of <prefix>_pca_matrix.fvecs")
    ap.add_argument("--tail", required=True, help="<first tail dimension>:<number of tail dimensions>, in PCA coordinates")
    ap.add_argument("--bits", default="32,64,96,128,192,256")
    ap.add_argument("--nq", type=int, default=100)
    ap.add_argument("--probe", type=int, default=4, help="clusters per query")
    ap.add_argument("--seed", type=int, default=7, help="seed of the rotation")
    a = ap.parse_args()
    t0, DT = (int(x) for x in a.tail.split(":"))
    X = fvecs(a.data + "/base.fvecs")
    centroids = np.array(fvecs(a.data + "/centroids.fvecs"))
    lab = np.array(ivecs(a.data + "/labels.ivecs"))[:, 0]
    Q = np.array(fvecs(a.data + "/query.fvecs")[:a.nq])
    A = np.array(fvecs(a.pca + "_pca_matrix.fvecs"))[t0:t0 + DT]
    R = np.linalg.qr(np.random.default_rng(a.seed).standard_normal((DT, DT)))[0].astype(np.float32)
    P = R @ A                                    # the tail of the PCA projection, then the rotation of the tail
    order = np.argsort(lab, kind="stable")
    starts = np.searchsorted(lab[order], np.arange(len(centroids) + 1))
    bits = [int(x) for x in a.bits.split(",")]
    acc = {}
    for q in Q:
        for c in np.argsort(((centroids - q) ** 2).sum(axis=1))[:a.probe]:
            rows = np.sort(order[starts[c]:starts[c + 1]])
            if len(rows) == 0:
                continue
            U = (np.asarray(X[rows]) - centroids[c]) @ P.T
            v = P @ (q - centroids[c])
            nu = np.sqrt((U * U).sum(axis=1))
            nv = float(np.sqrt(v @ v))
            ip = U @ v
            for M in bits:
                for kind in C:
                    G = M // 4
                    if G * BLOCK[kind] > DT:
                        continue
                    cu, c2, product = encode(U, kind, G)
                    cos = np.clip(cu / (math.sqrt(c2) * nu), 1e-9, 1.0)
                    tan2 = 1.0 / (cos * cos) - 1.0
                    est = nu * nu * product(v) / np.maximum(cu, 1e-20)
                    sd = nu * nv * np.sqrt(tan2 / (DT - 1))
                    e = (est - ip) / np.maximum(sd, 1e-20)
                    s = acc.setdefault((M, kind), np.zeros(6))
                    s += [len(e), float(tan2.sum()), float((e * e).sum()), int((e > Z).sum()), int((np.abs(e) > Z).sum()), float(sd.sum())]
    print(f"# {a.data}: tail {DT} dims from PCA dim {t0}; {a.nq} queries x {a.probe} clusters")
    print("# M  kind      span  tan2 measured / predicted (ratio)   error std   P(z > 1.9) [2.87%]   P(|z| > 1.9) [5.74%]   slack / sign")
    for M in bits:
        for kind in C:
            if (M, kind) not in acc:
                continue
            n, t2, z2, v1, v2, sd = acc[(M, kind)]
            pred = C[kind] * DT / M - 1.0
            print(f"{M:4d}  {kind:8s} {M // 4 * BLOCK[kind]:5d}  {t2 / n:8.3f} / {pred:8.3f} ({t2 / n / pred:.3f})          {math.sqrt(z2 / n):.3f}       "
                  f"{100 * v1 / n:.2f}%               {100 * v2 / n:.2f}%               {sd / acc[(M, 'sign')][5]:.3f}   [n = {int(n)}]")


if __name__ == "__main__":
    main()
