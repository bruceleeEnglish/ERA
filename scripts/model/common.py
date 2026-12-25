"""Shared by the scripts of this folder: the constants of the theory, the vector files, and the (query, vector) pairs that a
first pass scans."""
import math

import numpy as np

# variance factor K(rho) of a code read at rho bits per dimension: c / rho - 1 for a sketch, KAPPA[L] for L planes of the grid code
C_SIGN, C_CROSS, C_SIMPLEX = math.pi / 2, 1.2577, 1.2024
KAPPA = {1: math.pi / 2 - 1, 2: 0.131, 3: 0.0355, 4: 0.0100}
# thresholds of the optimal allocation: a segment gets L planes once its squared density over lambda reaches THETA[L]
THETA = {1: 1 / C_SIGN, 2: 1 / (KAPPA[1] - KAPPA[2]), 3: 1 / (KAPPA[2] - KAPPA[3]), 4: 1 / (KAPPA[3] - KAPPA[4])}


def fvecs(path):
    """the rows of an .fvecs file as a read-only memory map"""
    d = int(np.fromfile(path, dtype=np.int32, count=1)[0])
    return np.memmap(path, dtype=np.float32, mode="r").reshape(-1, d + 1)[:, 1:]


def ivecs(path):
    d = int(np.fromfile(path, dtype=np.int32, count=1)[0])
    return np.fromfile(path, dtype=np.int32).reshape(-1, d + 1)[:, 1:]


def segments(plan):
    """"192x8-384x5-256x2-192x0" -> [(dimensions, bits), ...]"""
    return [tuple(int(x) for x in s.split("x")) for s in plan.split("-")]


def sample_pairs(data, saq, q_begin, nq, nprobe, per_cluster, seed=7):
    """The population a first pass scans: queries q_begin .. q_begin + nq - 1, each with `per_cluster` random vectors of its
    `nprobe` nearest clusters.  -> (U, V): vector minus centroid and query minus centroid, one row per pair, in PCA coordinates.
    data: dataset folder (labels.ivecs);  saq: prefix of the files of SAQ's PCA (<saq>_base_pca.fvecs, ...)"""
    rng = np.random.default_rng(seed)
    lab = ivecs(data + "/labels.ivecs")[:, 0]
    C = np.asarray(fvecs(saq + "_centroid_4096_pca.fvecs"))
    Q = np.asarray(fvecs(saq + "_query_pca.fvecs"))[q_begin:q_begin + nq]
    if len(Q) == 0:
        raise SystemExit("no queries in the requested range")
    base = fvecs(saq + "_base_pca.fvecs")
    order = np.argsort(lab, kind="stable")
    start = np.searchsorted(lab[order], np.arange(C.shape[0] + 1))
    d2 = (Q * Q).sum(1)[:, None] - 2 * Q @ C.T + (C * C).sum(1)[None, :]
    near = np.argsort(d2, axis=1)[:, :nprobe]
    U, V = [], []
    for qi in range(Q.shape[0]):
        for c in near[qi]:
            ids = order[start[c]:start[c + 1]]
            if len(ids) == 0:
                continue
            ids = np.sort(rng.choice(ids, size=min(per_cluster, len(ids)), replace=False))
            U.append(np.asarray(base[ids]) - C[c])
            V.append(np.repeat((Q[qi] - C[c])[None, :], len(ids), axis=0))
    return np.concatenate(U).astype(np.float32), np.concatenate(V).astype(np.float32)
