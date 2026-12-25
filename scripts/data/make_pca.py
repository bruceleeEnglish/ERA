"""The PCA matrix and the mean of a dataset, in the file convention of SAQ's pca.py (y = A (x - mean), rows of A by decreasing
variance), from a random sample of the base vectors.  In the paper, ERA uses SAQ's own files (methods/saq/prepare_saq_data.sh), and no
PCA on DEEP-96, where it has one segment; this script serves to try ERA without SAQ.  (scripts/data/prepare.sh also runs it for
DEEP-96, but no arm reads the files that it writes there.)
usage: python scripts/data/make_pca.py <dataset folder> <output prefix> [sample = 1000000]
writes <prefix>_pca_matrix.fvecs, <prefix>_pca_mean.fvecs"""
import os
import sys

import numpy as np

import vecs


def main():
    data, prefix = sys.argv[1:3]
    sample = int(sys.argv[3]) if len(sys.argv) > 3 else 1000000
    base = os.path.join(data, "base.fvecs")
    n, d = vecs.shape(base)
    pick = np.sort(np.random.default_rng(1234).choice(n, size=min(sample, n), replace=False))
    X = np.memmap(base, dtype=np.float32, mode="r").reshape(n, d + 1)[pick, 1:].astype(np.float64)
    mean = X.mean(axis=0)
    w, V = np.linalg.eigh(np.cov(X - mean, rowvar=False))
    order = np.argsort(w)[::-1]
    os.makedirs(os.path.dirname(prefix) or ".", exist_ok=True)
    vecs.write(prefix + "_pca_matrix.fvecs", np.ascontiguousarray(V[:, order].T.astype(np.float32)))
    vecs.write(prefix + "_pca_mean.fvecs", mean.astype(np.float32)[None, :])
    share = np.cumsum(w[order]) / w.sum()
    print(f"{prefix}: {d} x {d} from {len(pick)} vectors; share of the variance in the first " +
          ", ".join(f"{k}: {share[k - 1]:.3f}" for k in (32, 64, 128, 256, 512) if k < d))


if __name__ == "__main__":
    main()
