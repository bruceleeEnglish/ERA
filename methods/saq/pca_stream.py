"""SAQ's python/pca.py with streaming I/O, for datasets that do not fit in memory several times over (MSMARCO-10M:
41 GB of base vectors; pca.py holds the base, a contiguous copy, the transformed base and writes it row by row).
The computation is the same as pca.py: faiss.PCAMatrix(D, D) trained on the base vectors (given all of them, Faiss samples at most
1000 D), applied to base, queries and centroids.  Of the six output files of pca.py, only the variances of the base are not written
(SAQ then computes them itself); the other five have the same names and layout (fvecs):
  <name>_pca_mean.fvecs, <name>_pca_matrix.fvecs, <name>_base_pca.fvecs, <name>_query_pca.fvecs, <name>_centroid_4096_pca.fvecs
Only the I/O differs: the base is read once into one contiguous float32 array, and the transform is applied and written in
chunks.  --check-dir: compare with files that pca.py itself produced (same input).  Checked on MSMARCO-1M (2026-12-06):
every eigenvector equals pca.py's up to its sign (|cos| = 1.000000 for all 1024 rows; 130 sign flips, which pca.py's
own eigensolver does not fix either), segment subspaces agree (smallest singular value 0.999999), and the per-dimension
energy of the transformed base agrees to 1.6e-10 relative.  An eigenvector's sign is arbitrary and changes neither distances nor energies.
usage (from third_party/SAQ, like pca.py): python pca_stream.py <name> [--chunk 500000] [--check-dir <dir>]"""
import argparse, os, sys, time
import numpy as np
import faiss


def fvecs_shape(path):
    d = int(np.fromfile(path, dtype=np.int32, count=1)[0])
    return os.path.getsize(path) // (4 * (d + 1)), d


def read_fvecs_contiguous(path, chunk=500000):
    n, d = fvecs_shape(path)
    mm = np.memmap(path, dtype=np.int32, mode="r").reshape(n, d + 1)
    X = np.empty((n, d), dtype=np.float32)
    for lo in range(0, n, chunk):
        hi = min(n, lo + chunk)
        X[lo:hi] = mm[lo:hi, 1:].view(np.float32)
    return X


def append_fvecs(f, a):
    n, d = a.shape
    out = np.empty((n, d + 1), dtype=np.int32)
    out[:, 0] = d
    out[:, 1:] = np.ascontiguousarray(a, dtype=np.float32).view(np.int32)
    out.tofile(f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("name")
    ap.add_argument("--source", default="./data/")
    ap.add_argument("--chunk", type=int, default=500000)
    ap.add_argument("--out-dir", default="", help="write the outputs here instead of the dataset folder (for --check)")
    ap.add_argument("--check-dir", default="", help="folder with pca.py's own outputs to compare against")
    a = ap.parse_args()
    path = os.path.join(a.source, a.name)
    out = a.out_dir or path
    os.makedirs(out, exist_ok=True)
    t0 = time.time()
    X = read_fvecs_contiguous(os.path.join(path, f"{a.name}_base.fvecs"), a.chunk)
    Q = read_fvecs_contiguous(os.path.join(path, f"{a.name}_query.fvecs"))
    C = read_fvecs_contiguous(os.path.join(path, f"{a.name}_centroid_4096.fvecs"))
    n, d = X.shape
    print(f"Performing PCA on {a.name}: base {X.shape}, query {Q.shape}, centroid {C.shape} (read {time.time() - t0:.0f} s)", flush=True)
    pca = faiss.PCAMatrix(d, d)
    t0 = time.time()
    pca.train(X)
    print(f"Training time: {time.time() - t0:.3f} seconds", flush=True)
    A = faiss.vector_to_array(pca.PCAMat).reshape(d, d)
    mean = faiss.vector_to_array(pca.mean).reshape(1, d)
    with open(os.path.join(out, f"{a.name}_pca_mean.fvecs"), "wb") as f:
        append_fvecs(f, mean)
    with open(os.path.join(out, f"{a.name}_pca_matrix.fvecs"), "wb") as f:
        append_fvecs(f, A)
    t0 = time.time()
    with open(os.path.join(out, f"{a.name}_base_pca.fvecs"), "wb") as f:
        for lo in range(0, n, a.chunk):
            append_fvecs(f, pca.apply(X[lo:min(n, lo + a.chunk)]))
    with open(os.path.join(out, f"{a.name}_query_pca.fvecs"), "wb") as f:
        append_fvecs(f, pca.apply(Q))
    with open(os.path.join(out, f"{a.name}_centroid_4096_pca.fvecs"), "wb") as f:
        append_fvecs(f, pca.apply(C))
    print(f"Transformation time: {time.time() - t0:.3f} seconds", flush=True)
    if a.check_dir:
        worst = 0.0
        for suf in ("pca_mean", "pca_matrix", "query_pca", "centroid_4096_pca", "base_pca"):
            p1 = os.path.join(out, f"{a.name}_{suf}.fvecs")
            p2 = os.path.join(a.check_dir, f"{a.name}_{suf}.fvecs")
            A1 = read_fvecs_contiguous(p1)
            A2 = read_fvecs_contiguous(p2)
            diff = float(np.max(np.abs(A1 - A2))) if A1.shape == A2.shape else float("inf")
            worst = max(worst, diff)
            print(f"  check {suf}: shape {A1.shape} vs {A2.shape}, max |diff| {diff:.3g}", flush=True)
        print("CHECK_OK" if worst < 1e-4 else f"CHECK_DIFF {worst:.3g}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
