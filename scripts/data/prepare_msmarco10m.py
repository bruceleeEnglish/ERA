"""MSMARCO-10M and its prefixes, from the files of scripts/data/download_msmarco10m.sh.  Same conventions as
prepare_datasets.py (unit length, 4,096 clusters, Faiss k-means with 20 iterations on 256 points per centroid, seed 1234,
exact top 100 in L2), but in chunks of rows, so that the 41 GB of base vectors are never in memory.

  data/msmarco10m/           10,000,000 x 1024: the first 10,001,000 vectors of the corpus without 1,000 random ones, which
                             are the queries (the setting of SAQ's paper)
  data/msmarco10m_rq/        the same base (links) with the 1,677 queries of TREC-DL 2021-2023, in random order, so that
                             the tuning queries 0-499 and the report queries 500-1676 mix the three years; perm.ivecs holds
                             the row of every query in the original file
  data/msmarco<tag>_rq/      a prefix of the base (--prefix 5m:5000000), clustered anew, with the same queries in the same order

usage: python scripts/data/prepare_msmarco10m.py [--prefix <tag>:<vectors>] [--threads 40]"""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np

import vecs

D, NLIST, SEED, CHUNK = 1024, 4096, 1234, 500000


def exact_neighbors(faiss, Q, base, n, k=100):
    """top k in L2 of the rows of Q over the first n vectors of a base file"""
    best_d = np.full((len(Q), k), np.inf, dtype=np.float32)
    best_i = np.full((len(Q), k), -1, dtype=np.int64)
    for lo in range(0, n, CHUNK):
        d, i = faiss.knn(Q, vecs.rows(base, lo, min(n, lo + CHUNK)), k)
        d, i = np.concatenate([best_d, d], axis=1), np.concatenate([best_i, i + lo], axis=1)
        keep = np.argsort(d, axis=1, kind="stable")[:, :k]
        best_d, best_i = np.take_along_axis(d, keep, axis=1), np.take_along_axis(i, keep, axis=1)
    return best_i.astype(np.int32)


def cluster(faiss, folder, n):
    """k-means on a random sample, then the nearest centroid of every vector; returns the size of every cluster"""
    base = os.path.join(folder, "base.fvecs")
    sample = np.sort(np.random.default_rng(SEED).choice(n, size=min(n, 256 * NLIST), replace=False))
    X = np.ascontiguousarray(np.memmap(base, dtype=np.int32, mode="r").reshape(-1, D + 1)[sample, 1:]).view(np.float32)
    km = faiss.Kmeans(D, NLIST, niter=20, seed=SEED, verbose=False, max_points_per_centroid=256)
    km.train(X)
    del X
    C = km.centroids.astype(np.float32)
    vecs.write(os.path.join(folder, "centroids.fvecs"), C)
    flat = faiss.IndexFlatL2(D)
    flat.add(C)
    sizes = np.zeros(NLIST, dtype=np.int64)
    with open(os.path.join(folder, "labels.ivecs"), "wb") as f:
        for lo in range(0, n, CHUNK):
            labels = flat.search(vecs.rows(base, lo, min(n, lo + CHUNK)), 1)[1].astype(np.int32)
            sizes += np.bincount(labels[:, 0], minlength=NLIST)
            vecs.append(f, labels)
    return sizes


def write_meta(faiss, folder, source, n, nq, sizes, files=("base.fvecs", "query.fvecs", "gt.ivecs")):
    meta = {"name": os.path.basename(folder), "source": source, "angular_normalized": True, "n": n, "d": D, "nq": nq, "nlist": NLIST,
            "kmeans": {"library": "faiss " + faiss.__version__, "niter": 20, "seed": SEED, "trained_on": f"{min(n, 256 * NLIST)} random base vectors"},
            "cluster_size": vecs.cluster_sizes(sizes), "ground_truth": "faiss.knn in chunks, top 100 in L2 on the stored base vectors",
            "sha256_prefix": {f: vecs.digest(os.path.join(folder, f)) for f in files}}
    with open(os.path.join(folder, "meta.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"  written to {folder}: {meta['sha256_prefix']}", flush=True)


def full(faiss, root):
    raw, out, rq = os.path.join(root, "raw", "msmarco"), os.path.join(root, "msmarco10m"), os.path.join(root, "msmarco10m_rq")
    base, total, held_out = os.path.join(out, "base.fvecs"), 10001000, 1000
    os.makedirs(out, exist_ok=True)
    os.makedirs(rq, exist_ok=True)

    t = time.time()
    is_query = np.zeros(total, dtype=bool)
    is_query[np.random.default_rng(SEED).permutation(total)[:held_out]] = True
    Q, done = [], 0
    with open(base, "wb") as f:
        for shard in sorted(glob.glob(os.path.join(raw, "msmarco_v2.1_doc_segmented_*.npy"))):
            S = np.load(shard, mmap_mode="r")
            take = min(len(S), total - done)
            for lo in range(0, take, CHUNK):
                hi = min(take, lo + CHUNK)
                X = vecs.normalize(np.array(S[lo:hi], dtype=np.float32))
                q = is_query[done + lo:done + hi]
                Q.append(X[q])
                vecs.append(f, X[~q])
            done += take
    if done < total:
        raise SystemExit(f"only {done} vectors in {raw}")
    Q, n = np.concatenate(Q), total - held_out
    vecs.write(os.path.join(out, "query.fvecs"), Q)
    print(f"[msmarco10m] {n} x {D}, {len(Q)} held-out queries ({time.time() - t:.0f} s)", flush=True)
    t = time.time()
    sizes = cluster(faiss, out, n)
    print(f"  k-means and assignment {time.time() - t:.0f} s", flush=True)
    vecs.write(os.path.join(out, "gt.ivecs"), exact_neighbors(faiss, Q, base, n))
    source = "CohereLabs/msmarco-v2.1-embed-english-v3, passages_npy, the first 10,001,000 vectors"
    write_meta(faiss, out, source + "; 1,000 of them held out as queries", n, held_out, sizes)

    import pyarrow.parquet as pq
    R = np.asarray(pq.read_table(os.path.join(raw, "queries.parquet"), columns=["emb"]).column("emb").to_pylist(), dtype=np.float32)
    vecs.normalize(R)
    truth, perm = exact_neighbors(faiss, R, base, n), np.random.default_rng(SEED).permutation(len(R)).astype(np.int32)
    vecs.write(os.path.join(rq, "query.fvecs"), R[perm])
    vecs.write(os.path.join(rq, "gt.ivecs"), truth[perm])
    vecs.write(os.path.join(rq, "perm.ivecs"), perm[:, None])
    for f in ("base.fvecs", "centroids.fvecs", "labels.ivecs"):
        if not os.path.lexists(os.path.join(rq, f)):
            os.symlink(os.path.join("..", "msmarco10m", f), os.path.join(rq, f))
    write_meta(faiss, rq, source + "; the 1,677 queries of TREC-DL 2021-2023 (queries.parquet) in random order", n, len(R), sizes)


def prefix(faiss, root, tag, n):
    src, rq, out = (os.path.join(root, x) for x in ("msmarco10m", "msmarco10m_rq", f"msmarco{tag}_rq"))
    os.makedirs(out, exist_ok=True)
    left = n * 4 * (D + 1)
    with open(os.path.join(src, "base.fvecs"), "rb") as fi, open(os.path.join(out, "base.fvecs"), "wb") as fo:
        while left > 0:
            block = fi.read(min(left, 1 << 26))
            if not block:
                raise SystemExit(f"fewer than {n} vectors in {src}")
            fo.write(block)
            left -= len(block)
    sizes = cluster(faiss, out, n)
    Q = vecs.rows(os.path.join(rq, "query.fvecs"))
    vecs.write(os.path.join(out, "query.fvecs"), Q)
    vecs.write(os.path.join(out, "gt.ivecs"), exact_neighbors(faiss, Q, os.path.join(out, "base.fvecs"), n))
    write_meta(faiss, out, f"the first {n} vectors of msmarco10m with the queries of msmarco10m_rq", n, len(Q), sizes)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prefix", default="", metavar="<tag>:<vectors>")
    ap.add_argument("--root", default="data")
    ap.add_argument("--threads", type=int, default=40)
    a = ap.parse_args()
    import faiss
    faiss.omp_set_num_threads(a.threads)
    tag, _, n = a.prefix.partition(":")
    last = os.path.join(a.root, f"msmarco{tag}_rq" if tag else "msmarco10m_rq", "meta.json")
    if os.path.exists(last):
        print(f"{last}: prepared before")
    elif tag:
        prefix(faiss, a.root, tag, int(n))
    else:
        full(faiss, a.root)


if __name__ == "__main__":
    sys.exit(main())
