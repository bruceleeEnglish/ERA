"""Downloads the public datasets of about one million vectors, and DEEP-96, and writes the files that every method reads:

  data/<name>/base.fvecs       base vectors (angular datasets are scaled to unit length, so L2 ranks like the cosine)
              query.fvecs      queries: those of the dataset, or 1,000 vectors held out with a fixed seed
              gt.ivecs         the exact 100 nearest neighbors in L2 on exactly these vectors (recomputed, not copied)
              centroids.fvecs  4,096 IVF centroids (Faiss k-means, 20 iterations, fixed seed), shared by all methods
              labels.ivecs     the nearest centroid of every base vector, shared by all methods
              meta.json        source, sizes, k-means settings, checksums

usage: python scripts/data/prepare_datasets.py <name> [...] [--threads 20]           names: see SOURCES
HF_ENDPOINT=<address> takes the Hugging Face files from a mirror."""
import argparse
import json
import os
import subprocess
import sys
import tarfile
import time

import numpy as np

import vecs

HF = os.environ.get("HF_ENDPOINT", "https://huggingface.co") + "/datasets"
NLIST, SEED, HELD_OUT = 4096, 1234, 1000
# name: (format, source, angular)
SOURCES = {
    "gist1m": ("hdf5", "http://ann-benchmarks.com/gist-960-euclidean.hdf5", False),
    # DEEP-96 in the paper: 9,990,000 x 96
    "deep10m": ("hdf5", "http://ann-benchmarks.com/deep-image-96-angular.hdf5", True),
    # DEEP-256 in the paper: 1M x 256 with its own 1,000 queries, from the page that SAQ's data/README.md points to
    "deep256": ("tar", "https://www.cse.cuhk.edu.hk/systems/hash/gqr/dataset/deep1M.tar.gz", False),
    # the dataset of SAQ's python/download_dataset_openai.py: 26 parquet shards
    "openai1536": ("parquet", HF + "/Qdrant/dbpedia-entities-openai3-text-embedding-3-large-1536-1M/resolve/main/data/"
                   "train-{:05d}-of-00026.parquet", True),
    # the first 1,001,000 vectors of the corpus from which SAQ's paper takes 10M (Cohere Embed V3, TREC-RAG 2024)
    "msmarco1m": ("npy", HF + "/CohereLabs/msmarco-v2.1-embed-english-v3/resolve/main/passages_npy/"
                  "msmarco_v2.1_doc_segmented_{:02d}.npy", True),
}


def download(url, path):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    print(f"  downloading {url}", flush=True)
    subprocess.run(["curl", "-q", "-sS", "-L", "--fail", "--retry", "5", "-o", path + ".part", url], check=True)      # -q: no ~/.curlrc
    os.replace(path + ".part", path)
    return path


def hold_out(X):
    """(base, queries): 1,000 random rows with a fixed seed become the queries"""
    q = np.zeros(len(X), dtype=bool)
    q[np.random.default_rng(SEED).permutation(len(X))[:HELD_OUT]] = True
    return np.ascontiguousarray(X[~q]), np.ascontiguousarray(X[q])


def load_hdf5(url, raw):
    import h5py
    with h5py.File(download(url, os.path.join(raw, os.path.basename(url))), "r") as h:
        return np.asarray(h["train"], dtype=np.float32), np.asarray(h["test"], dtype=np.float32)


def load_parquet(url, raw):
    import pyarrow.parquet as pq
    column, parts = "text-embedding-3-large-1536-embedding", []
    for i in range(26):
        u = url.format(i)
        table = pq.read_table(download(u, os.path.join(raw, "openai1536", os.path.basename(u))), columns=[column])
        parts.append(np.asarray(table.column(column).to_pylist(), dtype=np.float32))
    return hold_out(np.concatenate(parts))


def load_npy(url, raw):
    parts, left = [], 1000000 + HELD_OUT
    for i in range(2):
        u = url.format(i)
        a = np.load(download(u, os.path.join(raw, "msmarco", os.path.basename(u))), mmap_mode="r")
        parts.append(np.asarray(a[:left], dtype=np.float32))
        left -= len(parts[-1])
    assert left == 0, "too few vectors in the shards"
    return hold_out(np.concatenate(parts))


def load_tar(url, raw):
    """the members *base.fvecs and *query.fvecs of the archive"""
    got = {}
    with tarfile.open(download(url, os.path.join(raw, os.path.basename(url))), "r:gz") as tf:
        for m in tf:
            for kind in ("base", "query"):
                if m.isfile() and m.name.lower().endswith(kind + ".fvecs") and kind not in got:
                    a = np.frombuffer(tf.extractfile(m).read(), dtype=np.int32)
                    a = a.reshape(-1, int(a[0]) + 1)
                    assert (a[:, 0] == a[0, 0]).all(), f"{m.name} is not an fvecs file"
                    got[kind] = np.ascontiguousarray(a[:, 1:]).view(np.float32)
    return got["base"], got["query"][:1000]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("names", nargs="+", choices=list(SOURCES), metavar="name")
    ap.add_argument("--root", default="data")
    ap.add_argument("--threads", type=int, default=0, help="for k-means and the ground truth (0: all)")
    a = ap.parse_args()
    import faiss
    faiss.omp_set_num_threads(a.threads or os.cpu_count())
    for name in a.names:
        kind, url, angular = SOURCES[name]
        out = os.path.join(a.root, name)
        if os.path.exists(os.path.join(out, "meta.json")):
            print(f"[{name}] prepared before")
            continue
        X, Q = {"hdf5": load_hdf5, "parquet": load_parquet, "npy": load_npy, "tar": load_tar}[kind](url, os.path.join(a.root, "raw"))
        if angular:
            vecs.normalize(X)
            vecs.normalize(Q)
        n, d = X.shape
        print(f"[{name}] {n} x {d}, {len(Q)} queries", flush=True)
        t = time.time()
        km = faiss.Kmeans(d, NLIST, niter=20, seed=SEED, verbose=False, max_points_per_centroid=256)
        km.train(X)
        C = km.centroids.astype(np.float32)
        flat = faiss.IndexFlatL2(d)
        flat.add(C)
        labels = flat.search(X, 1)[1].astype(np.int32)
        print(f"  k-means and assignment {time.time() - t:.0f} s", flush=True)
        t = time.time()
        exact = faiss.IndexFlatL2(d)
        exact.add(X)
        truth = exact.search(Q, 100)[1].astype(np.int32)
        print(f"  exact ground truth {time.time() - t:.0f} s", flush=True)
        os.makedirs(out, exist_ok=True)
        for file, array in (("base.fvecs", X), ("query.fvecs", Q), ("gt.ivecs", truth), ("centroids.fvecs", C), ("labels.ivecs", labels)):
            vecs.write(os.path.join(out, file), array)
        meta = {"name": name, "source": url, "angular_normalized": angular, "n": n, "d": d, "nq": len(Q), "nlist": NLIST,
                "kmeans": {"library": "faiss " + faiss.__version__, "niter": 20, "seed": SEED, "max_points_per_centroid": 256},
                "cluster_size": vecs.cluster_sizes(np.bincount(labels[:, 0], minlength=NLIST)),
                "ground_truth": "faiss IndexFlatL2, top 100 on the stored base vectors",
                "sha256_prefix": {f: vecs.digest(os.path.join(out, f)) for f in ("base.fvecs", "query.fvecs", "gt.ivecs")}}
        with open(os.path.join(out, "meta.json"), "w") as f:
            json.dump(meta, f, indent=2)
        print(f"  written to {out}: {meta['sha256_prefix']}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
