"""DEEP-96 for SAQ: every vector padded with zeros to a multiple of 64 dimensions, in SAQ's file layout.  SAQ cannot load its
own index for other dimensions (the index file stores the unpadded dimension next to the padded variances).  Zeros change no
distance; the ground truth and the labels are links.
usage: python scripts/data/pad_for_saq.py data/deep10m third_party/SAQ/data deep10m_p128"""
import os
import sys

import numpy as np

import vecs


def main():
    data, saq, name = sys.argv[1:4]
    out = os.path.join(saq, name)
    os.makedirs(out, exist_ok=True)
    for src, dst in (("base", "base"), ("query", "query"), ("centroids", "centroid_4096")):
        path = os.path.join(data, src + ".fvecs")
        n, d = vecs.shape(path)
        D = (d + 63) // 64 * 64
        with open(os.path.join(out, f"{name}_{dst}.fvecs"), "wb") as f:
            for lo in range(0, n, 1 << 20):
                X = vecs.rows(path, lo, min(n, lo + (1 << 20)))
                vecs.append(f, np.pad(X, ((0, 0), (0, D - d))))
        print(f"{name}_{dst}.fvecs: {n} x {d} -> {D}")
    for src, dst in (("gt", "groundtruth"), ("labels", "cluster_id_4096")):
        link = os.path.join(out, f"{name}_{dst}.ivecs")
        if not os.path.lexists(link):
            os.symlink(os.path.abspath(os.path.join(data, src + ".ivecs")), link)


if __name__ == "__main__":
    main()
