"""SAQ's data folder for the TREC queries of MSMARCO-10M: the base is that of msmarco10m, so its indexes and PCA files are linked,
and only the queries are projected, with SAQ's matrix as its pca.py does.  Check: the same computation on the held-out queries
must give SAQ's own file.
usage: python scripts/data/link_real_queries.py          (after scripts/data/prepare.sh has built the indexes of msmarco10m)"""
import os

import numpy as np

import vecs

SAQ, SRC, DST = "third_party/SAQ/data", "msmarco10m", "msmarco10m_rq"


def main():
    src, dst = os.path.join(SAQ, SRC), os.path.join(SAQ, DST)
    os.makedirs(dst, exist_ok=True)
    for f in sorted(os.listdir(src)):
        if f.endswith(".index"):
            link = f
        elif f.startswith(SRC + "_") and f.endswith(".fvecs") and "query" not in f:
            link = DST + f[len(SRC):]
        else:
            continue
        if not os.path.lexists(os.path.join(dst, link)):
            os.symlink(os.path.join("..", SRC, f), os.path.join(dst, link))
    A = vecs.rows(os.path.join(src, SRC + "_pca_matrix.fvecs")).astype(np.float64)
    mean = vecs.rows(os.path.join(src, SRC + "_pca_mean.fvecs")).astype(np.float64)

    def project(name):
        Q = vecs.rows(os.path.join("data", name, "query.fvecs")).astype(np.float64)
        return np.ascontiguousarray(((Q - mean) @ A.T).astype(np.float32))

    vecs.write(os.path.join(dst, DST + "_query_pca.fvecs"), project(DST))
    diff = float(np.abs(project(SRC) - vecs.rows(os.path.join(src, SRC + "_query_pca.fvecs"))).max())
    print(f"{dst}: {len(os.listdir(dst))} files; projection of the held-out queries against SAQ's file: largest difference {diff:.1e}")
    assert diff < 1e-4


if __name__ == "__main__":
    main()
