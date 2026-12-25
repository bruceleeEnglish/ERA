"""Files of vectors, shared by the scripts of this folder: .fvecs / .ivecs (every row: the dimension as int32, then the values)."""
import hashlib
import os

import numpy as np


def append(f, a):
    """appends the rows of a (float32 or int32) to an open file"""
    n, d = a.shape
    out = np.empty((n, d + 1), dtype=np.int32)
    out[:, 0] = d
    out[:, 1:] = np.ascontiguousarray(a).view(np.int32) if a.dtype == np.float32 else a
    out.tofile(f)


def write(path, a):
    with open(path, "wb") as f:
        append(f, a)


def shape(path):
    d = int(np.fromfile(path, dtype=np.int32, count=1)[0])
    return os.path.getsize(path) // (4 * (d + 1)), d


def rows(path, lo=0, hi=None, dtype=np.float32):
    """rows lo..hi-1 as a contiguous array"""
    n, d = shape(path)
    m = np.memmap(path, dtype=np.int32, mode="r").reshape(n, d + 1)
    return np.ascontiguousarray(m[lo:n if hi is None else hi, 1:]).view(dtype)


def normalize(a):
    """scales every row to unit length, in place"""
    length = np.linalg.norm(a, axis=1, keepdims=True)
    a /= np.where(length > 0, length, 1.0)
    return a


def digest(path, limit=1 << 26):
    """the first 16 hex digits of the SHA-256 of the first 64 MiB"""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read(limit))
    return h.hexdigest()[:16]


def cluster_sizes(labels_per_cluster):
    s = labels_per_cluster
    return {"min": int(s.min()), "median": float(np.median(s)), "max": int(s.max()), "empty": int((s == 0).sum())}
