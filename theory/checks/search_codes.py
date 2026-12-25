"""Is there a code with 16 words that explains more energy per lookup than the polytopes?  Lloyd's algorithm from random starts
searches for the best 16-point quantizer of the n-dimensional standard Gaussian (theory/README.md, section 4).  It finds local
optima, so its values are lower bounds of the best m; they are evaluated on fresh samples (noise about 0.003).
  n = 2          2 bits per dimension, against the grid code             n = 4    1 bit, against the sign code
  n = 8          1/2 bit, against the cross-polytope                     n >= 15  against the simplex
usage: python3 theory/checks/search_codes.py [n ...]          (numpy; about a minute for the default list)"""
import math
import sys

import numpy as np

USED = {2: ("2-bit grid code, limit d -> infinity", 2 / 1.1349), 4: ("sign code", 8 / math.pi), 8: ("cross-polytope", 3.1804),
        15: ("simplex", 3.3266), 16: ("simplex", 3.3266), 20: ("simplex", 3.3266), 24: ("simplex", 3.3266)}


def nearest(z, c):
    return np.argmax(z.dot(c.T) - 0.5 * (c * c).sum(1), axis=1)


def search(n, words=16, samples=200000, rounds=60, starts=4):
    rng, best = np.random.default_rng(n), 0.0
    z, test = rng.standard_normal((samples, n)).astype(np.float32), rng.standard_normal((4 * samples, n)).astype(np.float32)
    for _ in range(starts):
        c = z[rng.choice(samples, words, replace=False)].copy()
        for _ in range(rounds):
            cell = nearest(z, c)
            for i in range(words):
                if (cell == i).any():
                    c[i] = z[cell == i].mean(0)
        word = c[nearest(test, c)]
        best = max(best, float((word * test).sum(1).mean() ** 2 / (word * word).sum(1).mean()))
    return best


for n in [int(x) for x in sys.argv[1:]] or [2, 4, 6, 8, 12, 15, 16, 24]:
    m = search(n)
    print(f"n = {n:2d} ({4 / n:.2f} bits per dimension): m = {m:.3f}, c = {4 / m:.3f}" + (f"   {USED[n][0]}: m = {USED[n][1]:.3f}" if n in USED else ""), flush=True)
