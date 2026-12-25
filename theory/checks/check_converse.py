"""Numerical checks of the converse (theory/README.md, section 3).
  Lemma A   random cells of the Gaussian plane with p >= 0.001: |first moment| <= I(p)
  Lemma B   g(p) = I(p)^2 / p is concave on [0, 1/2] and lies below (2/pi)(1 - p) on [1/2, 1]
  theorem   sum_i g(p_i) over random probability vectors never exceeds N^2 I(1/N)^2; the explained energy of random codes
            with 16 words in 1 to 24 dimensions stays below the bound as well
usage: python3 theory/checks/check_converse.py          (numpy; under a minute)"""
import math
from statistics import NormalDist

import numpy as np

ND = NormalDist()
rng = np.random.default_rng(1)
T = np.linspace(-9, 9, 1800001)
PDF = np.exp(-T * T / 2) / math.sqrt(2 * math.pi)
CDF = np.cumsum(PDF) * (T[1] - T[0])


def iso(p):
    """I(p) = phi(Phi^-1(p)), elementwise"""
    return np.interp(np.interp(p, CDF, T), T, PDF)


def main():
    z = rng.standard_normal((2000000, 2))
    worst = -1.0
    for _ in range(300):                      # cells: intersections of up to four random half-planes, and rings
        inside = np.ones(len(z), bool)
        for _ in range(rng.integers(1, 5)):
            a = rng.uniform(0, 2 * math.pi)
            inside &= z.dot([math.cos(a), math.sin(a)]) > rng.normal(0, 1)
        if rng.random() < 0.3:
            inside &= (z ** 2).sum(1) > rng.uniform(0, 4)
        p = inside.mean()
        if p > 1e-3:
            worst = max(worst, float(np.linalg.norm(z[inside].sum(0) / len(z)) - iso(p)))
    print(f"Lemma A: largest |first moment| - I(p) over 300 random cells = {worst:.1e}  (at most 0 up to the sampling error, 7e-4 per coordinate)")

    t = np.linspace(-8, 0, 800001)
    pdf, cdf = np.exp(-t * t / 2) / math.sqrt(2 * math.pi), 0.5 * np.array([math.erfc(-x / math.sqrt(2)) for x in t])
    print(f"Lemma B(a): smallest r(t) = (1 - t) Phi(t) - phi(t) on [-8, 0] = {((1 - t) * cdf - pdf).min():.1e}  (positive: g is concave)")
    p = np.linspace(0.5, 1 - 1e-9, 100001)
    print(f"Lemma B(b): largest g(p) - (2/pi)(1 - p) on [1/2, 1] = {(iso(p) ** 2 / p - 2 / math.pi * (1 - p)).max():.1e}  (at most 0 up to 1e-6)")

    for n in (2, 3, 4, 16, 256):
        bound = (n * ND.pdf(ND.inv_cdf(1 / n))) ** 2
        best = max(float((iso(q) ** 2 / q).sum(1).max()) for q in
                   (np.clip(rng.dirichlet(np.full(n, a), size=20000), 1e-12, 1) for a in (0.05, 0.2, 1, 5, 50, 1000)))
        print(f"theorem, N = {n}: largest sum g(p_i) over 120,000 random vectors = {best:.4f}, bound {bound:.4f}")
    best = 0.0
    for _ in range(200):
        n = int(rng.integers(1, 25))
        z, c = rng.standard_normal((20000, n)), rng.standard_normal((16, n)) * rng.uniform(0.2, 2, (16, 1))
        word = np.argmax(z.dot(c.T) - rng.uniform(0, 1) * (c * c).sum(1), axis=1)
        mean = (c[word] * z).sum(1).mean()
        best = max(best, float(max(mean, 0) ** 2 / (c[word] ** 2).sum(1).mean()))
    print(f"theorem, N = 16: largest explained energy of 200 random codes = {best:.3f}, bound {(16 * ND.pdf(ND.inv_cdf(1 / 16))) ** 2:.3f}")


if __name__ == "__main__":
    main()
