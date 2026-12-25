"""The numerical constants of theory/README.md, by numerical integration (sections 2 and 3) and exact encoding (section 5).
  three codes        explained energy m and constant c = 4 / m for lookups of 4 bits
  wider tables       c of the largest-coordinate code and the lower bound c_low, for lookups of b bits
  variance factors   kappa_L of the L-bit grid code at finite dimension d (random unit vectors, best scale per vector) and for
                     d -> infinity, with the thresholds theta_L that follow from them
usage: python3 theory/checks/constants.py          (numpy; a few seconds)"""
import math
from statistics import NormalDist

import numpy as np

ND = NormalDist()
X = np.linspace(-10, 12, 2200001)
DX = X[1] - X[0]
PDF = np.exp(-X * X / 2) / math.sqrt(2 * math.pi)
CDF = np.cumsum(PDF) * DX - PDF * DX / 2


def e_max(n):
    """E max of n standard normal variables"""
    return float((X * n * CDF ** (n - 1) * PDF).sum() * DX)


def e_max_abs(n):
    """E max |.| of n standard normal variables"""
    p = X >= 0
    return float((X[p] * n * np.clip(2 * CDF[p] - 1, 0, 1) ** (n - 1) * 2 * PDF[p]).sum() * DX)


def m_simplex(n):
    return n / (n - 1) * e_max(n) ** 2


def m_bound(n):
    """N^2 I(1/N)^2, the converse of section 3"""
    return (n * ND.pdf(ND.inv_cdf(1 / n))) ** 2


def kappa(bits, d, trials, rng):
    """mean of tan^2 of the angle between a random direction and its nearest grid direction: all scales are tried exactly"""
    n, out = 2 ** (bits - 1), []
    for _ in range(trials):
        x = np.abs(rng.standard_normal(d))
        x /= np.linalg.norm(x)
        if bits == 1:
            out.append(d / x.sum() ** 2 - 1)
            continue
        step = np.concatenate([j / x for j in range(1, n)])              # the scale at which coordinate i reaches level j + 1/2
        coord, level = np.tile(np.arange(d), n - 1), np.repeat(np.arange(1, n), d)
        order = np.argsort(step, kind="stable")
        coord, level = coord[order], level[order]
        ip = 0.5 * x.sum() + np.concatenate([[0], np.cumsum(x[coord])])
        sq = 0.25 * d + np.concatenate([[0], np.cumsum((level + 0.5) ** 2 - (level - 0.5) ** 2)])
        out.append((sq / ip ** 2).min() - 1)
    return float(np.mean(out))


def kappa_limit(bits):
    """d -> infinity: the best step of the grid for one standard normal coordinate"""
    n, best = 2 ** (bits - 1), math.inf
    for step in np.linspace(0.05, 4, 8001):
        t = [i * step for i in range(n)]
        p = [2 * ((1 if i == n - 1 else ND.cdf(t[i + 1])) - ND.cdf(t[i])) for i in range(n)]
        m = [2 * (ND.pdf(t[i]) - (0 if i == n - 1 else ND.pdf(t[i + 1]))) for i in range(n)]
        best = min(best, sum((i + 0.5) ** 2 * p[i] for i in range(n)) / sum((i + 0.5) * m[i] for i in range(n)) ** 2 - 1)
    return best


def main():
    print("three codes with lookups of 4 bits")
    a, b = e_max_abs(8), e_max(16)
    for name, m in (("sign", 8 / math.pi), (f"cross-polytope (E max|Z| of 8 = {a:.4f})", a * a), (f"simplex (E max Z of 16 = {b:.4f})", m_simplex(16))):
        print(f"  {name}: m = {m:.4f}, c = {4 / m:.4f}")
    print(f"  bound of the converse: m <= {m_bound(16):.4f}, c >= {4 / m_bound(16):.4f}")
    print("lookups of b bits: c_low, c of the largest-coordinate code, room 1 - c_low / c")
    for b in (1, 2, 3, 4, 5, 6, 8, 10, 12, 16):
        n = 2 ** b
        c, low = b / m_simplex(n) if b > 1 else math.pi / 2, b / m_bound(n)
        print(f"  b = {b:2d}: {low:.3f}  {c:.3f}  {100 * (1 - low / c):.1f}%")
    print(f"  limit 1 / (2 ln 2) = {1 / (2 * math.log(2)):.3f}")
    print("variance factors kappa_1..kappa_4 of the grid code; thresholds theta_1..theta_4 with the sign prefix below one bit")
    rng = np.random.default_rng(1)
    for d in (64, 96, 128, 192, 0):
        k = [kappa(L, d, 2000, rng) if d else kappa_limit(L) for L in (1, 2, 3, 4)]
        th = [2 / math.pi] + [1 / (k[i - 1] - k[i]) for i in (1, 2, 3)]
        print(f"  d = {d or 'infinity'}: " + " ".join(f"{v:.4f}" for v in k) + "   " + " ".join(f"{v:.3g}" for v in th))


if __name__ == "__main__":
    main()
