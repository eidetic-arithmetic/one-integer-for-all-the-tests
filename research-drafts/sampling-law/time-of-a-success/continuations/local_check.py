"""Compare compressed integer walks, dense calculations and minimax errors."""

from fractions import Fraction as Q
from math import ceil, exp, pi, sqrt

import numpy as np
from scipy.stats import binom

from local_rule import ceiling, choose, depth, edge, line, weights
from risk_check import risk, top


def paths():
    count = 0
    for h in (1, 2, 3, 5, 8, 11):
        a = h**2
        for z in (Q(0), Q(1, 9), Q(1), Q(13), Q(200)):
            length = 5 * h + 5
            adj = np.zeros((length, length), dtype=object)
            for j in range(length - 1):
                x = 1 / (1 + j * z / (8 * h)) ** h
                adj[j, j + 1] = adj[j + 1, j] = ceil(a * x)
                assert edge(z, j, h) == adj[j, j + 1]
            k = ceiling(z, h)
            powers = np.linalg.matrix_power(adj, h)
            assert (k - 1) ** h < max(powers.sum(axis=1)) <= k**h
            v = np.zeros(length, dtype=object)
            for j in range(h):
                v += k ** (h - j - 1) * np.linalg.matrix_power(adj, j).sum(axis=1)
            assert all(adj @ v <= k * v)
            for j in range(length - h - 1):
                assert weights(z, h, j, k) == (v[j], v[j + 1])
                count += 1
    print("local vertex pairs checked against dense powers", count)


def cuts(n, d, levels, h):
    """First count decoded strictly above level i, one per i<L."""
    result = [1]
    for i in range(1, levels):
        a, b = line(n, d, levels, i, h)
        lo, hi = ceil(n * d * i), ceil(n * d * (i + 1))
        if not a:
            result.append(lo if b < 0 else hi)
        else:
            result.append(max(lo, min(hi, b // a + 1)))
    return result


def finite():
    count = 0
    for levels in (2, 3, 7, 15):
        for n in (1, 9, 25, 100, 137):
            for w in (Q(1, 3), Q(1, 17), Q(3, 4)):
                d = w / levels
                boundaries = cuts(n, d, levels, depth(n, d, levels))
                for y in range(n + 1):
                    assert choose(n, y, d, levels) == sum(y >= x for x in boundaries)
                    count += 1
    print("sample decisions checked against all boundaries", count)


def worst(n, d, levels, h):
    p = np.arange(levels + 1) * float(d)
    bounds = cuts(n, d, levels, h)
    left = binom.cdf(np.array([0] + bounds) - 1, n, p)
    right = binom.sf(np.array(bounds + [n + 1]) - 1, n, p)
    return max(left + right)


def compare():
    print("L, z, depth, ordinary/optimal, local/optimal")
    for levels in (10, 40, 160, 320):
        w = Q(1, 2 * levels)
        d = w / levels
        _, rate = top(float(w), levels)
        for z in (Q(1, 2), Q(1), Q(4), Q(10)):
            c = z * levels
            n = int(c * levels / d)
            unit = 2 * exp(-n * rate) / sqrt(2 * pi * c)
            optimum = unit * risk(n, float(w), levels, unit)
            h = depth(n, d, levels)
            r = [worst(n, d, levels, k) / optimum for k in (1, h)]
            assert min(r) > 1 - 1e-5
            print(levels, z, h, *[round(x, 5) for x in r], flush=True)


def large():
    levels = 1 << 4096
    d = Q(1, 2 * levels**2)
    n = 2 * levels**4
    h = depth(n, d, levels)
    for i in (1, levels // 2, levels - 3, levels):
        y = int(i * n * d)
        assert choose(n, y, d, levels) == i
    print("largest power of two, n bits, depth", levels.bit_length() - 1,
          n.bit_length(), h, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    paths()
    finite()
    large()
    compare()
