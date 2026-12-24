"""Test a short tridiagonal problem against dense matrices and count laws."""

from fractions import Fraction as Q
from math import ceil, exp, pi, sqrt

import numpy as np
from scipy.stats import binom

from folded_rule import Grid, positive, vector
from local_check import worst
from risk_check import risk, top


def spectral():
    checks = 0
    for h in (2, 3, 5, 8, 11, 19, 32):
        for z in (Q(0), Q(1, 10**4), Q(1, 8), Q(2), Q(13), Q(300)):
            d, k, edges, w = vector(z, h)
            matrix = np.diag(edges, 1) + np.diag(edges, -1)
            matrix[-1, -1] = edges[-1]
            bound = float(np.linalg.eigvalsh(matrix)[-1])
            assert positive(k, edges) and k - 2.0001 <= max(bound, 2 * edges[-1]) < k
            assert min(w) > 0
            for row, x in zip(matrix.tolist(), w, strict=True):
                assert k * x == d + sum(a * b for a, b in zip(row, w, strict=True))
                checks += 1
            assert k >= 2 * edges[-1]
            for j, a in enumerate(edges):
                assert 0 <= a / d - exp(-j * float(z) / 8) + 1e-14 <= 2 / h**2
    print("rows checked against dense matrices", checks)


def thresholds(rule):
    result = [1]
    for i in range(1, rule.levels):
        a, b = rule.line(i)
        lo = ceil(rule.n * rule.d * i)
        hi = ceil(rule.n * rule.d * (i + 1))
        boundary = max(lo, min(hi, b // a + 1)) if a else (lo if b < 0 else hi)
        assert rule(boundary - 1) <= i < rule(boundary)
        result.append(boundary)
    return result


def compare():
    print("L, z, retained edges, ordinary/optimal, folded/optimal, midpoint/optimal")
    for levels in (10, 40, 160, 320):
        w = Q(1, 2 * levels)
        d = w / levels
        _, rate = top(float(w), levels)
        for z in (Q(1, 2), Q(1), Q(4), Q(10)):
            c = z * levels
            n = int(c * levels / d)
            unit = 2 * exp(-n * rate) / sqrt(2 * pi * c)
            optimum = unit * risk(n, float(w), levels, unit)
            errors = [worst(n, d, levels, 1) / optimum]
            p = np.arange(levels + 1) * float(d)
            for midpoint in (False, True):
                rule = Grid(n, d, levels, midpoint=midpoint)
                bounds = thresholds(rule)
                left = binom.cdf(np.array([0] + bounds) - 1, n, p)
                right = binom.sf(np.array(bounds + [n + 1]) - 1, n, p)
                errors.append(max(left + right) / optimum)
            assert min(errors) > 1 - 1e-5
            print(levels, z, len(rule.weights) - 1,
                  *(round(x, 6) for x in errors), flush=True)


def huge():
    levels = 1 << 4096
    n = 2 * levels**4
    d = Q(1, 2 * levels**2)
    rule = Grid(n, d, levels)
    for i in (1, levels // 2, levels - 3, levels):
        assert rule(int(i * n * d)) == i
    print("n bits, retained edges", n.bit_length(), len(rule.weights) - 1, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    spectral()
    huge()
    compare()
