"""Numerical diagnostics for Binomial grids. NumPy and SciPy required.

The binomial calculation uses probabilities near the SMALL end of the
CDF rather than subtracting tail errors from 1. It visits one boundary
per digit, never an array of length equal to the number of trials.
"""

from math import ceil, exp, factorial, log1p, pi, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq, linprog
from scipy.special import betainc, betaincc
from scipy.stats import binom


def fits(n, w, levels, error):
    """Greedily assign a right tail with a randomized boundary, top down."""
    spent = 0.0
    for i in range(levels, 0, -1):
        if spent >= error:
            return False
        p, q = i * w / levels, (i - 1) * w / levels
        u = error - spent

        def left(k, p=p):
            if k < 0:
                return 0.0
            if k >= n:
                return 1.0
            return betaincc(k + 1, n - k, p)

        def right(k, q=q):
            if k < 0:
                return 1.0
            if k >= n:
                return 0.0
            return betainc(k + 1, n - k, q)

        k = int(binom.ppf(u, n, p))
        while left(k) < u:
            k += 1
        while left(k - 1) >= u:
            k -= 1
        # Leave the fraction f of the atom at k to the lower levels.
        f = (u - left(k - 1)) / (left(k) - left(k - 1))
        assert 0 <= f <= 1
        if i == 1:
            return k > 0 or 1 - f <= error
        spent = (1 - f) * right(k - 1) + f * right(k)
    raise ValueError("positive number of levels required")


def risk(n, w, levels, unit=1.0):
    low, high = 0.0, min(0.5 / unit, 5.0)
    if not fits(n, w, levels, high * unit):
        high = (1 - 0.5 / (levels + 1)) / unit
        assert fits(n, w, levels, high * unit)
    for _ in range(40):
        x = (low + high) / 2
        if fits(n, w, levels, x * unit):
            high = x
        else:
            low = x
    return high


def shape(t):
    if t == 0:
        return 2.0
    size = max(3, ceil(240 / t) + 2)
    # Omitted edges <= exp(-30). Norm of the tail <= twice this.
    off = np.exp(-np.arange(size - 1) * t / 8)
    return eigh_tridiagonal(
        np.zeros(size),
        off,
        select="i",
        select_range=(size - 1, size - 1),
        eigvals_only=True,
    )[0]


def top(w, levels):
    a = log1p(1 / (levels - 1))
    b = log1p(w / levels / (1 - w))
    y = b / (a + b)
    price = y * log1p((y - w) / w) + (1 - y) * log1p((w - y) / (1 - w))
    return y, price


def crossover():
    print("levels, c/L, N, scaled risk, limiting norm")
    for levels in (10, 40, 160, 320):
        w = 1 / (2 * levels)
        _, rate = top(w, levels)
        for t in (0.5, 1, 4, 10):
            c = t * levels
            n = round(c * levels**2 / w)
            unit = 2 * exp(-n * rate) / sqrt(2 * pi * c)
            scaled = risk(n, w, levels, unit)
            print(levels, t, n, round(scaled, 6), round(shape(t), 6), flush=True)
    print("t, (2 - norm)/(t/4)^(2/3)")
    for t in (1, 0.1, 0.01, 0.001):
        print(t, round((2 - shape(t)) / (t / 4) ** (2 / 3), 6), flush=True)


def direct(n, w, levels):
    """Independent least-favorable prior LP on the entire count space."""
    p = np.arange(levels + 1) * w / levels
    ll = binom.pmf(np.arange(n + 1)[:, None], n, p[None, :])
    # For each count and hypothesis bound prior times likelihood by one variable.
    blocks = [
        np.hstack((np.diag(row), -np.eye(n + 1)[[j] * len(p)]))
        for j, row in enumerate(ll)
    ]
    costs = np.concatenate((np.zeros(len(p)), np.ones(n + 1)))
    a = np.vstack(blocks)
    res = linprog(
        costs,
        A_ub=a,
        b_ub=np.zeros(len(a)),
        A_eq=[1 - costs],
        b_eq=[1],
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-10,
            "dual_feasibility_tolerance": 1e-10,
        },
    )
    assert res.success
    return 1 - res.fun


def finite():
    total = 0
    for n in (1, 3, 9, 35, 64):
        for levels in (1, 2, 3, 5, 6):
            for w in (0.125, 0.375, 0.75):
                a, b = direct(n, w, levels), risk(n, w, levels)
                assert abs(a - b) < 1e-7, (n, w, levels, a, b)
                total += 1
    print("LP checks", total)


def sparse_limit(u):
    """Solve the coverage equation in the Poisson experiment, numerically."""
    if u == 0:
        return 1.0
    roots, weights = np.polynomial.legendre.leggauss(32)

    def excess(a):
        budget = u / a
        x = log1p(budget)
        for y in range(1, 80):
            if x >= u:
                return x - u

            def residual(z, y=y, x=x):
                h = (z - x) / 2
                sample = x + h * (1 + roots)
                return (
                    h * factorial(y) * (weights @ (np.exp(sample) / sample**y)) - budget
                )

            if residual(u) <= 0:
                # Crosses u at this step. Only the sign matters.
                return 1.0
            x = brentq(residual, x, u, xtol=1e-14, rtol=1e-14)
        return x - u

    return brentq(excess, 0.5, 2 + 2 * u, xtol=1e-11, rtol=1e-11)


def sparse():
    print("u, scaled successes at 50 and 200 levels, Poisson prediction")
    for u in (0.125, 1, 4, 12):
        w = 1 / 1024
        n = round(u / w)
        print(
            u,
            *(round((l + 1) * (1 - risk(n, w, l)), 6) for l in (50, 200)),
            round(sparse_limit(u), 6),
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    finite()
    sparse()
    crossover()
