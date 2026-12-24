"""Small finite reading problems, with all monotone paths and all decisions."""

from functools import lru_cache
from itertools import combinations, combinations_with_replacement, groupby
from math import cos, pi

import numpy as np
from scipy.linalg import eigh_tridiagonal


def norm(a):
    """Largest eigenvalue of a symmetric path with edge weights a."""
    n = len(a)
    return eigh_tridiagonal(
        np.zeros(n + 1), a, select="i", select_range=(n, n), eigvals_only=True
    )[0]


def all_readings(n, levels, budget):
    # Index zero is given. Remaining weights in {0,1/levels,...,1}.
    paths = tuple(
        (levels,) + a[::-1]
        for a in combinations_with_replacement(range(levels + 1), n - 1)
    )
    value = tuple(norm(a) / levels for a in paths)
    everyone = tuple(range(len(paths)))

    def spread(c):
        vals = [value[i] for i in c]
        return max(vals) - min(vals)

    def groups(c, places):
        def key(i):
            return tuple(paths[i][j] for j in places)

        for _, group in groupby(sorted(c, key=key), key=key):
            yield tuple(group)

    @lru_cache(None)
    def adaptive(c, b):
        if b == 0 or len(c) < 2:
            return spread(c)
        best = spread(c)
        for j in range(1, n):
            children = list(groups(c, (j,)))
            if len(children) > 1:
                best = min(best, max(adaptive(child, b - 1) for child in children))
        return best

    # Compute optimal simultaneous positions without using the adaptive tree.
    fixed = {}
    for places in combinations(range(1, n), budget):
        widths = {}
        for a, x in zip(paths, value, strict=True):
            obs = tuple(a[j] for j in places)
            lo, hi = widths.get(obs, (x, x))
            widths[obs] = min(lo, x), max(hi, x)
        fixed[places] = max(v - u for u, v in widths.values())
    prefix = fixed[tuple(range(1, budget + 1))]
    best = min(fixed, key=fixed.get)
    tree = adaptive(everyone, budget)
    assert tree <= fixed[best] + 1e-12 <= prefix + 2e-12
    assert prefix <= 2 * (1 - cos(pi / (budget + 3))) + 1e-12
    if levels == 1 and 2**budget >= n:
        assert tree < 1e-12
    return len(paths), best, tuple(round(float(v) / 2, 8) for v in (prefix, fixed[best], tree))


def shift():
    total = 0
    print("delay starts after edge R, largest cost times R^3, flat cost times R^3")
    for r in (4, 8, 16, 32, 64, 128):
        # Flat up to and including index r, then choose one of several drops.
        values = []
        for initial in (0, 0.05, 1.0, 5.0):
            for height in (0, 0.25, 0.9, 0.99, 1 - 1 / r**2):
                for extra in (0, r, 3 * r):
                    left = 1 - initial * np.arange(r + 1) / r**3
                    right = np.full(extra, left[-1] * height)
                    a = np.r_[left, right]
                    b = np.r_[left, left[-1], right]
                    values.append((norm(b) - norm(a)) * r**3)
                    total += 1
        assert min(values) > -1e-8
        exact = 2 * r**3 * (cos(pi / (r + 4)) - cos(pi / (r + 3)))
        assert abs(exact - values[0]) < 1e-7
        print(r, round(max(values), 6), round(exact, 6))
    print("delay comparisons", total)


def cliffs():
    # The last reported location n is a sentinel edge of known weight zero.
    tests = 0
    worst = 0.0
    grid = (0, 0.25, 0.5, 0.75, 0.875, 0.95, 0.975, 0.99, 0.999, 1)
    for n in (5, 8, 12, 24):
        for budget in (1, 2, 3):
            choices = list(combinations(range(1, n), budget))
            np.random.default_rng(67).shuffle(choices)
            for sites in choices[:160]:
                idx = (0, *sites, n)
                gap = max(
                    2 * (cos(pi / (v + 2)) - cos(pi / (u + 3)))
                    for u, v in zip(idx, idx[1:])
                )
                for values in combinations_with_replacement(grid, budget):
                    reply = (1, *values[::-1], 0)
                    upper, lower = np.zeros(n), np.zeros(n)
                    for j, (u, v) in enumerate(zip(idx, idx[1:])):
                        upper[u:v] = reply[j]
                        lower[u] = reply[j]
                        lower[u + 1:v] = reply[j + 1]
                    difference = norm(upper) - norm(lower) - gap
                    if difference > worst:
                        worst = difference
                    if difference > 1e-8:
                        raise AssertionError((idx, reply, difference))
                    tests += 1
    print("completion pairs tested, max excess", tests, worst)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    print("edges, levels, budget, paths, best fixed, errors prefix/fixed/adaptive")
    for levels in (1, 3, 5):
        for budget in (1, 2, 3):
            print(8, levels, budget, *all_readings(8, levels, budget), flush=True)
    shift()
    cliffs()
