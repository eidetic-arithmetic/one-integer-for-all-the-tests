"""Finite tests and a fixed-seed experiment for read_path.py."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import cos, pi
from random import Random

import numpy as np

from explore import norm
from read_path import Reading, band, read


def replay(m, path, rng):
    asked = []

    def oracle(indices):
        asked.append(indices)
        return tuple(path[i] if i < len(path) else 0 for i in indices)

    ans = read(m, oracle, rng=rng)
    assert asked == [ans.first] + ([ans.second] if ans.second else [])
    assert len(asked) <= 1 + int(rng is not None)
    all_indices = [j for row in asked for j in row]
    assert len(all_indices) == len(set(all_indices))
    for j in all_indices:
        assert ans.weights[j] == (path[j] if j < len(path) else 0)
    return ans


def small():
    count = 0
    for rev in combinations_with_replacement(range(4), 10):
        path = (Q(1), *(Q(i, 3) for i in reversed(rev)))
        for rng in (None, Random(215)):
            ans = replay(4, path, rng)
            lo, hi = ans.enclose(15)
            assert hi - lo <= Q(1, 1 << 15)
            assert float(lo) - 1e-12 <= ans.estimate() <= float(hi) + 1e-12
            count += 1
    assert band(Q(1), Q(1, 2), 8) == 1
    assert band(Q(1), Q(1, 2) - Q(1, 4096), 8) == 2
    print("exact surrogate intervals", count)


def hidden():
    """Every single unseen bit has a positive cost even in the least case."""
    for n in (16, 32, 64, 128, 256):
        x = 1 - np.arange(n) / n**3
        ref = norm(x)
        diffs = []
        for j in range(n // 4, 3 * n // 4):
            y = x.copy()
            y[j] += 0.5 / n**3
            diffs.append((norm(y) - ref) * n**4)
        print("n, smallest single cost times n^4", n, round(min(diffs), 6))
        assert min(diffs) > 0.25


def experiment():
    rng = Random(16828)
    print("m, first, second, fixed error * m^3, mean error * m^3.5, repetitions")
    for m in (8, 16, 32, 64, 128):
        length = 4 * m
        path = tuple(1 - Q(j, length**3) for j in range(length))
        exact = norm(np.array(path, dtype=float))
        plain = replay(m, path, None)
        err = abs(plain.estimate() - exact)
        errors = []
        for _ in range(128):
            ans = replay(m, path, rng)
            errors.append(abs(ans.estimate() - exact))
        print(m, len(ans.first), len(ans.second), round(err * m**3, 6),
              round(float(np.mean(errors)) * m**3.5, 6), len(errors), flush=True)
        assert err < 4 / m**3
        # A jump just before the end of a cell needs the deterministic refinement.
        end = 4 * m - 1
        exact = 2 * cos(pi / (end + 2))
        cliff = replay(m, (1,) * end, rng)
        assert abs(cliff.estimate() - exact) < 10 / m**3.5


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    small()
    hidden()
    experiment()
