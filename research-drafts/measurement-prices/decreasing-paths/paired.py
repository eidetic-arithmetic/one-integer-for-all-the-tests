"""Matched caps on exact locations, with and without a second look.

These are developed examples. The different selections are measured on
the same finite input sets. Each procedure sees only queried values.
"""

from fractions import Fraction as Q
from random import Random

import numpy as np

from explore import norm
from read_path import Reading, read, scaffold


class Middle:
    """Replace uniform random choices by deterministic lower midpoints."""

    def randrange(self, a, b):
        return (a + b - 1) // 2


def fixed(cells, ask, rng):
    """One interior representative of every nontrivial cell, chosen in advance."""
    extra = {
        c.left: rng.randrange(c.left + 1, c.right)
        for c in cells if c.right > c.left + 1
    }
    positions = tuple(sorted([c.right for c in cells] + list(extra.values())))
    values = {0: Q(1)}
    values.update(zip(positions, ask(positions), strict=True))
    out = [values[0]]
    for cell in cells:
        a, b = cell.left, cell.right
        if b > a + 1:
            out.extend([values[extra[a]]] * (b - a - 1))
        out.append(values[b])
    return Reading(out, positions, ())


def run():
    print("m, cap, family, reads min-max, mean absolute error times m^3")
    print("order fixed-midpoint, fixed-uniform, feedback-midpoint, feedback-uniform")
    for m in (16, 32, 64, 128):
        cells = list(scaffold(m))
        budget = len(cells) + sum(c.right > c.left + 1 for c in cells)
        n = 4 * m
        for family in ("slow", "late", "early", "cut"):
            if family == "slow":
                path = tuple(1 - Q(j, n**3) for j in range(n))
            elif family == "cut":
                path = (Q(1),) * (n - 1)
            else:
                # Same decline on each long cell, concentrated at one of its ends.
                delay = 1 if family == "late" else 2
                path = tuple(
                    1 - Q(j if j < 2 * m else 4 * ((j + delay) // 4), n**3)
                    for j in range(n)
                )
            assert all(a >= b for a, b in zip(path, path[1:]))
            exact = norm(np.array(path, dtype=float))
            totals, ranges = [], []
            for feedback in (False, True):
                for randomize in (False, True):
                    rng = Random(719) if randomize else Middle()
                    counts, errors = [], []
                    for _ in range(64 if randomize else 1):
                        calls = []

                        def ask(indices):
                            calls.append(indices)
                            return tuple(path[i] if i < len(path) else Q(0) for i in indices)

                        result = read(m, ask, rng=rng) if feedback else fixed(cells, ask, rng)
                        assert len(calls) <= 1 + int(feedback)
                        used = [i for call in calls for i in call]
                        assert len(set(used)) == len(used) <= budget
                        counts.append(len(used))
                        errors.append(abs(result.estimate() - exact))
                    totals.append(round(float(np.mean(errors)) * m**3, 7))
                    ranges.append((min(counts), max(counts)))
            print(m, budget, family, ranges, totals, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    run()
