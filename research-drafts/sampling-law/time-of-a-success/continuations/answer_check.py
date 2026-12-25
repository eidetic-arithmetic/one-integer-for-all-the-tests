"""Exact small games for the probability of recovering every unknown count.

The prior is uniform on a box. Success labels are binary. Compute the
optimal average success with full timing, arbitrary feedback, feedback
restricted to equality and a fixed schedule. No floating-point posteriors.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import prod


def trial(levels, masses, background, total, n):
    """All masses in common units of 1/total, one increment per level."""
    k = len(masses)
    assert len(levels) == k and all(w > 0 for w in masses)
    points = list(product(*(range(a+1) for a in levels)))
    signals = [tuple(i*w for i, w in zip(x, masses)) for x in points]
    failure = tuple(total - background - sum(v) for v in signals)
    assert min(failure) > 0
    # Exchange symbols so the known background date gets the second.
    # An empty first label is dominated by any nonempty choice.
    labels = range(1, 1 << k)
    singleton = [j for j in labels if j & (j-1) == 0]
    actions = {}
    for j in labels:
        first = tuple(sum(v[i] for i in range(k) if j >> i & 1) for v in signals)
        second = tuple(total-f-p for f, p in zip(failure, first))
        actions[j] = (failure, first, second)
    actions[0] = (failure, (background,)*len(points), *zip(*signals))
    initial = (1,)*len(points)
    base = len(points) * total**n

    def update(weights, probs):
        return tuple(x*y for x, y in zip(weights, probs))

    @lru_cache(None)
    def adaptive(weights, left, restricted):
        if left == 0 or not any(weights):
            return max(weights)
        return max(
            sum(adaptive(update(weights, p), left-1, restricted) for p in actions[j])
            for j in (singleton if restricted else labels)
        )

    @lru_cache(None)
    def fixed(weights, schedule):
        if not schedule or not any(weights):
            return max(weights)
        return sum(fixed(update(weights, p), schedule[1:]) for p in actions[schedule[0]])

    full = fixed(initial, (0,)*n)
    static, order = max((fixed(initial, s), s) for s in combinations_with_replacement(labels, n))
    free = adaptive(initial, n, False)
    simple = adaptive(initial, n, True)
    assert full >= free >= static and free >= simple
    # Direct enumeration in a second order, without recursion.
    if n <= 4:
        for plan in (order, (0,)*n):
            raw = sum(
                max(prod(p[i] for p in row) for i in range(len(points)))
                for row in product(*(actions[j] for j in reversed(plan)))
            )
            assert raw == fixed(initial, plan)
    adaptive.cache_clear()
    fixed.cache_clear()
    return order, tuple(Q(v, base) for v in (full, free, simple, static))


def run():
    for k, args, sizes in [
        (2, ((3, 3), (4, 2), 12, 48), (1, 2, 3, 4, 6, 8)),
        (3, ((2, 2, 2), (4, 2, 1), 12, 32), (1, 2, 3, 4)),
    ]:
        for n in sizes:
            order, values = trial(*args, n)
            f, a, e, s = values
            print(k, n, order, *(str(v) for v in values),
                  "ratios", *(round(float(v/f), 6) for v in (a, e, s)))
            if n == 1:
                assert f == a == e == s
            if k == 3 and n == 2:
                assert a == s > e and order == (5, 5)
            if n == 4:
                assert f > a > e > s


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    run()
