"""Finite checks of exposure, stable-letter consistency and strict sliding."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb
from random import Random

from deletion import changed, count_empty, histograms, make_solver


def candidates(F, d, n):
    result = defaultdict(set)
    for origin in F:
        for subset in combinations(range(d), n):
            J = frozenset(subset)
            target = tuple(x + (i in J) for i, x in enumerate(origin))
            result[target].add(J)
    return result


def witnesses(J, others, d, t):
    for j in range(t + 1):
        for labels in combinations(set(range(d)) - J, j):
            H = frozenset(labels)
            if all(H & K for K in others if J != K):
                return H
    return None


def check_peeling():
    checked = 0
    rng = Random(20261226)
    for d, n, t in ((4, 2, 1), (5, 2, 1), (5, 3, 2), (6, 3, 2)):
        universe = histograms(d, 3)
        for _ in range(30):
            R = set(rng.sample(universe, rng.randrange(3, min(18, len(universe)) + 1)))
            survivors = defaultdict(list)
            while R:
                fiber = candidates(R, d, n)
                def classify(origin):
                    good = []
                    for subset in combinations(range(d), n):
                        J = frozenset(subset)
                        target = tuple(x + (i in J) for i, x in enumerate(origin))
                        H = witnesses(J, fiber[target], d, t)
                        if H is not None:
                            good.append((target, J, H))
                    return good
                tested = [(classify(origin), origin) for origin in R]
                good, origin = max(tested, key=lambda item: len(item[0]))
                for y, J, H in good:
                    assert not J & H
                    survivors[y].append((J, H))
                R.remove(origin)
            for rows in survivors.values():
                assert len(rows) <= comb(n + t, t)
                for i, (_, H) in enumerate(rows):
                    assert all(H & J for J, _ in rows[i + 1:])
            checked += 1
    print(f"Exposure peeling and skew set-pair cap verified on {checked} sparse families.")


def stable_sets(family, threshold):
    degrees = Counter(frozenset(core) for X in family
                      for k in range(len(X) + 1) for core in combinations(X, k))
    result = {}
    for X in family:
        replaceable = set()
        for b in range(1, len(X) + 1):
            for block in combinations(X, b):
                if degrees[X.difference(block)] >= threshold**b:
                    replaceable.update(block)
        result[X] = X - replaceable
    return result


def check_consistency():
    """Construct an online deletion rule from finite sender-prefix families."""
    d, n, t = 7, 4, 1
    checked = good_total = 0
    for seed in range(16):
        # The sender labels are arbitrary but deterministic in updated histogram
        # and public past. Four labels are enough to generate varied sparse families.
        rng = Random(seed)
        rules = {}
        families = defaultdict(set)
        words = []
        for word in product(range(d), repeat=n):
            if len(set(word)) != n:
                continue
            u, held = (), frozenset()
            records = []
            for mark in word:
                held |= {mark}
                key = (u, held)
                if key not in rules:
                    rules[key] = rng.randrange(7)
                u += (rules[key],)
                records.append((u, held))
                families[u].add(held)
            words.append(records)
        stable = {u: stable_sets(family, Fraction(7, 4)) for u, family in families.items()}
        endpoints = {}
        for records in words:
            ultimate, all_marks = records[-1]
            good = True
            output = ()
            for j, (prefix, X) in enumerate(records, 1):
                core = stable[prefix][X]
                good &= len(core) >= j - t and all(core <= core_other
                        for Z, core_other in stable[prefix].items() if Z <= all_marks)
                if j > t:
                    available = X.difference(output)
                    preferred = core & available
                    if good:
                        assert preferred
                    output += (min(preferred or available),)
            checked += 1
            if good:
                good_total += 1
                endpoint = ultimate, all_marks
                deletion = output, all_marks.difference(output)
                assert endpoints.setdefault(endpoint, deletion) == deletion
        # Good words from different orders really do have some common sender endpoints.
        assert any(len(family) > 1 for family in families.values())
    assert good_total > 0
    print(f"Online stability/endpoint construction checked on {checked} words ({good_total} good).")


def weak_compositions(bound, size):
    if size == 0:
        yield ()
        return
    for first in range(bound + 1):
        for tail in weak_compositions(bound - first, size - 1):
            yield (first,) + tail


def check_sliding():
    total = 0
    for t, d in ((2, 4), (2, 8), (2, 16), (3, 6), (3, 10), (4, 6)):
        h = d // 2
        for incoming in combinations_with_replacement(range(1, d + 1), t + 1):
            B = [j for j in incoming if j > h]
            use_B = len(B) >= 2
            first = B[0] if use_B else incoming[0]
            rank = first - h if use_B else first
            i = rank - 1
            order = (list(range(first, d + 1)) + list(range(1, h + 1)) + list(range(h + 1, first))
                     if use_B else
                     list(range(first, h + 1)) + list(range(h + 1, d + 1)) + list(range(1, first)))
            remaining = list(incoming)
            remaining.remove(first)
            reindexed = sorted(order.index(x) + 1 for x in remaining)
            p = 1 if use_B else t - 1
            assert all(x <= h - i if j <= p else x <= d - i
                       for j, x in enumerate(reindexed, 1))
            total += 1

        points = tuple(weak_compositions(d - 1, t))
        neighbors = {z: [z[1:] + (i,) for i in range(d - sum(z))] for z in points}
        def act(vector):
            return {z: sum(vector[y] for y in neighbors[z]) for z in points}

        end_weights = dict.fromkeys(points, 1)
        for _ in range(8):
            end_weights = act(end_weights)
        propagated = end_weights
        for _ in range(t):
            propagated = act(propagated)
        ordinary = sum(propagated[(0,) * (t - 1) + (i,)] for i in range(d))
        colored = 0
        for p in (0, t - 2):
            for i in range(h):
                state = tuple(h if j == p else i if j == t - 1 else 0 for j in range(t))
                colored += propagated[state]
        def credit(r, u):
            return min(r, max(0, h - u))
        signed = sum(end_weights[y] * (credit(d - sum(y), y[-1]) - credit(d - sum(y), y[0]))
                     for y in points)
        assert ordinary - colored == signed > 0
        assert all(end_weights[y] >= end_weights[(y[-1], *y[1:-1], y[0])]
                   for y in points if y[0] > y[-1])
    print(f"The color rule checked on {total} cap updates, with exact positive signed savings.")


def check_t1():
    for d in (2, 3, 4, 5):
        vector = [1] * d
        def apply(values):
            return [sum(values[-i:]) for i in range(1, d + 1)]
        for _ in range(30):
            vector = apply(vector)
        ratios = [Fraction(a, b) for a, b in zip(apply(vector), vector)]
        lo, hi = min(ratios), max(ratios)
        solver = make_solver(d)
        for n in range(1, 5):
            f = count_empty(d, 1, n, solver)
            assert hi**n <= f <= d * lo**(n - 1)
    print("Exact t=1 endpoint counts lie between the corresponding Perron bounds.")


if __name__ == "__main__":
    check_peeling()
    check_consistency()
    check_sliding()
    check_t1()
