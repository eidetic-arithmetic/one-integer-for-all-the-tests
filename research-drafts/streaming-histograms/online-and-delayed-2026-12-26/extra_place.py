"""Availability, densities and packing at the polynomial thresholds."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb

from deletion import changed, count_empty, histograms, make_solver


def release_small(word, d, t, horizon, solver):
    """Run the d-letter optimum for horizon, stopping at an arbitrary prefix."""
    held = tuple(word[:t].count(i) for i in range(d))
    if len(word) <= t:
        return (), held
    family = histograms(d, t)
    released = []
    for j in range(t, len(word)):
        _, rule = solver(family, horizon - j)
        step = changed(held, word[j], 1)
        mark = rule[step]
        released.append(mark)
        held = changed(step, mark, -1)
        family = tuple(sorted({changed(y, mark, -1) for y, a in rule.items() if a == mark}))
        assert held in family
    return tuple(released), held


def move_first(word, d, length):
    out = []
    for start in range(0, len(word), length):
        block = list(word[start:start + length])
        pos = next((i for i, mark in enumerate(block) if mark >= d), None)
        if pos is not None:
            block.append(block.pop(pos))
        assert all(a < d for a in block) or block[-1] >= d
        out.extend(block)
    return tuple(out)


def check_play(d, extra, t, n, length):
    solver = make_solver(d)
    prefix = [{} for _ in range(n + 1)]
    total = d + extra
    count = 0
    for word in product(range(total), repeat=n):
        waiting = Counter()
        previously_released = ()
        intermediate = ()
        small_input = ()
        for j, mark in enumerate(word, 1):
            waiting[mark] += 1
            if mark < d:
                small_input += (mark,)
            released, held = release_small(small_input, d, t, n, solver)
            prefix[len(small_input)][small_input] = (released, held)
            if mark >= d:
                intermediate += (mark,)
            elif len(small_input) > t:
                intermediate += (released[-1],)
            ordered = move_first(intermediate, d, length)
            assert ordered[:len(previously_released)] == previously_released
            if j > t + 1:
                assert len(ordered) >= j - t
                out = ordered[j - t - 2]
                previously_released += (out,)
                assert waiting[out] > 0
                waiting[out] -= 1
            residual = Counter(ordered[len(previously_released):])
            residual.update(dict(enumerate(held)))
            assert waiting == residual
            assert sum(waiting.values()) == min(j, t + 1)
            count += 1

    optimum = count_empty(d, t, n, solver)
    for j in range(t, n + 1):
        endpoints = len(set(prefix[j].values()))
        future = count_empty(d, t, n - j, solver)
        assert endpoints * future <= comb(n - j + t, t) * optimum
    return count


def check_density(d, t):
    layer = histograms(d, t)
    expanded = histograms(d, t + 1)
    gap = Fraction(d, (t + 1) * (d + t))
    degree = (d + t) * (t + 1)
    profiles = 0
    for include in product((0, 1), repeat=len(layer)):
        family = {x for x, choice in zip(layer, include) if choice}
        sizes = [sum(y[i] for i in range(d) if y[i] and changed(y, i, -1) in family)
                 for y in expanded]
        p = Fraction(len(family), len(layer))
        gain = Fraction(sum(value > 0 for value in sizes), len(sizes)) - p
        conditional = Fraction(sum(s * (t + 1 - s) for s in sizes),
                               len(sizes) * (t + 1)**2)
        assert gain >= conditional >= gap * p * (1 - p)
        profiles += 1
    assert len(expanded) * (t + 1)**2 == len(layer) * degree
    return profiles


def check_separation():
    for i in range(1, 101):
        a = Fraction(i, 100)
        length = (200 + i - 1) // i
        p = 1 - a * a / 12
        z = (p * a)**length + (1 - p) * (p * a + 1 - p)**(length - 1)
        assert z <= (a - a**3 / 72)**length


if __name__ == "__main__":
    tests = sum(check_play(*args) for args in
                ((2, 1, 1, 7, 4), (2, 1, 2, 6, 3), (3, 2, 1, 5, 3)))
    print(f"One extra place: {tests} legal steps with endpoint reconstruction")
    total = sum(check_density(d, t) for d, t in ((3, 1), (3, 2), (3, 3), (4, 2), (5, 1)))
    print(f"Density and conditional variance: {total} families")
    check_separation()
    print("100 strict threshold inequalities")
