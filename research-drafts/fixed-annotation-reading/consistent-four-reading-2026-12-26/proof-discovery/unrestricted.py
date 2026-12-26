"""Integer upper bound for four readings without any pair graph hypothesis.

Treat all 15,201 labelled input assignments. Generate the ordered keys
from the covers, and combine the three witnesses as a polynomial in n-11.
"""

import json
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path

from cube_check import maximum, minimal_covers
from tripartite import SIGN_SCALE, UNIT, gram, graph_test

S = SIGN_SCALE**2
DEN = 24 * S
P = tuple(permutations(range(4)))
E = tuple(combinations(range(4), 2))
F = tuple(combinations(range(4), 3))
BOUND = Fraction(640093341904448167, 60000000000000000)
EXTRA = Fraction(2642, 1000)


@cache
def palette(a, b, c):
    return tuple(sorted(minimal_covers(tuple(6 if i else 1 for i in (a, b, c)))))


def ordered_grams(certificate):
    values = {}
    for a, rows in enumerate(certificate["pairs"]):
        keys = [
            (b, c, t) for b, c in product(range(2), repeat=2) for t in palette(a, b, c)
        ]
        matrix = gram(rows, len(keys), SIGN_SCALE).tolist()
        for i, z in enumerate(keys):
            for j, w in enumerate(keys):
                values[a, z, w] = matrix[i][j]
    return values


@cache
def move(t, order):
    result = 0
    for word in product(range(2), repeat=3):
        if t & (1 << (word[0] + 2 * word[1] + 4 * word[2])):
            result |= 1 << sum(word[x] << i for i, x in enumerate(order))
    return result


def patterns(bits, delta):
    """Return all four repetition corrections multiplied by DEN."""

    def price(p):
        code = sum(bits[p[i], p[j]] << k for k, (i, j) in enumerate(E))
        return delta[code] * (S // UNIT)

    a = 24 * price((0, 1, 2, 3))
    u = 6 * sum(price((i, i, j, h)) for i, j, h, l in P)
    v = sum(4 * price((i, i, i, j)) + 3 * price((i, i, j, j)) for i, j, h, l in P)
    w = 24 * price((0, 0, 0, 0))
    assert w >= 0
    return a, u, max(0, 10 * v + w)


def products(bits, masks):
    columns = {}
    for t, mask in zip(F, masks):
        for i, j, h in permutations(t):
            ordered = move(mask, (t.index(i), t.index(j), t.index(h)))
            columns[i, j, h] = (bits[i, h], bits[j, h], ordered)
    return [(bits[i, j], columns[i, j, h], columns[i, j, l]) for i, j, h, l in P]


def coefficients(k, terms, mats, fees):
    peak = int(BOUND * DEN)
    slope = int(EXTRA * DEN)
    assert peak == BOUND * DEN and slope == EXTRA * DEN
    # Coefficients in descending powers of n-11.
    out = [0] * 4
    for i, weight in enumerate((1, 45, 450)):
        M = mats[i]
        a, u, tail = fees[i]
        gap = peak - k * DEN - a - sum(M[key] for key in terms)
        diagonal = sum(M[a, x, x] for a, x, y in terms)
        out[i] += 90 * gap * weight
        out[i + 1] += (90 * (8 * gap + slope - diagonal - u) - tail) * weight
    return out


def test(certificates):
    assert S % UNIT == 0 and len(certificates) == 3
    assert BOUND + EXTRA / 7 >= 11
    margins = list(map(graph_test, certificates))
    assert min(margins) >= 0
    print("Graph margins", margins)
    mats = list(map(ordered_grams, certificates))
    count = 0
    least = [10**60] * 4
    for edges in product((0, 1), repeat=6):
        bits = {(i, i): 0 for i in range(4)}
        for (i, j), bit in zip(E, edges):
            bits[i, j] = bits[j, i] = bit
        fees = [patterns(bits, c["delta"]) for c in certificates]
        options = [palette(*(bits[e] for e in combinations(t, 2))) for t in F]
        for masks in product(*options):
            k = maximum(masks)
            assert 4 <= k <= 11
            a = coefficients(k, products(bits, masks), mats, fees)
            least = list(map(min, least, a))
            count += 1
    print("All assignments", count, "coefficient minima", least)
    assert count == 15201 and min(least) >= 0
    print("Upper bound", BOUND, "+", EXTRA, "/(n-3)")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    test(json.loads(Path(__file__).with_suffix(".json").read_text()))
