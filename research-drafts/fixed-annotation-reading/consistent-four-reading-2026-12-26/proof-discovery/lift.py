"""Average a consistent triple rule on a tripartite binary template.

Draw vertex colors independently, order by color with ties broken by page,
then draw a mark independently on each pair given its colors. A triple reads
only its own colors and three pair marks. The same sampled mark is shared
on all incident faces. See Pair-Colors.md for the four-reading application.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

from cube_check import maximum, triple_masks

PAIRS = tuple(combinations(range(4), 2))
FACES = tuple(combinations(range(4), 3))


def probabilities(dist):
    if (any(not isinstance(x, (int, Fraction)) or x < 0 for x in dist.values())
            or sum(dist.values()) != 1):
        raise ValueError("need nonnegative rational probabilities summing to one")
    return tuple((k, v) for k, v in dist.items() if v)


def scores(colors, marks, mask):
    """Distribution of the last score given the four ordered colors."""
    options = [probabilities(marks(colors[i] + colors[j])) for i, j in PAIRS]
    result = Counter()
    for draws in product(*options):
        bits = dict(zip(PAIRS, (d[0] for d in draws)))
        faces = []
        for face in FACES:
            key = "".join(colors[i] for i in face)
            decision = mask(key, tuple(bits[e] for e in combinations(face, 2)))
            if decision not in triple_masks(key):
                raise ValueError(f"illegal triple choice on {key}: {decision}")
            faces.append(decision)
        result[maximum(tuple(faces))] += prod(d[1] for d in draws)
    return result


def profile(colors, marks, mask):
    return {"".join(key): scores(key, marks, mask)
            for key in combinations_with_replacement(sorted(colors), 4)}


def average(table, proportions):
    probabilities(proportions)
    total = Fraction()
    for key, values in table.items():
        weight = len(set(permutations(key))) * prod(proportions[i] for i in key)
        total += weight * sum(score * p for score, p in probabilities(values))
    return total


def mark(pair):
    return {"B": Fraction(1, 2), "C": Fraction(1, 2)} if pair == "AA" else {"-": 1}


def choose(colors, labels):
    if colors == "AAA":
        return 1 if len(set(labels)) == 1 else 22
    if colors.startswith("AA"):
        return 22 if labels[0] == colors[2] else 105
    return {1: 1, 2: 105, 3: 60}[len(set(colors))]


def deficit(a):
    return (47*a**4 - 64*a**3 + 216*a*a - 112*a + 28) / 32


def improvement():
    """Signed cycle and clique moments. Translate the first vertex to zero."""
    # A label is six bits. The three products are bits 0, 2 and 4 of x & (x >> 1).
    labels = range(64)
    signs = [7 if (x & (x >> 1) & 21).bit_count() % 2 == 0 else -9 for x in labels]
    if sum(signs) != 0:
        raise ValueError("nonzero mean")
    cycle = clique = 0
    for x, y, z in product(labels, repeat=3):
        boundary = signs[x] * signs[x ^ y] * signs[y ^ z] * signs[z]
        cycle += boundary
        clique += boundary * signs[y] * signs[x ^ z]
    c = Fraction(cycle, 64**3 * 9**4)
    k = Fraction(clique, 64**3 * 9**6)
    if (c, k) != (Fraction(7, 729), Fraction(9982, 177147)):
        raise ValueError((c, k))
    return (5*k - 9*c) / 32


def controls():
    # Enumerate the two non-rainbow faces when the other two are fixed.
    desired = {"AABC": {(22, 105), (105, 22)}, "ABBC": {(105, 105)}, "ABCC": {(105, 105)}}
    for key, expected in desired.items():
        options = []
        for face in FACES:
            sub = "".join(key[i] for i in face)
            options.append((60,) if sub == "ABC" else triple_masks(sub))
        perfect = {tuple(m for m in masks if m != 60)
                   for masks in product(*options) if maximum(masks) == 11}
        if perfect != expected:
            raise ValueError((key, perfect))
    counts = Counter()
    for marks in product("BC", repeat=6):
        edges = dict(zip(PAIRS, marks))
        faces = tuple(choose("AAA", tuple(edges[e] for e in combinations(t, 2))) for t in FACES)
        z = faces.count(1)
        counts[z] += 1
        if maximum(faces) != {0: 7, 1: 8, 2: 7, 4: 4}[z]:
            raise ValueError((marks, faces))
    if counts != {0: 18, 1: 32, 2: 12, 4: 2}:
        raise ValueError(counts)


def verify():
    controls()
    table = profile("ABC", mark, choose)
    expected = {
        "AAAA": {4: 2, 7: 30, 8: 32},
        "AAAB": {8: 1, 10: 6, 11: 1},
        "AAAC": {8: 1, 10: 6, 11: 1},
        "AABB": {10: 1, 11: 1},
        "AACC": {10: 1, 11: 1},
        "BBBB": {4: 1},
        "CCCC": {4: 1},
    }
    for key, values in table.items():
        counts = expected.get(key, {11: 1})
        if values != {k: Fraction(v, sum(counts.values())) for k, v in counts.items()}:
            raise ValueError((key, values))
    # Equality of two quartics follows by interpolation at five distinct points.
    for i in range(5):
        a = Fraction(i, 4)
        b = (1 - a) / 2
        if average(table, {"A": a, "B": b, "C": b}) != 11 - deficit(a):
            raise ValueError("mean score differs from polynomial")
    a = Fraction(285334, 10**6)
    score = 11 - deficit(a)
    if score <= Fraction(10610840064, 10**9):
        raise ValueError(score)
    a = Fraction(14269, 50000)
    stronger = 11 - deficit(a) + a**4 * improvement()
    if stronger <= Fraction(10610880537, 10**9):
        raise ValueError(stronger)
    return score, stronger


if __name__ == "__main__":
    for kind, score in zip(("Independent", "Correlated"), verify()):
        print(kind, "lower bound", score, "≈", float(score))
