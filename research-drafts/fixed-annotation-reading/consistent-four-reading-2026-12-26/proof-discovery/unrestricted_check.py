"""Replay on symmetry representatives using the line recursion and adjacent swaps."""

import json
import sys
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[1]
        / "ops/repo-map-2026-12/reusable-mathematics/continuations"
    ),
)
from four_bounds import KEYS_0, KEYS_1, instances, restrict

from tripartite import SIGN_SCALE, UNIT, gram
from tripartite_check import graph_audit


def score(k, layers, costs, tables):
    pairs, triples = layers[2:]

    def edge(i, j):
        return int(pairs[tuple(sorted((i, j)))] != 1)

    def column(i, j, h):
        word = restrict(triples[tuple(sorted((i, j, h)))], (i, j, h))
        return (KEYS_0, KEYS_1)[edge(i, j)].index((edge(i, h), edge(j, h), word))

    def charge(*pages):
        code = sum(
            (pages[i] != pages[j] and edge(pages[i], pages[j])) << l
            for l, (i, j) in enumerate(combinations(range(4), 2))
        )
        return costs[code] * (SIGN_SCALE**2 // UNIT)

    err, tail, end = 0, 0, 0
    code = sum(edge(i, j) << l for l, (i, j) in enumerate(combinations(range(4), 2)))
    value = 24 * (k * UNIT + costs[code]) * (SIGN_SCALE**2 // UNIT)
    for i, j, h, l in permutations(range(4)):
        value += tables[edge(i, j)][column(i, j, h)][column(i, j, l)]
        a = column(i, j, h)
        err += tables[edge(i, j)][a][a] + 6 * charge(i, i, j, h)
        tail += 4 * charge(i, i, i, j) + 3 * charge(i, i, j, j)
        end += charge(i, i, i, i)
    return value, err, tail, end


def test(certificates):
    rows = list(instances(4, 4, 2))
    assert len(rows) == 2769 and len(certificates) == 3
    W = 24 * SIGN_SCALE**2
    vals = []
    for c in certificates:
        assert graph_audit(c) >= 0 and c["delta"][0] >= 0
        tables = [
            gram(table, len(keys), SIGN_SCALE).tolist()
            for table, keys in zip(c["pairs"], [KEYS_0, KEYS_1], strict=True)
        ]
        vals.append([score(k, layers, c["delta"], tables) for k, layers, _ in rows])
    peak = max(v[0] for v in vals[0])
    bound = Fraction(peak, W)
    assert bound == Fraction(640093341904448167, 60000000000000000)
    worst = [0, 0, 0]
    for assignments in zip(*vals, strict=True):
        for i, (a, u, v, w) in enumerate(assignments):
            r = 8 * (a - peak) + u
            if i < 2:
                r += (45, 10)[i] * (assignments[i + 1][0] - peak)
            assert w >= 0
            worst[i] = max(worst[i], 90 * r + max(0, 10 * v + w))
    slope = Fraction(max(worst), 90 * W)
    print(len(rows), bound, slope, float(slope))
    assert slope <= Fraction(2642, 1000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    test(json.loads(Path(__file__).with_name("unrestricted.json").read_text()))
