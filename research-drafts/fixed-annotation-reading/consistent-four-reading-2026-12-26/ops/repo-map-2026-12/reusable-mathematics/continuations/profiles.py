"""Enumerate the finite bound in Theorem 2.1 of fixed-pages.tex.

Use tiny instances. Even the number of minimal covers can grow very fast.
A word on S is an integer with digit i (base q) for each i in S, padded
by zeros. A family is a bit set of words. Every line is such a family.
"""
import argparse
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, perm

from fixed import solve


def bits(b):
    while b:
        low = b & -b
        yield low.bit_length()-1
        b ^= low


@lru_cache(maxsize=16384)
def covers(lines):
    """All inclusion-minimal sets hitting every line of this cube."""
    if not lines:
        return (0,)
    out = set()
    for j in bits(lines[0]):
        x = 1 << j
        residual = tuple(l for l in lines if not l & x)
        for c in covers(residual):
            # Old private lines avoid x. The new word still needs one.
            if any(l & x and not l & c for l in lines):
                out.add(c | x)
    return tuple(sorted(out))


def extensions(level, s, q):
    return tuple(sorted(sum(1 << (w+i*q**j) for i in range(q))
                        for j in s for w in bits(level[tuple(k for k in s if k != j)])))


def instances(m, d, q):
    """Yield (score, layers, maximizing covers) after singleton normalization."""
    def recurse(layers, k):
        sets = list(combinations(range(m), k))
        choices = [covers(extensions(layers[k-1], s, q)) for s in sets]
        if k == d:
            best = {s: max(opts, key=int.bit_count) for s, opts in zip(sets, choices)}
            yield sum(w.bit_count() for w in best.values()), layers, best
            return
        for words in product(*choices):
            level = dict(zip(sets, words))
            if k == 2 and q == 2 and m == d == 4:
                # Simultaneous relabeling of all four pages. 1 = {00}.
                pattern = [w != 1 for w in words]
                if any([level[tuple(sorted((p[i], p[j])))] != 1
                         for i, j in sets] < pattern for p in permutations(range(m))):
                    continue
            yield from recurse(layers + (level,), k+1)

    if not 2 <= d <= m or q < 1:
        raise ValueError("require 2 <= d <= m and q >= 1")
    yield from recurse(({(): 1}, {(i,): 1 for i in range(m)}), 2)


def extra_pages(m, d, q, layers, terminal):
    """Realize the lower construction with d-1 extra pages and prove each score."""
    tasks = []
    scores = set()
    for s in combinations(range(m+d-1), d):
        original = tuple(i for i in s if i < m)
        k = len(original)
        family = terminal[s] if k == d else layers[k][original]
        for w in bits(family):
            if k == d:
                scores.add(len(tasks))
            tasks.append(tuple((i, w//(q**i) % q) for i in s))
    pivotal = solve(m+d-1, d, q, tasks)
    assert pivotal is not None and scores <= pivotal
    return tasks, scores


def bound(m, d, q):
    score, layers, terminal = max(instances(m, d, q), key=lambda item: item[0])
    _, scores = extra_pages(m, d, q, layers, terminal)
    assert len(scores) == score
    upper = Fraction(score, comb(m, d))
    lower = upper * Fraction(perm(m, d), m**d)
    return score, lower, upper


def verify():
    for q in (1, 2, 3):
        for m in range(2, 5):
            assert bound(m, 2, q)[0] == (1 if q == 1 else 2)*comb(m, 2)
    for m in range(3, 7):
        score = bound(m, 3, 2)[0]
        print("Three binary readings", m, score)
        # Graph formula before charging for alternative answers.
        pairs = list(combinations(range(m), 2))
        largest = 0
        for mask in range(1 << len(pairs)):
            edges = {pairs[j] for j in bits(mask)}
            count = sum((3, 3, 5, 4)[len(edges.intersection(combinations(s, 2)))]
                        for s in combinations(range(m), 3))
            largest = max(largest, count)
        assert score == largest
    hist = {}
    for score, layers, final in instances(4, 4, 2):
        pair_graph = tuple(s for s, w in layers[2].items() if w != 1)
        hist[pair_graph] = max(hist.get(pair_graph, 0), score)
        for s, w in final.items():
            lines = extensions(layers[3], s, 2)
            assert all(w & line for line in lines)
            assert all(any(w & line == 1 << j for line in lines) for j in bits(w))
    assert len(hist) == 11
    print("Four binary readings by graph type (edges listed)")
    for g, score in sorted(hist.items(), key=lambda x: (len(x[0]), x[0])):
        print(''.join(str(i)+str(j)+" " for i, j in g) or "empty ", score)
    assert max(hist.values()) == 11
    assert bound(4, 4, 2)[0] == 11


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bound", type=int, nargs=3, metavar=("M", "D", "Q"))
    args = ap.parse_args()
    if args.bound:
        score, lo, hi = bound(*args.bound)
        print("L_m =", score, "limiting tasks per final set in", f"[{lo}, {hi}]")
    else:
        verify()
