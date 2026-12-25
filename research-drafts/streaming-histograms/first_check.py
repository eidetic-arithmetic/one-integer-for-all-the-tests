"""Checks for the first-hit rule, its obstruction horizon and limiting classes."""

from collections import defaultdict
from functools import cache
from itertools import combinations, product

from horizon import tests
from systems import FirstHit, simplex, solve


def direct(increments, labels, states, rare, depth):
    """Split actual sums and actual persistent tokens with no reserve rule."""
    tokens = frozenset(range(rare))

    @cache
    def possible(positions, t):
        if not t:
            return True
        after = set(positions & tokens)
        for p in positions-tokens:
            after.update(tokens)
            after.update(tuple(a+b for a, b in zip(p, step)) for step in increments)
        return split(frozenset(after), t-1, labels)

    @cache
    def split(points, t, left):
        if len(points) > left*states:
            return False
        if not points or not t:
            return True
        if left == 1:
            return possible(points, t)
        x = next(iter(points))
        lo = max(0, len(points)-(left-1)*states-1)
        for r in range(lo, min(states, len(points))):
            for choice in combinations(points-{x}, r):
                part = frozenset(choice) | {x}
                if possible(part, t) and split(points-part, t, left-1):
                    return True
        return False

    ans = possible(frozenset({(0,)*len(increments[0])}), depth)
    possible.cache_clear()
    split.cache_clear()
    return ans


def play(code, word):
    current, private = code.start(), 0
    bits = []
    for mark in word:
        label, private = code.send(current, private, mark)
        bits.append(label)
        current = code.update(current, label)
    view = code.start()
    for b in bits:
        view = code.update(view, b)
    total = code.total(view, private)
    first = next((x for x in word if isinstance(x, int)), None)
    target = first if first is not None else tuple(map(sum, zip(*word)))
    assert total == target
    return tuple(bits), private


# Polynomials in u = n^(-1/6), coefficient of degree zero first.
# Probabilities are squares of these amplitudes, normalized at each v.
def amplitudes(v):
    return ((1,), (1, 0, 0, v), (0, 1, 0, v), (0, 2, 0, 2*v),
            (0, 0, 1, v), (0, 0, 0, v), (0, 0, 0, 2*v),
            (0, 0, 1, 0, v), (0, 0, 0, 1+v))


def multiply(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return tuple(c)


def order(a):
    return next((i for i, x in enumerate(a) if x), 10**6)


def profile(word):
    out = []
    for v in range(3):
        a = (1,)
        for i in word:
            a = multiply(a, amplitudes(v)[i])
        out.append(a)
    return tuple(out)


@cache
def harmless(a, b):
    """Does merging the two words lose o(1/n) in every pairwise affinity?"""
    for v, w in combinations(range(3), 2):
        left = multiply(a[v], b[w])
        right = multiply(a[w], b[v])
        det = tuple(x-y for x, y in zip(left, right))
        degree = order(det)
        if degree == 10**6:
            continue
        denom = min(order(a[v]), order(b[v]))+min(order(a[w]), order(b[w]))
        if 2*degree-denom <= 6:
            return False
    return True


def polynomial_check():
    steps = simplex(2)
    marks = (*steps, 0, 0, 1, 2, 2, steps[0], 3)
    # Mark 7 is inactive. 2 and 3 share a class, as do 5 and 6.
    code = FirstHit(solve(steps, 2, 3, reserve=4))
    assert solve(steps, 2, 3, reserve=5).obstruction == 1
    words = pairs = forced = 0
    for length in range(1, 4):
        cells = defaultdict(list)
        important = []
        for word in product(range(len(marks)), repeat=length):
            data = tuple(marks[j] for j in word)
            out = play(code, data)
            coeff = profile(word)
            cells[out].append(coeff)
            words += 1
            if 7 not in word and sum(j >= 2 for j in word) <= 1:
                key = next((x for x in data if isinstance(x, int)), (word.count(0),))
                important.append((coeff, key))
        for cell in cells.values():
            for a, b in combinations(cell, 2):
                assert harmless(a, b)
                pairs += 1
        for (a, s), (b, t) in combinations(important, 2):
            assert harmless(a, b) == (s == t)
            forced += int(s != t)
    print("polynomial words, within-cell pairs, mandatory separations", words, pairs, forced)


def run():
    checked = 0
    for d, k, s, count, t in [
            (3, 2, 1, 6, 1), (3, 2, 2, 7, 2), (3, 2, 3, 9, 4),
            (3, 2, 4, 6, 1), (4, 2, 2, 16, 2), (4, 2, 3, 21, 4),
            (4, 3, 3, 10, 1), (4, 2, 4, 42, 5)]:
        report = tests(d, k, s)
        assert len(report) == count and max((z or 1) for _, _, z in report) == t
        print("letters, labels, states, tests, horizon", d, k, s, count, t, flush=True)
        for a, h, end in report:
            for t0 in range(1, 1+min(t, end or 3)):
                assert direct(a, k, s, h, t0) == (not end or t0 < end)
                checked += 1
    print("direct games", checked)
    for s, h, expected in [(4, 1, 5), (4, 2, 4), (5, 2, None), (5, 3, 5)]:
        r = solve(simplex(3), 2, s, reserve=h)
        assert r.obstruction == expected
        print("three ordinary, states, rare classes, first loss", s, h, r.obstruction)
        if expected is None:
            code = FirstHit(r)
            runs = 0
            for word in product((*r.steps, *range(h)), repeat=6):
                play(code, word)
                runs += 1
            print("mixed runs of length six", runs)
    polynomial_check()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    run()
