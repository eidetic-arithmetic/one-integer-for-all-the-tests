"""Finite checks for few-symbols.tex. Only the standard library is used."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial
from random import Random


DIRECTIONS = (
    (0, 0, 0, 1), (0, 0, 1, 0), (0, 1, 0, 0), (1, 0, 0, 0),
    (1, 1, 0, 2), (1, 1, 1, 1), (1, 2, 1, 2), (1, 2, 2, 1),
)
BITS = ("011100100100011011100100011"
        "100011101011110101011101010"
        "101010010101101010010010101")


def verify(q, states, directions, shift, color):
    histogram = {}
    for x in states:
        count = 0
        for a in directions:
            values = [color(shift(x, a, t)) for t in range(q)]
            assert values[0] == color(x) and set(values) == {0, 1}
            count += values.count(values[0]) == 1
        assert count
        histogram[count] = histogram.get(count, 0)+1
    print(q, "symbols, minority direction counts", histogram)


def ternary():
    v = list(product(range(3), repeat=4))
    colors = dict(zip(v, map(int, BITS), strict=True))

    def add(x, a, t):
        return tuple((u+t*w) % 3 for u, w in zip(x, a))

    verify(3, v, DIRECTIONS, add, colors.__getitem__)


def quaternary():
    def color(x):
        z = 0
        r = 0
        for i, v in enumerate(x):
            z ^= v
            r ^= (i not in (0, v) and v != 0)
        return (z == 0) ^ r

    def add(x, a, t):
        return x[:a]+(x[a]^t,)+x[a+1:]

    verify(4, product(range(4), repeat=4), range(4), add, color)


def lift(q):
    """Check all possible parities of the symbol counts, not entire giant words.

    Recompute each line by changing the contribution of its interactions with
    every other letter. The eight small lines are checked separately above.
    """
    groups = [0]*q if q % 2 == 0 else [0]*(q-2)+[1, 2]
    colors = set(groups)

    def local(u, v):
        return int(u != v and groups[u] == groups[v])

    def parity(a):
        return tuple(sum(x for g, x in zip(groups, a) if g == k) % 2
                     for k in sorted(colors))

    vectors = list(product((0, 1), repeat=q))
    masks = [b for b in vectors if not any(parity(b)) and (q % 2 or not b[0])]
    assert len(masks) == 2**(q-3 if q % 2 else q-2)
    lines = 0
    for counts in vectors:
        if sum(counts) % 2:
            continue
        raw = tuple(sum(counts[v]*local(u, v) for v in range(q)) % 2 for u in range(q))
        chosen = raw if q % 2 or not raw[0] else tuple(1-a for a in raw)
        assert chosen in masks
        for old in range(q):
            previous = list(counts)
            previous[old] ^= 1
            scores = [sum(previous[v]*local(u, v) for v in range(q)) % 2 for u in range(q)]
            for b in masks:
                values = [x ^ y for x, y in zip(scores, b)]
                assert parity(values) == ((0, 0, 0) if q % 2 else (1,))
                if b == chosen:
                    # On the selected ternary line either of the other two
                    # group values toggles the additive term.
                    out = [a ^ (groups[u] != groups[old]) for u, a in enumerate(values)]
                    assert out.count(out[old]) == 1
                lines += 1
    print(q, "symbols,", lines, "line profiles")


def chains():
    """Compare the second-moment formula to every relative order through nine."""
    for q in (2, 3, 4, 7):
        r = [None, F(1)]
        for n in range(2, 10):
            r.append(1+(q-1)*sum(r[n-j]/comb(n, j) for j in range(1, n)))
            exact = 0
            for order in permutations(range(n)):
                high = -1
                count = 0
                for j in range(n-1):
                    high = max(high, order[j])
                    count += high == j
                exact += q**count
            assert r[n] == F(exact, factorial(n))
    print("Second moments agree for four alphabets and all lengths through nine.")


def templates():
    """Follow every private extension back to the empty set in tiny instances.

    Use the two actual binary exclusion rules at reduced block multiplicity.
    Compute the reachable sets independently by trying every page order.
    """
    rng = Random(31043)
    for n in (6, 7, 8):
        covers = {(): {()}}
        for r in range(1, n+1):
            for s in combinations(range(n), r):
                lines = []
                for i in range(r):
                    for u in covers[s[:i]+s[i+1:]]:
                        lines.append({u[:i]+(bit,)+u[i:] for bit in (0, 1)})
                bias = rng.randrange(2 if r < n-1 else 4)
                markers = [rng.randrange(2) for _ in s]
                labels = [1+i % 3 for i in range(r)]
                cover = set()
                for w in product((0, 1), repeat=r):
                    if r < n-1:
                        if sum(w) % 2 == bias and any(w in line for line in lines):
                            cover.add(w)
                        continue
                    z = bias
                    for a, b, h in zip(w, markers, labels):
                        if a == b:
                            z ^= h
                    if z:
                        cover.add(w)
                if r == n:
                    for w in product((0, 1), repeat=n):
                        outside = sum((w[:i]+(1-w[i],)+w[i+1:]) not in cover
                                      for i in range(n))
                        assert outside >= 2 if w in cover else outside == 0
                assert all(line & cover for line in lines)
                protected = {w for line in lines if len(line & cover) == 1
                             for w in line & cover}
                for w in sorted(cover - protected):
                    if all(line & (cover - {w}) for line in lines if w in line):
                        cover.remove(w)
                assert protected <= cover
                assert cover == {w for line in lines if len(line & cover) == 1
                                 for w in line & cover}
                covers[s] = cover
        reached = set()
        for order in permutations(range(n)):
            chosen = {}
            for i in order:
                chosen[i] = None
                pages = sorted(chosen)
                possible = [w for w in covers[tuple(pages)]
                            if all(j == i or chosen[j] == a for j, a in zip(pages, w))]
                assert possible
                if len(possible) > 1:
                    break
                chosen[i] = possible[0][pages.index(i)]
            else:
                reached.add(tuple(chosen[i] for i in range(n)))
        assert reached == covers[tuple(range(n))]
        print(n, "binary pages,", len(reached), "top words reached by private paths")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    ternary()
    quaternary()
    for q in range(4, 10):
        lift(q)
    chains()
    templates()
