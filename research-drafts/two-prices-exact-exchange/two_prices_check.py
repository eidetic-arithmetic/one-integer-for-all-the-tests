"""Independent checks for two-prices.tex, using the standard library."""
from collections import defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import exp, log
from random import Random

STAR = 4
SLOTS = range(3)
COLORS = range(4)
WORDS = tuple(product(range(5), repeat=3))
A = (15,)*3
PAIRS = tuple(v for v in range(16) if v.bit_count() == 2)
B = {p: (p+16,)*3 for p in PAIRS}
SEVEN = {A, *B.values()}
NINE = {A, B[3], B[12], *permutations((16, 3, 12))}


def legal(box):
    return all((a | b) < 16 or (a | b).bit_count() <= 3
               for a, b in permutations(box, 2))


def extensions(box):
    for j, v in enumerate(box):
        for u in range(5):
            if not v >> u & 1:
                yield box[:j]+(v+(1 << u),)+box[j+1:]


def contains(box, word):
    return all(v >> u & 1 for v, u in zip(box, word))


def cover_cost(boxes):
    assert all(legal(v) for v in boxes)
    assert all(any(contains(v, word) for v in boxes) for word in WORDS)
    return len(boxes), max(sum(v[j] >> u & 1 for v in boxes)
                           for j in SLOTS for u in range(5))


def packing(v):
    for word in permutations(range(5), 3):
        if STAR in word:
            share = v if word[0] == STAR else (1-v)/2
            yield word, B[sum(1 << i for i in word if i != STAR)], share/2
        else:
            yield word, A, Fraction(1, 24)


def enumerate_boxes():
    options = {b for b in product(range(1, 32), repeat=3) if legal(b)}
    maximal = {b for b in options if not options.intersection(extensions(b))}
    assert SEVEN | NINE <= maximal
    assert len(maximal) == 7+18+72+24
    assert cover_cost(SEVEN) == (7, 6) and cover_cost(NINE) == (9, 4)
    for b in maximal:
        if b[0] >> STAR:
            assert (b[1] & 15).bit_count() * (b[2] & 15).bit_count() <= 4
    # The necessary bounds are affine in v. Check the closed endpoints.
    for v in [Fraction(1, 3), Fraction(1, 2)]:
        law = list(packing(v))
        assert sum(w for x, y, w in law) == 7
        for b in maximal:
            labels = [(y, w) for x, y, w in law if contains(b, x)]
            mass = sum(w for _, w in labels)
            if b in SEVEN:
                assert mass == 1 and all(y == b for y, _ in labels)
            else:
                assert mass <= 2*v and len(set(y for y, _ in labels)) <= 4
    print(len(options), "legal boxes,", len(maximal), "maximal. Covers (7,6) and (9,4).")
    return maximal


def entropy(law):
    return -sum(p*log(p) for p in law.values() if p > 0)


def local_costs(table):
    """Information conditioned on each slot and on the empty reading."""
    out = []
    for slot in [None, *SLOTS]:
        joint, side, channel, rows = (defaultdict(float) for _ in range(4))
        for (x, b), w in table.items():
            u = x[slot] if slot is not None else None
            joint[u, b] += w
            side[u] += w
            channel[x, b] += w
            rows[x] += w
        out.append(entropy(joint)-entropy(side)-entropy(channel)+entropy(rows))
    return out


def test_channel(law):
    f = [sum(p for x, p in law.items() if x[i] == STAR and len(set(x)) == 3)
         for i in SLOTS]
    j = f.index(max(f))
    switch = max(0., 1-3/7/f[j]) if f[j] else 0.
    table = defaultdict(float)
    for x, p in law.items():
        r = switch if x[j] == STAR and len(set(x)) == 3 else 0.
        old = [b for b in SEVEN if contains(b, x)] if STAR in x else [A]
        for b in old:
            table[x, b] += p*(1-r)/len(old)
        if r:
            new = [v for v in permutations((16, 3, 12)) if contains(v, x)]
            new += [v for v in permutations((16, 5, 10)) if contains(v, x)]
            new += [v for v in permutations((16, 6, 9)) if contains(v, x)]
            assert len(new) == 2
            for b in new:
                table[x, b] += p*r/2
    assert abs(sum(table.values())-1) < 1e-10
    total, *slots = local_costs(table)
    assert total <= log(7)+1e-10
    assert max(slots) <= log(4)+3/7*log(1.5)+1e-10
    return total, slots


def test_prices():
    for v in (Fraction(1, 3), Fraction(1, 2)):
        law = {x: float(w/7) for x, _, w in packing(v)}
        total, costs = test_channel(law)
        assert abs(total-log(7)) < 1e-12
        if v == Fraction(1, 2):
            assert abs(costs[0]-(log(4)+3/7*log(1.5))) < 1e-12
            print("Optimal load base at size rate log 7", exp(costs[0]))
        else:
            other = 7*exp((costs[0]-log(4))*log(1.5)/log(4))
            assert other > 7.23
            print("Lower bound on size base at load rate log 4", other)
    rng = Random(20261224)
    for x in WORDS:
        test_channel({x: 1.})
    for run in range(512):
        j = run % 3
        target = rng.random()
        hot = {x: rng.expovariate(1.)**3 for x in WORDS if x[j] == STAR and len(set(x)) == 3}
        cold = {x: rng.expovariate(1.)**3 for x in WORDS if x not in hot}
        a, b = sum(hot.values()), sum(cold.values())
        test_channel({x: (target*hot[x]/a if x in hot else (1-target)*cold[x]/b)
                      for x in WORDS})
    print("125 point laws, 512 asymmetric mixtures and both limiting packings checked.")


if __name__ == "__main__":
    enumerate_boxes()
    test_prices()
