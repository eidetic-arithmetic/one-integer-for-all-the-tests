"""Identity guessing when one fixed population can produce one rare mark.

There is a silent population and d-1 further populations with distinct
rare marks. Under each of the latter, its own mark occurs with probability
r and the silent mark otherwise. The prior is uniform. Enumerate all
feedback questions with K labels and no private memory. Small cases only.
"""

from fractions import Fraction
from functools import cache
from itertools import product
from math import comb


@cache
def questions(m, labels):
    """Map m possible rare identities to labels, keeping 0 for silence.

    Only the order of first appearance of positive labels is normalized.
    The zero label may also be given to any number of rare marks.
    """
    return tuple(s for s in product(range(labels), repeat=m)
                 if all(b <= max(s[:i], default=0)+1 for i, b in enumerate(s)))


def value(d, labels, n, rate):
    """Best probability of a correct guess, with arbitrary public history."""
    if not (d >= 2 and labels >= 2 and n >= 1 and 0 < rate < 1):
        raise ValueError("need d,K >= 2, n >= 1 and 0 < rate < 1")
    r = Fraction(rate)
    q = 1-r

    def future(t, silent, w):
        if not w:
            return int(silent)
        # After a signal the silent hypothesis has disappeared.
        # Divide out the maximal live weight by homogeneity.
        scale = 1 if silent else max(w)
        return scale*opt(t, silent, tuple(sorted(x/scale for x in w)))

    @cache
    def opt(t, silent, w):
        if not t:
            return 1 if silent else max(w)
        if not silent and len(w) == 1:
            return w[0]
        best = 0
        for s in questions(len(w), labels):
            left = tuple(x*q if i else x for x, i in zip(w, s))
            score = future(t-1, silent, left)
            for b in range(1, max(s)+1):
                group = tuple(x for x, i in zip(w, s) if i == b)
                score += r*future(t-1, False, group)
            best = max(best, score)
        return best

    result = opt(n, True, (Fraction(1),)*(d-1))/d
    opt.cache_clear()
    return result


def count_bound(d, labels, n, rate):
    """Reveal an independent schedule of hit positions even under silence."""
    r = Fraction(rate)
    return sum(comb(n, j)*r**j*(1-r)**(n-j)*min(labels**j, d)
               for j in range(n+1))/d


def direct_two(d, labels, rate):
    """No Bellman recursion. Enumerate the two answer maps on each path."""
    r = Fraction(rate)
    q = 1-r
    maps = list(product(range(labels), repeat=d-1))

    def mass(report, question, i):
        if i == 0:
            return int(report == 0)
        return q*int(report == 0)+r*int(report == question[i-1])

    best = 0
    for s in maps:
        score = 0
        for b in range(labels):
            first = tuple(mass(b, s, i) for i in range(d))
            score += max(sum(max(first[i]*mass(a, z, i) for i in range(d))
                             for a in range(labels)) for z in maps)
        best = max(best, score)
    return best/d


def check():
    for k, bound in [(2, 5), (3, 4)]:
        for d in range(2, bound+1):
            for r in (Fraction(1, 2), Fraction(2, 5)):
                assert direct_two(d, k, r) == value(d, k, 2, r)
    print("direct checks", 14)
    checked = 0
    for k in (2, 3):
        for d in range(k+1, 2+k*(k-1)):
            for n in range(2, 6):
                r = Fraction(1, n)
                full = 1-Fraction(d-1, d)*(1-r)**n
                formula = full-Fraction(d-k, d)*n*r*(1-r)**(n-1)
                assert value(d, k, n, r) == count_bound(d, k, n, r) == formula
                checked += 1
    print("sharp cases", checked)
    # Four populations, two labels. See the first failure of the bound.
    for n in range(2, 9):
        r = Fraction(1, n)
        got = value(4, 2, n, r)
        bound = count_bound(4, 2, n, r)
        assert (got == bound if n == 2 else got < bound)
        print("n, actual, count, gap", n, got, bound, bound-got)
    assert value(4, 2, 3, Fraction(1, 3)) == Fraction(58, 108)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check()
