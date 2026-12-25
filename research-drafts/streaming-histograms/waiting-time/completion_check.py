"""Exact checks for using the same decision at every comparison."""

from itertools import combinations, product
from random import Random

from completion import (add, first_cut, histograms, least_length,
                        likelihoods, question, sums, threshold)


def check_prior():
    cases = (
        (((1, 1, 1), (1, 2, 3), (1, 1, 7)), (2, 2, 2)),
        (((1, 1, 1), (1, 2, 4)), (3, 3, 3)),
        (((2, 3, 1), (4, 6, 2)), (1, 2, 2)),
        (((5, 3, 7, 15), (5, 3, 8, 14), (2, 1, 3, 1)), (2, 1, 2, 1)),
        (((1, 1, 1), (1, 2, 3)), (0, 2, 3)),
    )
    pairs = separated = 0
    for rows, box in cases:
        z = question(rows, box)
        assert sum(z.prior) == 1 and min(z.prior) > 0
        assert z.margin(box) > 0
        for k in range(sum(box)+1):
            words = [x for x in histograms(len(box), k)
                     if all(a <= b for a, b in zip(x, box))]
            for x, y in combinations(words, 2):
                pairs += 1
                u, v = (likelihoods(z.laws, w) for w in (x, y))
                same = all(a*v[0] == b*u[0] for a, b in zip(u, v))
                tail = z.suffix(x, y)
                assert same == (tail is None)
                if tail is not None:
                    separated += 1
                    assert len(tail) == len(box) and k+sum(tail) == sum(box)
                    # Compute the two unnormalized Bayes values directly.
                    a, b = (likelihoods(z.laws, add(w, tail)) for w in (x, y))

                    def value(p):
                        w = [c*r for c, r in zip(z.prior, p)]
                        return max(w[0], sum(w[1:]))

                    assert value(a)+value(b) > value(add(a, b))
    print("prior comparisons, separated, equivalent", pairs, separated, pairs-separated)


def direct(a, k, s):
    """Try all integer thresholds and compare complete binary strings."""
    prefixes = {sum(w) for w in product(a, repeat=k)}
    tails = [sum(w) for w in product(a, repeat=s)]
    for t in range((k+s)*min(a), (k+s)*max(a)+1):
        rows = {tuple(p+b <= t for b in tails) for p in prefixes}
        if len(rows) == len(prefixes):
            return t
    return None


def check_threshold():
    count = 0
    for d in range(2, 5):
        for a in combinations(range(-2, 5), d):
            for k in (1, 2):
                for s in range(4):
                    assert direct(a, k, s) == threshold(a, k, s)
                    count += 1
    print("ordered suffix checks", count)
    assert least_length((0, 1, 50, 2500, 125000), 1)[0] == 2
    assert least_length((0, 1, 50, 2500, 125000), 3)[0] == 8


def guess(d, t):
    return (d-1)//2 if t == 1 else (d-1)*(t-1)


def search():
    # Try to disprove the lower-bound examples' extremality.
    groups = [(3, 1, 28), (4, 1, 28), (5, 1, 28), (6, 1, 22), (7, 1, 18),
              (3, 2, 32), (4, 2, 28), (5, 2, 19), (6, 2, 13),
              (3, 3, 30), (4, 3, 21), (5, 3, 16), (3, 4, 29), (4, 4, 15)]
    total = 0
    for d, t, limit in groups:
        s = guess(d, t)
        model = (0,) + tuple(50**i for i in range(d-1))
        assert threshold(model, t, s-1) is None
        assert threshold(model, t, s) is not None
        n = 0
        for tail in combinations(range(1, limit+1), d-1):
            if tail[0] > tail[-1]-tail[-2]:
                continue  # only the reflected copy is needed
            a = (0,)+tail
            assert threshold(a, t, s) is not None, (a, t, s)
            n += 1
        total += n
        print("d t largest suffix tested", d, t, limit, s, n)
    print("finite total", total)
    rng = Random(123875)
    trials = [(1, 7, 200, 5000), (1, 8, 200, 5000), (1, 9, 300, 3000),
              (2, 4, 1000, 3000), (2, 5, 200, 3000), (2, 6, 800, 1000),
              (3, 4, 100, 5000), (3, 5, 400, 800), (4, 3, 5000, 500)]
    total = 0
    for t, d, limit, count in trials:
        for i in range(count):
            if i % 2:
                a = [0, 1]+sorted(rng.sample(range(2, limit), d-2))
            else:
                a = sorted(rng.sample(range(limit), d))
            assert threshold(a, t, guess(d, t)) is not None, (a, t)
        total += count
    print("random draws", total)


def check_first():
    # Test the explicit cut without searching for a better one.
    n = 0
    for d in range(2, 10):
        for a in combinations(range(-5, 9), d):
            b = sums(a, (d-1)//2)
            t = first_cut(a)
            assert all(any(x < t-u < y for u in b)
                       for x, y in zip(a, a[1:])), (a, t)
            n += 1
    print("strict first cuts", n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check_prior()
    check_threshold()
    search()
    check_first()
