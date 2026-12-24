"""Exact checks for missing-entries.tex. Run with Python 3, standard library."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt


def parts(k, top):
    if not k:
        yield ()
    for t in range(min(k, top), 0, -1):
        for tail in parts(k-t, t):
            yield (t,) + tail


def counts(cells):
    return tuple(tuple(sorted(Counter(p[i] for p in cells).values(), reverse=True))
                 for i in (0, 1))


def transpose(rows):
    return tuple(sum(r > j for r in rows) for j in range(max(rows, default=0)))


@lru_cache(None)
def cost(rows, cols, inv):
    """Coefficients of sqrt(squarefree part) in the exact cost."""
    poly = Counter()
    for xs, ys, factor in ((rows, rows, 1), (cols, cols, 1), (rows, cols, 2*inv)):
        if factor:
            for x in xs:
                for y in ys:
                    n = x*y
                    h = max(i for i in range(1, isqrt(n)+1) if not n % (i*i))
                    poly[n//(h*h)] += factor*h/(1-inv**2)
    return tuple(sorted(poly.items()))


@lru_cache(None)
def lower(poly):
    return sum(x*isqrt(k*10**24) for k, x in poly)


def at_most(a, b):
    return a == b or lower(a) + sum(x for _, x in a) < lower(b)


def exhaustive(n=3, m=4):
    grid = tuple(product(range(n), range(m)))
    all_cells = [set() for _ in range(n*m+1)]
    for mask in range(1 << (n*m)):
        s = tuple(p for j, p in enumerate(grid) if mask >> j & 1)
        all_cells[len(s)].add(counts(s))
    for inv in (Q(0), Q(1, 2), Q(9, 10)):
        for k, patterns in enumerate(all_cells):
            ferrers = [(r, transpose(r)) for r in parts(k, m) if len(r) <= n]
            assert set(ferrers) <= patterns
            best = min((cost(*p, inv) for p in ferrers), key=lower)
            for r, c in patterns:
                moved = cost(r, transpose(r), inv)
                assert at_most(moved, cost(r, c, inv))
                assert at_most(best, moved)
            if not inv and k <= 4:
                assert dict(best) == [{}, {1: 2}, {1: 6}, {1: 6, 2: 4}, {1: 16}][k]
    print(f"{1 << (n*m)} patterns, 3 caps, compression and minima checked")


def direct(s, cells):
    """Multiply the projected matrix units, summing squared residuals times d^2.

    s[i] denotes the squared diagonal scale. Noncomposable pairs always give zero.
    """
    d = len(s)
    total = Q(0)
    for i, j, k in product(range(d), repeat=3):
        if (i, k) not in cells and ((i, j) in cells or (j, k) in cells):
            total += s[i]/s[k]
    return total


def scales(rows, d, inv):
    cols = transpose(rows)
    i0 = len(rows)
    cells = {(i, i0+j) for i, r in enumerate(rows) for j in range(r)}
    assert len(rows) + len(cols) <= d
    roots = []
    for counts_ in (rows, cols):
        assert all(isqrt(x)**2 == x for x in counts_)
        roots.append([isqrt(x) for x in counts_])
    a, b = map(sum, roots)
    p = (1-inv**2)/(1+inv*b/a)
    q = (1-inv**2)/(1+inv*a/b)
    assert (1-p)*(1-q) == inv**2
    bound = a*a/p + b*b/q
    assert dict(cost(rows, cols, inv)) == {1: bound}
    s = [(1-p)*a/(d*p*x) for x in roots[0]]
    s += [d*q*x/((1-q)*b) for x in roots[1]]
    s += [Q(1)]*(d-len(s))
    full = sum(s)*sum(1/x for x in s)
    assert d*d/4 <= full-sum(s[i]/s[j] for i, j in cells) <= full <= d*d/inv**2
    formula = sum(sum(s[i]/s[k] for k in range(d) if (i, k) not in cells)
                  + sum(s[k]/s[j] for k in range(d) if (k, j) not in cells)
                  for i, j in cells)
    assert direct(s, cells) == formula <= bound


def allocations():
    # Three distinct blocks with common maximum 100, third degree 90.
    # For each outcome compare all allocations with a fixed degree list.
    for m, wanted in ((1, (0, 1, 0)), (2, (1, 1, 0)), (3, (1, 1, 1)),
                      (4, (1, 2, 1))):
        candidates = []
        for w in product(range(m+1), repeat=3):
            if sum(w) != m:
                continue
            for ps in product(*(list(parts(k, k)) for k in w)):
                value = Counter()
                for r, d in zip(ps, (100, 100, 90)):
                    for rad, mult in cost(r, transpose(r), Q(0)):
                        value[rad] += mult/d**2
                candidates.append((tuple(sorted(value.items())), w))
        best = min((v for v, w in candidates if w == wanted), key=lower)
        assert all(at_most(best, v) for v, _ in candidates)
    print("4 three-block allocation minima checked")


if __name__ == "__main__":
    exhaustive()
    allocations()
    diagrams = [(1,), (4,), (1,)*4, (4,)*4, (4, 1, 1, 1), (9, 1, 1, 1)]
    for diagram, d, inv in product(diagrams, [32, 43], [Q(1, 2), Q(1, 4)]):
        scales(diagram, d, inv)
    print(f"{4*len(diagrams)} compressed products, energy and cap checked")
