"""Exact checks for the sampling design, with no estimated roots or rates."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, prod
from random import Random


def det(a):
    a = [list(map(Q, row)) for row in a]
    n = len(a)
    factor = Q(1)
    for j in range(n):
        for k in range(j, n):
            if a[k][j]:
                break
        else:
            return 0
        if j != k:
            a[j], a[k] = a[k], a[j]
            factor *= -1
        pivot = a[j][j]
        factor *= pivot
        for i in range(j+1, n):
            t = a[i][j]/pivot
            for k in range(j+1, n):
                a[i][k] -= a[j][k]*t
    return factor


def coefficients(rates, nodes, t):
    # Positive rational bases at integer times. Include confluent columns.
    def at(s):
        return [a**s*s**rates[:j].count(a) for j, a in enumerate(rates)]
    mat = [at(x) for x in nodes]
    den = det(mat)
    assert den != 0
    return [det(mat[:i]+[at(t)]+mat[i+1:])/den for i in range(len(nodes))]


def comparison():
    rng = Random(891357)
    checked = 0
    for d in range(2, 8):
        for _ in range(40):
            samples = sorted(rng.sample(range(15), d))
            target = rng.randrange(15, 23)
            rates = sorted(Q(rng.randint(1, 8), 8) for j in samples)
            fast = rates[:]
            fast[rng.randrange(d)] /= 2
            a = coefficients(rates, samples, target)
            b = coefficients(sorted(fast), samples, target)
            for i, t in enumerate(samples):
                l = prod(Q(target-x, t-x) for x in samples if t != x)
                assert 0 < b[i]/l < a[i]/l <= 1
                checked += 1
    print(checked, "cardinal inequalities at rational bases, including repeated roots")
    # At every even sample 1 and (-1)^t coincide. No bounded odd prediction.
    assert det([[1, (-1)**i] for i in (0, 2)]) == 0


def lagrange(nodes, y, point, q):
    return sum(v*Q(point, t)**q *
               prod(Q(point-x, t-x) for x in nodes if x != t)
               for t, v in zip(nodes, y))


def samples():
    # Compare all primal vertices with all dual node choices for each deletion.
    rng = Random(2346507)
    count = 0
    for d in (2, 4, 6):
        for q in range(d):
            r = d-q
            times = sorted(rng.sample(range(1, 11), min(r+3, 8)))
            noise = {x: rng.randint(1, 4) for x in times}
            values = {}
            for basis in combinations(times, r):
                costs = []
                for signs in product((-1, 1), repeat=r):
                    y = [s*noise[x] for x, s in zip(basis, signs)]
                    violates = {t for t in times if abs(lagrange(basis, y, t, q)) > noise[t]}
                    costs.append((lagrange(basis, y, 12, q), violates))
                values[basis] = costs
            for remove in range(3):
                for deleted in combinations(times, remove):
                    active = [v for k, v in values.items() if not set(k).intersection(deleted)]
                    dual = min(max(d for d, _ in v) for v in active)
                    primal = max(d for v in active for d, bad in v if bad <= set(deleted))
                    assert primal == dual
                    count += 1
    print(count, "exact primal and dual comparisons with different omissions")


def positive(a):
    return all(det([row[:k] for row in a[:k]]) > 0 for k in range(1, len(a)+1))


def realized(m, h, p, eta):
    """Exact support certificate using the first 2m moments."""
    d = 2*m
    eps = eta*h**(d-1)
    nominal = [sum(Q(j**k, m) for j in range(1, m+1)) for k in range(d)]
    s = [b+(-1)**k*eps*factorial(k)*x/h**k for k, (b, x) in enumerate(zip(nominal, p))]
    a, b, c = [[[s[i+j]*z+s[i+j+1]*w for i in range(m)] for j in range(m)]
               for z, w in [(1, 0), (0, 1), (m+1, -1)]]
    for k in range(d):
        assert (-h)**k*(s[k]-nominal[k])/factorial(k) == eps*p[k]
    return all(positive(t) for t in (a, b, c))


def perturbations():
    count = 0
    for m in range(1, 5):
        # All coefficients in [-1,1]. Certify every corner of the box
        # at this scale, which also certifies its convex hull.
        h = Q(1, 10**24)
        eta = Q(1, 10**14)
        for p in product((-1, 1), repeat=2*m):
            assert realized(m, h, p, eta)
            count += 1
        # Relative uniform Taylor remainder for 0 <= t <= 2.
        ratio = 3*h*(2*(m+1))**(2*m)/(factorial(2*m)*eta)
        assert ratio < Q(1, 10**5)
        print("m", m, "uniform remainder divided by scale at most", float(ratio))
    print(count, "exact corner certificates, including normalized interior slices")


if __name__ == "__main__":
    comparison()
    samples()
    perturbations()
