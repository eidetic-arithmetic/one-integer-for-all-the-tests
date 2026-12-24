"""Certificates for energy-budget.tex. Run with Python 3, standard library.

Floating point selects rational witnesses. All inequalities used to compare
minima and verify the displayed constructions use exact arithmetic.
"""
from collections import Counter
from fractions import Fraction as Q
from math import isqrt, sqrt

from missing_entries_check import parts, transpose

D = 10**11


def f(x):
    return (1-x)**2/x


def degree_list(p):
    return Counter(p + transpose(p))


def candidate(freq, beta):
    def smaller(w):
        return 2*(w+beta) < sum(h*f(sqrt(w/(w+n))) for n, h in freq.items())

    r = 1
    while smaller(r):
        r *= 2
    l = 0
    for _ in range(38):
        w = (l+r)/2
        if smaller(w):
            l = w
        else:
            r = w
    return round(w*D)


def lower(freq, beta, v):
    """Put w=v/D in the dual formula and round each square root down."""
    assert v > 0
    return Q(2*D*sum(h*(isqrt(v*(v+n*D))-v) for n, h in freq.items())
             - v*v - 2*beta*D*v, D*D)


def feasible(freq, beta, v):
    weights = {n: Q(isqrt(v*D*D//(v+n*D)), D) for n in freq}
    assert all(0 < x <= 1 for x in weights.values())
    s = sum(h*f(weights[n]) for n, h in freq.items())
    price = sum(n*h*weights[n] for n, h in freq.items()) + max(0, s/2-beta)**2
    return price, weights


def verify(target, beta):
    freq = degree_list(target)
    v = candidate(freq, beta)
    lo = lower(freq, beta, v)
    hi, weights = feasible(freq, beta, v)
    assert lo <= hi < lo + Q(1, 10**7)
    number = 0
    for p in parts(sum(target), sum(target)):
        if p == target or p == transpose(target):
            continue
        other = degree_list(p)
        if lower(other, beta, v) <= hi:
            assert lower(other, beta, candidate(other, beta)) > hi, p
        number += 1
    return lo, hi, weights, number


def product_test(d, p, beta, weights):
    """Multiply all composable pairs and separately sum both types of cost."""
    rows = [weights[n] for n in p]
    cols = [weights[n] for n in transpose(p)]
    s = sum(f(z) for z in rows+cols)
    gamma = 1 + Q(beta, d)
    # A rational variant of the scale in section 2 using AM instead of GM.
    scale = min(Q(1), gamma/(1+s/(2*d)))
    u = rows+[1/z for z in cols]+[Q(1)]*(d-len(rows)-len(cols))
    assert len(u) == d
    missing = {(i, len(p)+j) for i, n in enumerate(p) for j in range(n)}
    kept = lost = energy = Q(0)
    for i in range(d):
        for k in range(d):
            if (i, k) in missing:
                continue
            cost = scale**2*u[i]/u[k]
            energy += cost
            for j in range(d):
                if (i, j) in missing or (j, k) in missing:
                    lost += cost
                else:
                    kept += (1-scale)**2*cost
    assert Q(1, 4) <= energy/d**2 <= gamma**2
    assert kept <= d*max(0, s/2-beta)**2
    bound = sum(u[i]*sum(1/x for x in u)+sum(u)/u[j] for i, j in missing)
    assert lost <= scale**2*bound


if __name__ == "__main__":
    previous = 2
    checked = 0
    for k in range(1, 33):
        lo, hi, _, n = verify((k,), 0)
        assert k < lo <= hi < k*previous
        if k == 1:
            assert Q(12333, 10000) < lo < hi < Q(12334, 10000)
        previous = lo/k
        checked += n
    print(f"Stars 1 through 32, {checked} strict exclusions, price per cell decreasing")
    for diagram, budget in [((9,), -2), ((24,), 0), ((8,)*3, 3),
                            ((6,)*4, 5), ((5,)*5, 5)]:
        lo, hi, weights, n = verify(diagram, budget)
        if budget == 3:
            weights = {3: Q(1, 2), 8: Q(1, 3)}
            assert lo <= 21 <= hi
            assert sum(h*f(weights[k]) for k, h in degree_list(diagram).items()) == 8
            assert lower(degree_list(diagram), 3, D) == 21
        product_test(37, diagram, budget, weights)
        print(f"beta {budget:2} rows {diagram}, {n} exclusions, direct product passed")
