"""Experiments and exact checks for half-a-fiber.tex.

Default is standard library only. --lp adds the finite linear programs.
These grids do not prove the measure theorem. Nothing here materializes
a torus grid of the size used in the asymptotic construction.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd
from random import Random
import sys


def optimization():
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    for m in [16, 28, 51, 64, 103]:
        i, j = np.indices((m, m))
        rows = np.arange(m*m)
        mat = coo_matrix((np.ones(3*m*m),
                          (np.tile(rows, 3),
                           np.r_[i.ravel(), j.ravel(), ((i+j) % m).ravel()])),
                         shape=(m*m, m)).tocsr()
        for alpha in [.258, .259, .260]:
            grid = np.arange(m)/m
            result = linprog(np.cos(2*np.pi*grid)/m, mat, np.ones(m*m),
                             np.ones((1, m))/m, [alpha], bounds=(0, .5),
                             method="highs")
            assert result.success
            best = -result.fun
            putative = (1/3-alpha)/best
            if not m % 2:
                triangle = 1/3+(4-12*alpha)*(np.minimum(grid, 1-grid)-1/3)
                assert np.max(np.abs(triangle-result.x)) < 1e-7
            print(m, f"{alpha:.3f}", f"{best:.9f}", f"{putative:.8f}",
                  f"{alpha**2/(1-alpha):.9f}")


def arctan_bounds(q, n):
    # 1/q lies in the alternating series range. Use 2n terms and one more.
    low = sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(2*n))
    return low, low+Q(1, (4*n+1)*q**(4*n+1))


def constants():
    # Machin's identity.
    lo5, hi5 = arctan_bounds(5, 4)
    lo239, hi239 = arctan_bounds(239, 2)
    pi_lo, pi_hi = 16*lo5-4*hi239, 16*hi5-4*lo239
    assert Q(31415, 10000) < pi_lo < pi_hi < Q(22, 7)
    c_lo = Q(31415, 10000)**2/12*(1-Q(22, 700)**2/6)**2
    assert c_lo > Q(822, 1000)
    a = Q(259, 1000)
    err = Q(1, 10**14)
    signal = a*a/(1-a)-6*err
    assert a+Q(822, 1000)*signal-Q(1, 3) > Q(8, 10**5)
    assert Q(2, 3)*100*Q(1, 10**7) < Q(7, 10**6)
    assert a+pi_lo**2/12*a*a/(1-a) > Q(1, 3)
    left, right = Q(25892, 100000), Q(25893, 100000)
    assert left+pi_hi**2/12*left**2/(1-left) < Q(1, 3)
    assert right+pi_lo**2/12*right**2/(1-right) > Q(1, 3)
    assert Q(9, 10)*(1-a)-Q(2, 3)-Q(1, 12000) == Q(3, 20000)
    print("certified margins", float(c_lo), float(signal))


def bits(n, m):
    return tuple(n >> i & 1 for i in range(m))


def signs(mask, m):
    return tuple(1-2*v for v in bits(mask, m))


def scalar(a, b):
    return sum(x*y for x, y in zip(a, b))


def rows_and_code(columns, k):
    m = len(columns)
    code = [sum(((word & c).bit_count() % 2) << j for j, c in enumerate(columns))
            for word in range(1 << k)]
    assert len(set(code)) == 1 << k
    assert all(not (x & 1) for x in code)
    assert all(m <= 3*x.bit_count() <= 2*m for x in code[1:])
    family = [signs(x, m) for x in code]
    return code, family


def private(family):
    m = len(family[0])
    # Coordinates in units of 1/(2m).
    for f in family:
        v = tuple(m*(j == 0)-x for j, x in enumerate(f))
        assert gcd(2*m, *v) == 1
        for g in family:
            residual = scalar(g, v) % (2*m)
            if g == f:
                assert residual == 0
            else:
                assert 2*m <= 3*residual <= 4*m
        # Check the alternating matching along every phase in a cyclic orbit.
        partner = [i+(-1)**i for i in range(2*m)]
        assert all(j != i and partner[j] == i for i, j in enumerate(partner))


def parity(m, code, family):
    all_bits = (1 << m)-1
    accepted = set(code) | {x ^ all_bits for x in code}
    test = set()
    for h in range(1, 1 << m):
        if h.bit_count() % 2 or any((h & u).bit_count() % 2 for u in code):
            continue
        v = list(bits(h, m))
        if sum(v) % 4 == 0:
            v[v.index(1)] = -1
        test.add(tuple(v))
    assert all(scalar(g, v) % 4 == 2 for g in family for v in test)
    for x in range(1 << m):
        assert (x in accepted) == all(scalar(signs(x, m), v) % 4 != 0 for v in test)
    print("sign vectors", 1 << m, "live", len(accepted), "checks", len(test))


def binary():
    for k in (1, 2, 3):
        columns = list(range(1 << k))
        code, family = rows_and_code(columns, k)
        private(family)
        parity(len(columns), code, family)
    rng = Random(47621)
    for k in (4, 5, 6):
        columns = [0]+[rng.randrange(1 << k) for _ in range(64*k-1)]
        code, family = rows_and_code(columns, k)
        private(family)
        print("linear forms", len(code), "dimension", len(columns))
    for a in range(-10000, 10001):
        if abs(a) == 1:
            continue
        shift = Q(1, 2) if not a % 2 else Q(abs(a)-1, 2*abs(a))
        assert Q(1, 3) <= shift <= Q(2, 3) and (a*shift).denominator == 1


def replace():
    # A triangle attached separately to three positions of a base edge.
    # Test all repeated positions as well as literal triples.
    states = 0
    for e in product(range(3), repeat=3):
        for chosen in product([0, 1], repeat=3):
            best = min(sum(y) for y in product([0, 1], repeat=3)
                       if sum(y) >= 2 and all(y[j] or chosen[e[j]] for j in range(3)))
            assert best == 2+(not any(chosen[i] for i in e))
            states += 1
    print("triangle gadget", states)


if __name__ == "__main__":
    constants()
    binary()
    replace()
    if "--lp" in sys.argv:
        optimization()
