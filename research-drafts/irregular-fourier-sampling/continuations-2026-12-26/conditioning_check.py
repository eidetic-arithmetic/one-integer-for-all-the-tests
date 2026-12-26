"""Checks for linear-aperture-conditioning.tex. Run with mpmath and assertions.

The finite examples use independent formulas for the polynomial norms and
the Fourier singular values. Only the moment identities use exact arithmetic.
"""
from fractions import Fraction as F
from itertools import combinations
from math import prod

from mpmath import mp


def numeric(x):
    return mp.mpf(x.numerator) / x.denominator


def barycentric(sites):
    return [1 / prod(abs(x-y) for y in sites if y != x) for x in sites]


def collision(j, extra, h):
    # Nearby pairs plus the separated nodes in the proof of Theorem 6.1.
    paired = [F(i, 3*j) for i in range(1, j)]
    single = [F(0)]
    single += [F(extra+i, 2*extra) for i in range(extra+1)] if extra else [F(1)]
    sites = sorted(paired + [x+h for x in paired] + single)
    masses = barycentric(sites)
    for d in range(2*j-1+extra):
        assert sum((-1)**i * w * x**d for i, (x, w) in enumerate(zip(sites, masses))) == 0
    beta = barycentric(single)
    out = []
    for parity in (0, 1):
        x, w = sites[parity::2], masses[parity::2]
        target = sum(numeric(b) * weight(numeric(t))
                     for t, b in zip(single[parity::2], beta[parity::2]))
        out.append((list(map(numeric, x)), list(map(numeric, w)), target))
    return out


def weight(x):
    return mp.exp(-3 * x*x)


def subset_sum(x, w, l):
    return sum(mp.fprod(w[i] for i in indices)
               * mp.fprod((x[i]-x[k])**2 for i, k in combinations(indices, 2))
               for indices in combinations(range(len(x)), l))


def monic(x, w, j):
    # Three-term recurrence gives h_{j-1} and the size-j projection diagonal.
    p, last = [mp.one]*len(x), [mp.zero]*len(x)
    diagonal = [mp.zero]*len(x)
    previous = mp.one
    for degree in range(j):
        norm2 = mp.fsum(v*y*y for v, y in zip(w, p))
        projection = [v*y*y/norm2 for v, y in zip(w, p)]
        diagonal = [d+r for d, r in zip(diagonal, projection)]
        mean = mp.fdot(x, projection)
        beta = norm2/previous if degree else 0
        last, p = p, [(t-mean)*y-beta*z for t, y, z in zip(x, p, last)]
        previous = norm2
    assert abs(sum(diagonal) - j) < mp.mpf('1e-80')
    a = mp.fdot(x, diagonal)/j
    variance = mp.fsum((t-a)**2 * d for t, d in zip(x, diagonal))/j
    return mp.sqrt(previous), a, variance


def check_pairs():
    worst = 0
    for j in (3, 5, 7):
        for extra in range(6):
            for x, w, target in collision(j, extra, F(1, 10**32)):
                w = [v*weight(t) for t, v in zip(x, w)]
                h, _, _ = monic(x, w, j)
                z = subset_sum(x, w, j)/subset_sum(x, w, j-1)
                assert abs(h*h/z-1) < mp.mpf('1e-70')
                worst = max(worst, abs(z/target-1))
    assert worst < mp.mpf('1e-22')
    print('paired-site limit, worst relative error', mp.nstr(worst, 6))


def check_rectangle(j):
    # Two different positive weight systems on different irregular supports.
    x = [(mp.mpf(k)/(j+2))**2 for k in range(j+3)]
    y = [(mp.mpf(k)/(j+1))**3 for k in range(j+2)]
    w1 = [mp.mpf(1 + k % 5) for k in range(len(x))]
    w2 = [mp.mpf(1 + (k*k) % 7) for k in range(len(y))]
    hx, a, v = monic(x, w1, j)
    hy, b, w = monic(y, w2, j)
    q = mp.sqrt(j)
    matrix = mp.matrix([[mp.sqrt(r*s) * mp.exp(mp.j*q*t*u)
                         for u, s in zip(y, w2)] for t, r in zip(x, w1)])
    values = mp.svd_c(matrix, compute_uv=False)
    sigma = values[j-1]
    base = q**(j-1)/mp.factorial(j-1)
    plain = base*hx*hy
    tx = monic(x, [r*mp.exp(-w*(t-a)**2) for t, r in zip(x, w1)], j)[0]
    ty = monic(y, [s*mp.exp(-v*(u-b)**2) for u, s in zip(y, w2)], j)[0]
    predicted = base*mp.exp(v*w)*tx*ty
    err1, err2 = mp.log(sigma/plain), mp.log(sigma/predicted)
    ratio = 4*j*values[j]/(q*sigma)
    print('order', j, 'log errors plain / tilted, scaled next ratio',
          *(mp.nstr(v, 8) for v in (err1, err2, ratio)))
    return err1, err2, ratio


if __name__ == '__main__':
    mp.dps = 150
    check_pairs()
    for order in (8, 12, 16, 24, 32):
        raw, tilted, scaled = check_rectangle(order)
        assert abs(tilted) < abs(raw) < mp.mpf("0.01") and 0 < scaled < 1
