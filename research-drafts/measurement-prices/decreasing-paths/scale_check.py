"""Check finite constants exactly, and perform numerical tests on changed scales."""

from fractions import Fraction as Q
from math import acos, acosh, cos, log, pi, sin, sqrt, tan, tanh
from random import Random

from scipy.optimize import brentq

from cut_check import slope
from explore import norm


def atan_bounds(n, k=12):
    x = Q(1, n)
    terms = [(-1)**j * x**(2*j+1) / (2*j+1) for j in range(2*k+1)]
    return sum(terms[:-1]), sum(terms)


def exact():
    # Machin's identity and alternating series for pi and cos(pi/d).
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    assert Q(31415926, 10**7) < lo < hi < Q(31415927, 10**7)

    def trig(x, k):
        val = term = Q(1)
        for j in range(1, k+1):
            term = -term*x*x / (2*j*(2*j-1))
            val += term
        return val

    def m(j, upper=False):
        return trig((lo if upper else hi)/(j+2), 10 if upper else 9)

    def g(j, upper=False):
        return m(2*j-2, upper)

    def step(j):
        return 1 / m(j, True) - 1 / m(j+1)

    assert 100*step(2) > 17 and 100*step(3) > 8
    for j, cap in [(3, Q(73, 100)), (4, Q(65, 100)), (5, Q(65, 100))]:
        assert g(j+1, True) - g(j) < cap*step(j)
    assert g(4, True)*m(3, True) < g(3)*m(4)
    assert 2*g(4)**2 > 4*Q(65, 100)**2
    assert Q(18, 25)*g(3)**2 > Q(73, 100)**2
    assert Q(4, 3) < (m(4)/m(2, True))**2
    assert Q(36, 5)**2/47 < (m(4)/m(3, True))**2
    assert Q(164, 100)**2 > Q(8, 3) and Q(141, 100)**2 < 2
    assert Q(164, 100) - Q(141, 100) < Q(141, 100)*step(2)
    assert Q(176, 100)**2 > Q(144, 47)
    assert Q(176, 100) - Q(5, 3) < Q(141, 100)*step(3)
    # The short exceptional pair 2 -> 3.
    r, R, t = Q(69, 100), Q(73, 100), Q(2, 5)
    ratio = m(3) / m(2, True)
    assert 1/(1-r**4) < ratio**2
    # A < .6185 and r_1 > .69 force r_1 < .73 and a_2 < .40.
    h = 2*Q(6185, 10000)
    assert 2/ratio**2 < h*h < 1+R**2
    assert (h*h-1)*(h*h-t*t) - h*h*r*r < 0
    # Upper bound by the first three edges and constant tail t.
    y = 2*Q(68, 100)
    pivot = y
    for u in (Q(1), R, R, t):
        pivot = y-u*u/pivot
        assert pivot > 0
    assert pivot > t and y > 2*t
    assert y*y < ratio**2*(1+r*r)
    print("short cuts, comparison constants and tail pivots OK")


def tail_response(a, s, remaining):
    """Propagate back from the known end of a positive constant tail."""
    q = a*a - s*s
    if q > 0:
        f = tan(remaining * acos(s/a)) / sqrt(q)
    elif q < 0:
        f = tanh(remaining * acosh(s/a)) / sqrt(-q)
    else:
        f = remaining / s
    return -(s-q*f)/(1+s*f)


def samples():
    rng = Random(414)
    for _ in range(20000):
        n = rng.randrange(2, 16)
        x = 1+rng.random()*(n-1)
        if rng.random() < .3:
            x = rng.randrange(2, n+1)-1e-5
        a = rng.uniform(.05, .99999)
        s = norm([1.]+[a]*(n-1))/2
        p = tail_response(a, s, n-x)

        def response(c):
            if c == s:
                return s/(x+1)-p
            theta = acos(s/c)
            return c*sin(theta)/tan((x+1)*theta)-p

        c = brentq(response, s, s/cos(pi/(x+2)))
        assert s < c <= 1+1e-8 and c >= a-1e-10
        yield x, s, c, a


def local_test():
    trials = list(samples())
    for power in (-1, 0, .5, 1, 1.3, 1.5, 2, 4):
        def field(x, s, c, a):
            return c**(power-1)*(c+cos(pi/(x+2))*slope(x, s, c, a))

        excess = tested = 0
        for x, s, c, a in trials:
            m = cos(pi/(x+2))
            v = m + .0002*(1-m)

            def shift(z):
                if power == 0:
                    return z*v/m
                return (z**power+v**power-m**power)**(1/power)

            t, b = shift(s), shift(m*c)/v
            if t >= b or t >= 1:
                continue
            tested += 1
            y = pi/acos(v)-2
            excess += bool(field(y, t, b, a)-field(x, s, c, a) > 2e-9)
        print("power, slope tests and positive excesses", power, tested, excess)
        if 0 <= power <= 1:
            assert excess == 0


def m(k):
    return cos(pi/(k+2))


def comparisons():
    rng = Random(7825)
    count = 0
    for _ in range(7000):
        levels = rng.randrange(1, 8)
        h = [1.] + sorted([rng.random() for _ in range(levels-1)], reverse=True)
        i, j = (sorted(rng.sample(range(1, 41), levels)) for _ in range(2))

        def s(cuts):
            return norm([a for a, lo, hi in zip(h, [0]+cuts, cuts)
                         for _ in range(hi-lo)])/2

        A, B = s(i), s(j)
        if A >= B:
            continue
        count += 1
        pairs = [(m(k), m(l)) for k, l in zip(i, j) if k < l]
        assert any(B/A <= v/u+1e-12 and 1/A-1/B <= sqrt(2)*(1/u-1/v)+1e-12
                   for u, v in pairs)
        for f, factor in ((log, 1), (sqrt, 1), (lambda x: log(1+x), 1),
                          (lambda x: -1/x, sqrt(2)), (lambda x: -1/sqrt(x), 2**.25)):
            assert f(B)-f(A) <= factor*max(f(v)-f(u) for u, v in pairs)+1e-12
    print("strict increases with a common witnessing level", count)
    for n, r in ((14, .9), (100, .8), (500, .75), (2000, .73), (10000, .716)):
        k = 15 if n == 14 else 2*n
        A, B = [norm([1.]+[r]*(j-1))/2 for j in (n, k)]
        print("tail", n, k, r, "ratio", round((1/A-1/B)/(1/m(n)-1/m(k)), 7))
    for t in (.1, .05, .01):
        A, B = (norm(row)/2 for row in ([1., t, t], [1., 1., t]))
        print("three edges", t, "excess / t^2",
              *(round(((B**p-A**p) - (m(2)**p-m(1)**p))/t**2, 7)
                for p in (2, 4, 5)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    exact()
    comparisons()
    local_test()
