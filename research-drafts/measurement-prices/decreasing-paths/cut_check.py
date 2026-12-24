"""Numerical regression tests for the cut comparison and observation design."""

from itertools import combinations
from math import acos, acosh, cos, log, pi, sin, sqrt, tan
from random import Random

from cuts import backward, error, gap, least_sites, optimum
from explore import norm


def beta(s, a):
    q = a*a - s*s
    if q == 0:
        return 1 / s
    return (acos(s/a) if q > 0 else acosh(s/a)) / sqrt(abs(q))


def slope(x, s, c, a):
    """Compute dc/dm by differentiating the constant-prefix response."""
    theta = acos(s/c)
    q = c*c - s*s
    p = sqrt(q) / tan((x+1) * theta)
    dc = (c*p - (x+1)*s*(p*p+q)/c) / q
    rate = beta(s, c)*(p*p+q) - beta(s, a)*(p*p+a*a-s*s)
    return rate / dc * (x+2)**2 / (pi*sin(pi/(x+2)))


def slopes():
    # Old path [1, 1/4]. Compare the same c at a longer opening.
    s, a = sqrt(17)/8, .25
    t = cos(pi/4)-.5
    r = slope(2, s+t, 1., a) / slope(1, s, 1., a)
    print("ratio at [1, 1/4], weight and margin", r, sqrt(2)*r)
    assert .865 < r < .866 and sqrt(2)*r > 1.22
    rng, tested, failed, count, worst = Random(719), 0, 0, 0, 0.
    for _ in range(50000):
        x = 10**rng.uniform(0, 1.5)
        y = x*(1+10**rng.uniform(-2, .2))
        m, v = cos(pi/(x+2)), cos(pi/(y+2))
        c = rng.uniform(.55, 1) if rng.random() < .5 else 1
        s = max(.5, c*cos(acos(m)*(1-10**rng.uniform(-4, -.02))))
        if s >= c or s+v-m >= 1:
            continue
        theta = acos(s/c)
        p = c*sin(theta) / tan((x+1)*theta)
        lower = s if p > 0 else sqrt(max(0, s*s-p*p))
        a = lower + (c-lower)*rng.uniform(.01, .99)
        if a >= c-1e-9:
            continue
        cc = (m*c + v-m) / v
        if s+v-m >= cc:
            continue
        first = slope(x, s, c, a)
        if s+v-m < c:
            failed += slope(y, s+v-m, c, a) > first + 1e-7
            tested += 1
        second = slope(y, s+v-m, cc, a)
        count += 1
        worst = max(worst, cc+v*second - c-m*first)
    print("unchanged weight, failures / comparisons", failed, tested)
    print("unchanged margin, comparisons and largest excess above zero", count, worst)
    assert failed > 0 and worst < 1e-7


def transport():
    rng = Random(753)
    for _ in range(5000):
        k = rng.randrange(1, 10)
        heights = [1.] + sorted([rng.random() for _ in range(k-1)], reverse=True)
        left, right = [sorted(rng.sample(range(1, 61), k)) for _ in range(2)]

        def value(cuts):
            path = [h for h, i, j in zip(heights, [0]+cuts, cuts) for _ in range(j-i)]
            return norm(path)/2

        bound = max((gap(i, j) for i, j in zip(left, right) if i < j), default=0.)
        assert value(right) - value(left) <= bound + 1e-12
    print("independent movements of all levels", 5000)


def prices():
    rng = Random(7128)
    tested = 0
    for n in range(2, 12):
        choices = [(error(x, n), x) for k in range(n)
                   for x in combinations(range(1, n), k)]
        for tol in {e for e, _ in choices if e > 0}:
            rev = tuple(backward(tol, n))
            assert error(reversed(rev), n) <= tol
            for e, x in choices:
                if e <= tol:
                    assert len(rev) <= len(x)
                    assert all(i <= j for i, j in zip(rev, reversed(x)))
                    tested += 1
        for power in (0, 1, 2, 3, 5):
            def price(j):
                return j**power

            for budget in (0, 1, 3, n, *(rng.randrange(1, n**(power+1)) for _ in range(5))):
                best = min(e for e, x in choices if sum(map(price, x)) <= budget)
                lo, hi, got = optimum(budget, n, price)
                assert lo <= best + 1e-14 and best <= hi + 1e-14
                assert error(got, n) <= hi and sum(map(price, got)) <= budget
    print("componentwise checks", tested)
    print("3 reads on 8 edges", optimum(3, 8))
    print("3 reads on infinite path", optimum(3))
    for n in (4, 16, 64, 256, 1024, 4096):
        _, e, sites = optimum(n, steps=26)
        assert len(sites) <= n and error(sites) <= e
        print("n, n^3 error, last paid position", n, round(n**3*e, 6), sites[-1])
    for p in (4, 6, 8, 10, 12, 14):
        eps = 10.**(-p)
        sites = least_sites(eps)
        assert error(sites) <= eps
        scales = eps**(1/3), eps**(2/3), eps / log(1/eps), eps**1.5
        print("eps, scaled costs for exponents 0, 1, 2, 3",
              eps, *(round(sum(j**a for j in sites)*scale, 6)
                     for a, scale in enumerate(scales)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    slopes()
    transport()
    prices()
