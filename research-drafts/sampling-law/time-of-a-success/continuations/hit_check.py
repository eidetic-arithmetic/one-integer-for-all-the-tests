"""Independent finite checks and a numerical comparison for first_hit.py."""

from collections import Counter, defaultdict
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from random import Random

from batch_check import Ticket, extend
from first_hit import cdf, draw, read, restore, send


def message(data):
    flag, bits = 0, []
    for x in data:
        bit, flag = send(flag, bits[-1] if bits else None, x)
        assert flag in (0, 1) and bit in (0, 1)
        bits.append(bit)
    return read(bits, flag)


def words():
    n = 0
    for b in range(1, 9):
        for data in product(range(4), repeat=b):
            first = next((x for x in data if x > 1), None)
            if first is None:
                counts = data.count(0), data.count(1), 0, 0
            else:
                counts = 0, 0, int(first == 2), int(first == 3)
            assert message(data) == counts
            n += 1
    print("binary transmissions", n)


def cuts():
    n = 0
    for b, m in [(1, 7), (2, 12), (3, 6), (4, 2)]:
        for h in range(m+1):
            size = (2*m*b)**b
            tab = Counter(draw(m, b, h, Ticket(t)) for t in range(size))
            assert min(tab) >= h and max(tab) <= b*h
            for k in range(m*b+1):
                assert cdf(m, b, h, k) == Q(sum(v for y, v in tab.items() if y <= k), size)
            n += size
    print("uniform tickets", n)


def add(p, q):
    return tuple(x+y for x, y in zip(p, q))


def predict(pair, n):
    law = {pair: Q(1)}
    for _ in range(n):
        law = extend(law, None, pseudo=1)
    return law


def binomial(n, p, j):
    return comb(n, j) * p**j * (1-p)**(n-j)


def factor(m, b, p, k):
    """Multiply three lower bounds, summing over possible occupancy counts."""
    nu = binomial(m*b, p, k)
    q = 1 - (1-p)**b
    ans = Q(0)
    for h in range(m+1):
        a = cdf(m, b, h, k) - cdf(m, b, h, k-1)
        ans += (a * binomial(m, q, h) * Q(h+1, k+1)
                * Q((m-h)*b+1, m*b-k+1))
    return ans/nu


def small():
    rng = Random(792)
    tests = exact = 0
    for b, m in [(1, 4), (2, 5), (3, 4), (4, 3)]:
        n = m*b
        for weights in [(2, 7, 1, 1), (11, 0, 2, 0), (4, 3, 0, 0), (0, 0, 1, 3)]:
            p = [Q(a, sum(weights)) for a in weights]
            block = defaultdict(Q)
            for data in product(range(4), repeat=b):
                mass = prod(p[x] for x in data)
                if mass:
                    block[message(data)] += mass
            obs = full = {(0,)*4: Q(1)}
            for _ in range(m):
                new = defaultdict(Q)
                for x, u in obs.items():
                    for y, v in block.items():
                        new[add(x, y)] += u*v
                obs = new
            for _ in range(n):
                full = extend(full, p)

            # Sum exactly over every ticket interval and prediction outcome.
            rec = defaultdict(Q)
            for x, u in obs.items():
                h = sum(x[2:])
                assert sum(restore(b, x, rng)) == n
                for k in range(h, b*h+1):
                    prob = cdf(m, b, h, k)-cdf(m, b, h, k-1)
                    if not prob:
                        continue
                    a = predict(x[:2], h*b-k)
                    r = predict(x[2:], k-h)
                    for i, alpha in a.items():
                        for j, beta in r.items():
                            rec[i+j] += u*prob*alpha*beta
            assert sum(rec.values()) == 1
            for z, v in full.items():
                if v:
                    k = sum(z[2:])
                    lb = factor(m, b, sum(p[2:]), k)
                    assert rec[z] >= lb*v
                    exact += rec[z] == lb*v
                    tests += 1
    print("positive histogram comparisons, tight", tests, exact)


# Decimal arithmetic for the large examples only. Use Stirling through
# x^-7 for x >= 100. The omitted log factorial term is < 1/(1188*x^9).
def logfac(n):
    if n < 100:
        return D(prod(range(1, n+1))).ln()
    x = D(n)
    return ((x+D("0.5"))*x.ln()-x+D("0.91893853320467274178032973640561764")
            + 1/(12*x) - 1/(360*x**3) + 1/(1260*x**5) - 1/(1680*x**7))


def logpmf(n, p, k):
    return (logfac(n)-logfac(k)-logfac(n-k) + k*p.ln() + (n-k)*(1-p).ln())


def compare(b, t):
    m, n, k = b**5, b**6, b**4+t*(1+b*b)
    p = 1/D(b*b)
    q = 1-(1-p)**b
    base = logpmf(n, p, k)

    def boundary(i):
        return m*(1-(1-D(2*i+1)/(2*n))**b)

    a, d = boundary(k-1), boundary(k)
    ans = D(0)
    for h in range(max(0, int(a)-1), min(int(d)+2, m+1)):
        width = max(0, min(d, h+D(".5")) - max(a, h-D(".5")))
        if width:
            assert h <= k <= b*h
            ans += (width*(logpmf(m, q, h)-base).exp()
                    * (h+1)/(k+1)*((m-h)*b+1)/(n-k+1))
    naive = (logpmf(m, q, k)-base).exp()
    return ans, naive


def collisions():
    # Sample five points at and around the mean b^4.
    with localcontext() as c:
        c.prec = 55
        print("width, corrected lower factor, treating occupied blocks as counts")
        for b in (2, 4, 8, 16, 32, 64, 128, 256):
            tab = [compare(b, t) for t in range(-2, 3)]
            x, y = map(min, zip(*tab))
            print(b, f"{x:.8f}", f"{y:.5E}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    words()
    cuts()
    small()
    collisions()
