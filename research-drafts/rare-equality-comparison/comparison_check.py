"""Small exact equality protocols with a minimum probability of answering.

Each side knows one label. There are three possible responses: equal,
different or decline. On the first two, the error bound is one third.
The optional numerical experiment at the end needs NumPy.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import acosh, atan, cos, log, pi, sin
import sys


def classical(labels, state, measurement, p):
    states = [state(x) for x in labels]
    assert all(min(s) >= 0 and sum(s) == 1 for s in states)
    worst = Q(0)
    least = Q(1)
    for j, y in enumerate(labels):
        yes, no = measurement(y, states[j])
        assert min(yes+no) >= 0 and all(a+b <= 1 for a, b in zip(yes, no))
        for i, s in enumerate(states):
            a = sum(t*u for t, u in zip(s, yes))
            b = sum(t*v for t, v in zip(s, no))
            assert a+b >= p
            right, wrong = (a, b) if i == j else (b, a)
            assert right >= 2*wrong
            worst = max(worst, wrong/(a+b))
            least = min(least, a+b)
    return f"{len(labels)} labels, error {float(worst):.8f}, response/floor {float(least/p):.6g}"


def three(m):
    # Slightly above 4+sqrt(15), so the ratios are all rational.
    R = Q(7873, 1000)
    assert R > 4 and R+1/R > 8
    p = R**(-m)/64

    def state(label):
        i, t = label
        row = [Q(1), R**(-t)/32, R**(t-m)/32]
        return [z/sum(row) for z in row[-i:]+row[:-i]]

    def measurement(label, s):
        i, _ = label
        return ([p/x if j == i else 0 for j, x in enumerate(s)],
                [0 if j == i else p/(4*x) for j, x in enumerate(s)])

    labels = list(product(range(3), range(m+1)))
    print("three", m, classical(labels, state, measurement, p),
          f"count/L {len(labels)/log(1/p):.5f}")


def digits(n, q):
    R = Q(9)
    p = 2*R**(-q)/(2+R**q)
    code = []
    for word in product(range(q), repeat=n):
        if sum(word) == n*(q-1)//2 and all(
                sum(abs(a-b) for a, b in zip(word, old)) >= n for old in code):
            code.append(word)

    def state(word):
        w = [2*n] + [R**t for t in word]
        return [u/sum(w) for u in w]

    def measurement(word, _):
        return [R**(-q)]+[0]*n, [0]+[R**(-q-t) for t in word]

    print("digits", n, q, classical(code, state, measurement, p))


def dot(x, y):
    return sum(a.conjugate()*b for a, b in zip(x, y))


def gram(cols):
    """Return numerator of an orthoprojector and its common denominator.

    The complex coordinates below are Gaussian integers. All products and
    sums here and in the pair checks are small enough to be exact in double
    precision. Use adjugates and multiply through by the determinants.
    """
    x = cols[0]
    d = len(x)
    if len(cols) == 1:
        dual = [x]
        den = dot(x, x)
    else:
        y = cols[1]
        a, b, c = dot(x, x), dot(x, y), dot(y, y)
        den = a*c-b*b.conjugate()
        dual = [[c*u-b.conjugate()*v for u, v in zip(x, y)],
                [-b*u+a*v for u, v in zip(x, y)]]
    out = [sum(g[i]*h[j].conjugate() for g, h in zip(dual, cols))
           for i in range(d) for j in range(d)]
    assert den.imag == 0 and 0 < den.real < 10**5
    assert sum(out[::d+1]) == len(cols)*den
    assert dot(out, out) == len(cols)*den*den
    return out, int(den.real)


def subspaces(d, k, nu, q):
    n = nu*k*(d-k)
    a = (q-1)*int(n**.5+1)
    h = 8*k*a*a  # p = 1/h
    data = []
    for digits in product(range(q), repeat=n):
        it = iter(digits)
        cols = [[a*int(j == i) for j in range(k)] +
                [next(it)+(1j*next(it) if nu == 2 else 0) for _ in range(d-k)]
                for i in range(k)]
        data.append(gram(cols))
    largest = Q(0)
    for (x, r), (y, s) in combinations(data, 2):
        u = dot(x, y)
        assert u.imag == 0 and 0 <= u.real <= k*r*s
        match = int(u.real)
        miss = k*r*s-match
        # On different labels, only the projection onto the target
        # can give an erroneous reply, with extra probability 1/h.
        assert miss*h >= 2*match
        assert match+miss*h >= k*r*s
        largest = max(largest, Q(match, match+miss*h))
    print("subspaces", d, k, nu, q, len(data), "labels, floor", Q(1, h),
          "max error", float(largest))


def circle():
    # Numerical cross-check. For T=2 the critical angle is atan(sqrt(p)).
    for p in (1.0, .4, .01, .0001):
        n = int(pi/atan(p**.5))
        for size in (n, n+1):
            c = cos(pi/size)**2
            a = (2*p/3)*c
            b = (p/3)*c + 1-c
            assert (b+1e-13 >= 2*a) == (size == n)
        print("circle", p, "labels", n)
    # The dual support at each vertex can slide along its side.
    for n in range(3, 81):
        t = pi/n
        area = n*sin(t)
        coeff = [(1-cos(t))/sin(t)*(2*((3*i+7) % 19)/18-1) for i in range(n)]
        left = [cos(t)-z*sin(t) for z in coeff]
        right = [cos(t)+z*sin(t) for z in coeff]
        dual = sum(2-right[i]-left[(i+1) % n] for i in range(n))/sin(t)
        assert abs(dual*area-(2*n*sin(t/2))**2) < 1e-11


def perturb():
    import numpy as np
    rng = np.random.default_rng(240612)
    for d, k in ((8, 1), (12, 4), (15, 8), (16, 16)):
        E = np.eye(d, k)
        ev = 1/np.arange(1, k+1)
        ev /= ev.sum()
        for L in (2, 20, 90):
            g = .01*np.exp(-L)/k
            v = np.r_[ev, np.zeros(d-k)]+g
            ratio = np.sqrt(v[:k]/v[:, None])
            counts = [0, 0]
            for _ in range(256):
                raw = rng.uniform(-.05, .05, size=(d, k))/np.sqrt(d)
                for j, noise in enumerate((raw, raw/np.maximum(ratio, 1))):
                    Z = (E+noise)*ratio
                    extrema = np.linalg.eigvalsh(Z@Z.T+np.diag([0]*k+[1]*(d-k)))
                    counts[j] += int(extrema[0] >= .8 and extrema[-1] <= 1.25)
            print("box", d, k, L, *counts)


if __name__ == "__main__":
    print("three-message limiting coefficient", 3/acosh(4))
    for m in (1, 3, 8, 21, 55):
        three(m)
    for n, q in ((2, 8), (3, 8), (4, 7), (5, 5), (6, 4)):
        digits(n, q)
    for args in ((2, 1, 1, 32), (2, 1, 2, 12), (3, 1, 2, 4),
                 (4, 2, 1, 4), (4, 2, 2, 2), (5, 2, 1, 2)):
        subspaces(*args)
    circle()
    if "--perturb" in sys.argv:
        perturb()
