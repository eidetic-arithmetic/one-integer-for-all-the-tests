"""Exact checks for two-correlations.tex. Standard library, no numerical optimizer."""
from fractions import Fraction as Q
from itertools import product
from random import Random


def cost(d, u, b, c, v, w):
    n = d-1
    p, s = b*c, b*b+c*c
    z = w*b*b+(1-w)*c*c
    t = u*u+n*s+n*n*v*v
    f = (u*u+n*s)*max(0, 1-u)**2+n*max(0, u-p)**2
    f += n*n*(max(0, v-p)**2+(s+n*v*v)*max(0, 1-v)**2)
    return t/d**2, f/d**2, (u*u+n*z)/d


def defects(a):
    d = len(a)
    return sum(max(0, a[i][k]-a[i][j]*a[j][k])**2
               for i, j, k in product(range(d), repeat=3))


def signed_group(d, u, b, c, v, w):
    """Use the actual group product and both translations on the two-element H."""
    a = [[((u, b), (c, v))[i != 0][j != 0] for j in range(d)] for i in range(d)]
    group = list(product(product((-1, 1), repeat=d), range(d)))

    def times(g, h):
        s, r = g
        t, p = h
        return tuple(s[i]*t[i-r] for i in range(d)), (r+p) % d

    def label(g):
        s, r = g
        return tuple(s[i]*a[i][i-r] for i in range(d))

    vals = {g: label(g) for g in group}
    coeff = [[[min(1, a[i][k]/(a[i][j]*a[j][k])) if a[i][j]*a[j][k]
               else 1 for k in range(d)] for j in range(d)] for i in range(d)]
    energy = sum(sum(x*x for x in xs) for xs in vals.values()) / len(group)
    f = Q(0)
    for g, h in product(group, repeat=2):
        target = vals[times(g, h)]
        for i in range(d):
            j = i-g[1]
            k = (j-h[1]) % d
            actual = vals[g][i]*vals[h][j]*coeff[i][j][k]
            f += (target[i]-actual)**2
    f /= len(group)**2

    flip = ((-1,)+(1,)*(d-1), 0)
    left = right = Q(0)
    for g in group:
        for x, y, z in zip(vals[g], vals[times(flip, g)], vals[times(g, flip)]):
            left += x*y
            right += x*z
    price = (energy-(w*left+(1-w)*right)/len(group))/2
    assert (energy/d, f, price) == cost(d, u, b, c, v, w)
    return f, price


def rectangles():
    # Squaring the Cauchy bound would introduce irrational cross terms.
    # Check each lower bound (sqrt(x)-sqrt(y))_+^2 <= e without square roots.
    rnd = Random(5717239)
    for d in range(2, 9):
        for _ in range(40):
            a = [[Q(rnd.randrange(13), 8) for j in range(d)] for i in range(d)]
            blocks = [[0], list(range(1, d))]
            terms = 0
            for I, J, K in product(blocks, repeat=3):
                e = sum(max(0, a[i][k]-a[i][j]*a[j][k])**2
                        for i, j, k in product(I, J, K))
                x = len(J)*sum(a[i][k]**2 for i in I for k in K)
                y = (sum(a[i][j]**2 for i in I for j in J) *
                     sum(a[j][k]**2 for j in J for k in K))/len(J)
                assert x <= y or x+y <= e or (x+y-e)**2 <= 4*x*y
                terms += e
            assert terms == defects(a)


def one_side():
    for d in (5, 9, 27, 81):
        ell = Q(1, d**13)
        r = Q(d**4+d-1, d**5)
        for split in (Q(0), Q(1, 2), Q(1)):
            q = split*(r-ell)/(1-ell)
            assert 0 <= q < Q(1, 4)
            assert r-ell+ell*q-q == (1-split)*(r-ell)
            assert abs(d*(r-ell)-1) < Q(1, d**2)
            assert abs(d*q-split) < Q(1, d**2)


if __name__ == "__main__":
    u, b, c, v, w = [Q(k, 10000) for k in (9041, 12197, 7292, 9838, 2577)]
    f, price = signed_group(5, u, b, c, v, w)
    assert f < Q(1, 100) and price < Q(786, 1000)
    z = Q(787, 1000)
    assert 4*w*(1-w)*Q(9, 10)**2 > z*z
    assert (2*z-1+Q(1, 5))**2 < Q(3, 5)  # z < (1+sqrt(.6))² / 4
    print("order 160, pairs 25600, defect squared", f, "weighted mass", price)
    for d in (2, 3):
        for weight in (Q(0), Q(1, 2), Q(1)):
            signed_group(d, Q(1), Q(3), Q(1, 3), Q(1), weight)
            signed_group(d, Q(0), Q(1, 2), Q(0), Q(2), weight)
    rectangles()
    one_side()
    print("13 group checks, 280 rectangle comparisons, 12 one-sided substitutions")
