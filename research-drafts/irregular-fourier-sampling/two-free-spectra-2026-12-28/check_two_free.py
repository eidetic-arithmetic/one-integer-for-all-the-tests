"""Exact scalar inequalities for two-free-disks.md. Run with Python 3."""
from fractions import Fraction as Q


def minus_log(x):
    """Enclose -log(x) by the atanh series with a geometric tail."""
    assert 0 < x <= 1
    v = (1 - x) / (1 + x)
    terms = 100
    lo = 2 * sum(v ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    hi = lo + 2 * v ** (2 * terms + 1) / ((2 * terms + 1) * (1 - v * v))
    return lo, hi


def check():
    a, b = Q(".27"), Q(".39")
    M, V = map(Q, (".104", ".159"))
    nodes = [Q(i,1000) for i in (164,168,175,186,202,227,268,344,529)]
    d0, d1 = nodes[0], nodes[-1]

    for R, h, radius, bound, lip, extension in [
        (b, Q(".093"), Q(".541"), Q(".134"), Q(".302"), Q("1.15")),
        (a, Q(".135"), Q(".781"), Q(".093"), Q(".145"), Q("1.6"))
    ]:
        assert 2 * (a + b - R) < radius and 2 * R * (extension + h) < 1
        gap = 1 - 2 * R * (radius + h)
        assert R * minus_log(gap)[1] / 2 < bound
        assert R * R / gap < lip < 1
    assert b * minus_log(1 - 2 * b * Q("1.093"))[1] / 2 < Q(".374")

    def series(z):
        return (z+z*z)/2 + 3*(z**3+z**4)/8 + 5*z**5/(16*(1-z))

    for i, value in enumerate(nodes):
        t = Q(i,8)
        err = 2*b*b*(series(2*b*(t+Q(".093"))) - series(2*b*t))
        # 2 b^2 / (sqrt(u) (1+sqrt(u))) < value - err
        u = 1-4*b*b*t*t
        assert value > err and u > 0
        assert max(0, 2*b*b/(value-err)-u)**2 < u
    # (1 - sqrt(1 - 2a))^2 < M
    assert (2 - 2 * a - M) ** 2 < 4 * (1 - 2 * a)
    assert a * a / (1 - 2 * a) < V
    assert 1 + M + Q(".374") < Q("1.6") and M + Q(".374") < Q(".5")
    assert 1/(2*Q(".391"))-Q(".093") > Q("1.18")
    assert Q(".391")+b == Q(".781")
    assert d1 + (3 - 2*a) * V < Q(".921")

    assert a > Q(1, 4) and 0 < d0 < d1
    for u, margin in [(Q(0), Q(".022")), (Q(1,4), Q(".064"))]:
        # Integral of twice (v-u) times the linear interpolant.
        cost = sum(((Q(i,8)-u)*(nodes[i]+nodes[i+1])
                    +(nodes[i]+2*nodes[i+1])/24)/8 for i in range(int(8*u),8))
        lower = minus_log(u*u+a*a)[0]-2*(1-u)*(1+M)-M-cost
        assert lower > margin
    assert 1 - 2 * M > 3 * V and Q(1, 4) > 2 * M
    k, j = 1 - M, 1 - 2 * M + V
    assert 2 * k * k - j - d1 > 0 and j > 0
    h = Q(3, 4)
    assert minus_log(1 - 2 * k * h + j * h * h)[0] - 2*k*h - d1*h*h > Q(".014")
    assert 4 * a * b == Q(".4212")
    print("All projection, contour, and radial margins verified exactly.")


if __name__ == "__main__":
    check()
