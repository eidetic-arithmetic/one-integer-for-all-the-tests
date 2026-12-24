"""Mathematics-only extraction of the original checker at f68358f893.
Transcript, packet and experiment bookkeeping excluded. Exact defect and
floating point numerical checks are retained; see README.md for provenance.
"""
from fractions import Fraction as F
from math import gamma, pi, sqrt

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.linalg import eigh

from join import analyze, parse


def check_point_defect():
    text = "1 2\n2 -1\n/\n-1 2\n-2 -1\n"
    for c in (2, 3):
        tails = parse(text.replace("1 2", f"1 {c}"))
        roots, p, jumps, q = analyze(*tails)
        assert roots == [-2, -1, 1, 2] and p == [4, 0, -5, 0, 1]
        assert jumps == [0, 4-2*c, 0, 16-2*c]
        assert q == ([12] if c == 2 else [20, 0, -2])
    assert analyze(*parse("/\n0 0 1 0 1/6"))[-1] == [1, 0, 1]
    for n in range(1, 8):
        from math import factorial
        tails = parse("1 1\n/\n0 " + " ".join(f"1/{factorial(i)}" for i in range(n+1)))
        assert analyze(*tails)[-1] == [-1]
    # Cancel within each formula first, keeping the repeated rate zero.
    tails = parse("1 1\n1 -1\n0 1\n/\n0 1 1")
    assert analyze(*tails) == ([0, 0], [0, 0, 1], [0, 1], [1])
    # A shared e^x gives a *common factor* in P and Q. Cancelling it
    # would turn the invisible density e^u into a false three-value test.
    tails = parse("1 1\n/\n1 1\n0 0 1")
    assert analyze(*tails) == ([0, 0, 1], [0, 0, -1, 1], [0, 1, 0], [-1, 1])
    print("Point defect identities checked.")


def changed_kernel():
    # For q=e^(r u) on (0,L), the e^(r t) coefficient cancels exactly.
    assert sum(-F(2*k*c, 10-k*k) for k, c in [(1, 3), (2, -1)]) == 0
    r = sqrt(10)
    for L in (.25, 1., 4.):
        # Normalize q by exp(-rL). Compare direct integration on the
        # closed interval with signed exterior atoms, then split the signs.
        left = np.array([-1., -2.])
        right = L-left
        modes = np.arange(1, 3)
        A = np.exp(np.outer(modes, left))
        w = np.r_[np.linalg.solve(A, -np.exp(-r*L)/(r+modes)),
                  np.linalg.solve(A, 1/(r-modes))]
        outside = np.r_[left, right]

        def kernel(t):
            x = np.exp(-abs(t))
            return 3*x-x*x

        for t in np.linspace(0, L, 65):
            y = quad(lambda u: np.exp(r*(u-L))*kernel(t-u), 0, L, points=[t])[0]
            values = kernel(t-outside)
            assert abs(y + values @ (-w).clip(0) - values @ w.clip(0)) < 2e-12
        z = np.exp((L/4)*np.array([-2., -1., 1., 2.]))
        times = np.linspace(0, L, 5)
        weights = np.polynomial.polynomial.polyfromroots(z)
        u = np.linspace(-L/2, 1.5*L, 513)
        x = np.exp(-abs(u[:, None]-times))
        for c in (2, 3):
            contrast = (c*x-x*x) @ weights
            assert abs(contrast[(u <= 0) | (u >= L)]).max() < 1e-11
            inside = contrast[(u > 0) & (u < L)]
            if c == 2:
                assert inside.min() > 0
            else:
                assert inside.min() < 0 < inside.max()
    print("Three full-curve pairs checked at 195 locations, including endpoints.")


def mesh(n, graded=True):
    x = np.linspace(0., pi, n+1)
    if not graded:
        return x
    dense = np.linspace(0., pi, 65537)
    cdf = cumulative_trapezoid(np.sin(dense)**(2/3), dense, initial=0.)
    u = np.interp(np.linspace(0., cdf[-1], n+1), cdf, dense)
    return (u+pi-u[::-1])/2


def critical_constant():
    area = sqrt(pi)*gamma(5/6)/gamma(4/3)
    print("Asymptotic constants, uniform and graded", sqrt(pi**3/24), sqrt(area**3/12))
    for n in (6, 12, 24, 48, 96):
        output = []
        for graded in (False, True):
            h = np.diff(mesh(n, graded))
            r = 1/h
            stiffness = np.diag(r[:-1]+r[1:])-np.diag(r[1:-1], 1)-np.diag(r[1:-1], -1)
            mass = (2*np.diag(h[:-1]+h[1:])+np.diag(h[1:-1], 1)+np.diag(h[1:-1], -1))/6
            lam = eigh(stiffness, mass, subset_by_index=[0, 0], eigvals_only=True)[0]
            output.append(n*sqrt(pi*(sqrt(lam)-1)))
        assert output[0] > output[1] > sqrt(area**3/12)-1e-6
        print(f"{n:3} spans: {output[0]:.6f} and {output[1]:.6f}")
    assert abs(output[1]-sqrt(area**3/12)) < .003


if __name__ == "__main__":
    check_point_defect()
    changed_kernel()
    critical_constant()
