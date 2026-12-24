"""Recover the near-critical reading locations and weights.

Construct on a half mesh and reflect. With --delta and --readings print
the finite prescription. These are floating-point diagnostics, not certified
weights for use with unbounded exterior mass. Use exact moments in the proof.
"""
import argparse
from math import gamma, pi, sqrt

import numpy as np
from scipy.interpolate import PPoly

from check import mesh

AREA = sqrt(pi)*gamma(5/6)/gamma(4/3)
COST2 = AREA**3/12


def integrate(nodes, f):
    """g(0)=g'(0)=0, g'' interpolates f_i-g_i, integrated exactly per span."""
    g = np.zeros_like(nodes)
    slope = np.zeros_like(g)
    for j, h in enumerate(np.diff(nodes)):
        z = f[j]-g[j]
        g[j+1] = (g[j]+h*slope[j]+h*h*(2*z+f[j+1])/6)/(1+h*h/6)
        slope[j+1] = slope[j] + h*(z+f[j+1]-g[j+1])/2
    return g, slope


def construct(delta, readings, margin=pi/4):
    if not 0 < margin < pi/2 or delta <= 0:
        raise ValueError("positive excess length and a margin between 0 and pi/2 required")
    n = 2*((readings-5)//2)
    L = pi+delta
    sigma = 1-COST2/(n*n*delta) if n >= 2 else -1
    cap = sigma*delta
    if sigma <= 0 or 3*cap/4 >= margin:
        raise ValueError("outside the range of this asymptotic construction")
    central = 3*cap/4 + (L-3*cap/2)*mesh(n)[:n//2+1]/pi
    t = np.r_[0., cap/4, central].astype(np.longdouble)
    edge = np.zeros_like(t)
    edge[1] = cap/24
    plateau = np.zeros_like(t)
    j = np.searchsorted(t, margin, side="right")-1
    if j < 3:
        raise ValueError("need a finer mesh for this margin")
    plateau[j:] = 1
    raw = -integrate(t, edge)[1][-1]/integrate(t, plateau)[1][-1]
    if raw <= 0:
        raise ValueError("mesh too coarse to obtain a positive core level")
    f = edge+raw*plateau
    g, slope = integrate(t, f)
    assert abs(slope[-1]) < 1e-12
    assert g.min() >= 0 and slope.min() > -1e-14
    x = np.r_[t, L-t[-2::-1]]
    z = np.r_[f-g, (f-g)[-2::-1]]
    weights = np.diff(np.r_[0., np.diff(z)/np.diff(x), 0.])
    variation = np.abs(weights).sum()
    assert np.max(abs(weights-weights[::-1])) < 2e-11
    assert max(abs(weights @ x**i) for i in range(4)) < 1e-10

    # Check all extrema of each cubic piece and both ends of the core.
    h = np.diff(t)
    dz = np.diff(f-g)/h
    poly = PPoly(np.array([dz/6, (f-g)[:-1]/2, slope[:-1]+dz, f[:-1]]), t)
    interior = poly.derivative().roots(extrapolate=False)
    points = np.r_[t, margin, interior[np.isfinite(interior)]]
    values = poly(points)
    assert min(values) >= -raw*1e-5
    assert min(values[points >= margin]) >= raw*(1-1e-5)
    if delta >= .01:
        # Direct contraction loses digits at small delta. No conditioning
        # of exterior moments is assumed here or in the proof.
        K = np.maximum(0., x[None, :]-points[:, None])
        assert abs((K+K**3/6) @ weights-values).max() < 1e-12
    return x, weights/variation, raw/(2*variation)


def experiment():
    margin = pi/4
    x, w, eta = construct(.05, 23, margin)
    assert len(x) == 23 and abs(np.abs(w).sum()-1) < 1e-12
    assert 1.54e-7 < eta < 1.55e-7
    print(f"23 readings at delta=.05, tolerance {eta:.10g}")
    for c in (1.25, 1.75, 3.):
        limit = (1-COST2/c**2)**3 / (768*np.cos(margin))
        print(f"c={c:g}, predicted scaled tolerance {limit:.10g}")
        for n in (32, 128, 512, 2048):
            delta = (c/n)**2
            x, w, eta = construct(delta, n+5, margin)
            scaled = eta/delta**3
            print(f"{len(x):5d} readings, delta={delta:.6g}, scaled {scaled:.10g}")
        assert abs(scaled/limit-1) < .03


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delta", type=float)
    parser.add_argument("--readings", type=int)
    parser.add_argument("--margin", type=float, default=pi/4)
    args = parser.parse_args()
    if args.delta is None and args.readings is None:
        experiment()
    elif args.delta is None or args.readings is None:
        parser.error("supply --delta and --readings together")
    else:
        x, w, eta = construct(args.delta, args.readings, args.margin)
        print(f"# unit mass on core, tolerance below {eta:.14g}")
        print("location,coefficient")
        for t, v in zip(x, w):
            print(f"{t:.17g},{v:.17g}")
