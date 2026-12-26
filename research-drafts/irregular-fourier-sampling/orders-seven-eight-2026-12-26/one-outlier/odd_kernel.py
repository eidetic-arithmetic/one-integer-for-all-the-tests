"""Verify the one-outlier projection inequalities for m=9,...,66."""

from math import comb, factorial
from pathlib import Path
import json
import sys
from odd_scalar import verify_bracket, verify_reference
from flint import arb, arb_poly, ctx, fmpq

ctx.prec = 256
EPS = arb("1e-19")


def setup(m, seed):
    global M, P, K_DEG, L_DEG, ALPHA, BETA, EVEN, UPPER, TLO, THI, PI
    M = m
    P = arb(M) + arb(1) / 2
    K_DEG = m + 60
    ctx.prec = 256 + 12 * m if m <= 26 else 512 + 24 * m
    ALPHA, BETA, EVEN, UPPER = [arb(x, "1e-7") for x in seed]
    PI = arb.pi()
    assert arb(m - 1) < (arb(m * m) - arb(1) / 4).sqrt()
    assert arb(m - 1) < ((arb(m) - arb(1) / 2) ** 2 - arb(1) / 4).sqrt()
    verify_bracket(arb(m), arb(m - 1), ALPHA, 1)
    verify_bracket(arb(m), ALPHA.upper(), BETA, -1)
    verify_bracket(arb(m) - arb(1) / 2, arb(m - 1), EVEN, 1)
    assert EVEN < UPPER and UPPER < EVEN + PI
    verify_reference(m, UPPER)
    target = arb(2) ** (-ctx.prec // 2 if m <= 26 else -ctx.prec + 128)
    for _ in range(15):
        middle = ALPHA.mid()
        derivative = (ALPHA.bessel_j(arb(m - 1)) - ALPHA.bessel_j(arb(m + 1))) / 2
        assert not derivative.contains(0)
        ALPHA = ALPHA.intersection(middle - middle.bessel_j(arb(m)) / derivative)
        if ALPHA.rad() < target:
            break
    assert ALPHA.rad() < target
    TLO, THI = ALPHA.lower(), UPPER.upper()
    term = arb(1) / m
    for l in range(1, 1000):
        term *= THI / (m + l)
        ratio = THI * (l + 1) / (l * (m + l + 1))
        if (
            ratio < arb(".9")
            and term / (1 - ratio) < arb("1e-28")
            and term * l / THI / (1 - ratio) < arb("1e-28")
        ):
            L_DEG = l - 1
            break
    else:
        raise ArithmeticError(m)


def box(center, radius):
    return arb(center, radius)


def centered(v):
    return v.mid(), v.rad()


def widen(v, error):
    return v + arb(0, error.upper())


def upper_norm(v):
    return (v.upper() + EPS).sqrt().upper()


def ratio_tail(last, ratio):
    assert ratio < 1
    return abs(last) * ratio / (1 - ratio)


def integrate(poly):
    return poly.left_shift(2 * M - 1).integral()(arb(1))


def inner(a, b):
    return integrate(a * b)


def transform_coefficients():
    terms = [arb(1)]
    for k in range(1, K_DEG + 1):
        terms.append(terms[-1] * (-(ALPHA**2)) / (4 * k * (M + k)))
    raw_tail = ratio_tail(terms[-1], ALPHA**2 / (4 * (K_DEG + 1) * (M + K_DEG + 1)))
    raw = arb_poly([arb(0)] + [v for term in terms for v in (term, arb(0))][:-1])
    scale = inner(raw, raw).sqrt()
    assert raw_tail / scale < arb("1e-42")
    assert raw_tail * sum(abs(v) for v in terms) / (scale * scale) < arb("1e-37")
    terms = [term / scale for term in terms]
    normalized = raw * (1 / scale)
    raw_q = arb_poly([v for t in terms for v in (t, arb(0))][:-1])
    support_moments = [
        sum((a / (2 * k + j + 1) for k, a in enumerate(terms)), arb(0))
        for j in range(L_DEG + 1)
    ]
    forward = []
    adjoint = []
    resolvent = []
    for l in range(L_DEG + 1):
        f = [arb(0)] * (2 * K_DEG + l + 2)
        g = [arb(0)] * (2 * K_DEG + l + 2)
        rr = [arb(0)] * (2 * K_DEG + l + 3)
        for j in range(l + 1):
            g[l - j] = support_moments[j] * fmpq(
                (-1) ** (l - j) * comb(l, j), factorial(l)
            )
        for k, term in enumerate(terms):
            a = 2 * M + 1 + 2 * k
            f[2 * k + l + 1] = term * fmpq(factorial(a - 1), factorial(a + l))
            g[2 * k + l + 1] = term * fmpq(
                (-1) ** (l + 1) * factorial(2 * k), factorial(2 * k + l + 1)
            )
            rr[2 * k + l + 2] = term * fmpq(factorial(a), factorial(a + l + 1))
        forward.append(arb_poly(f))
        adjoint.append(arb_poly(g))
        resolvent.append(inner(normalized, arb_poly(rr)))
    return normalized, raw_q, forward, adjoint, resolvent


def scalar_coefficients(vs, phi):
    return [inner(v, phi) for v in vs]


def truncate_unit_power(vs, start, parity, offset=0):
    # (i*x)^l with its real sign, then remove a common power x^offset.
    out = [arb(0)] * (len(vs) - offset)
    for l in range(start, len(vs), 2):
        out[l - offset] = vs[l] * (-1) ** ((l - parity) // 2)
    return arb_poly(out)


class Gram:
    def __init__(self, qs, phi, vectors, phase):
        q = qs - inner(qs, phi) * phi
        proj = [v - inner(v, phi) * phi for v in vectors]
        N = len(proj)
        h2 = [arb(0)] * (2 * N - 1)
        dh2 = [arb(0)] * (2 * N - 3)
        cross = [arb(0)] * N
        self.phase = phase
        for i in range(N):
            if i % 2:
                cross[i] = phase ** (i + 1) * (-1) ** ((i - 1) // 2) * inner(q, proj[i])
            for j in range(i, N, 2):
                g = (
                    inner(proj[i], proj[j])
                    * ((-1) ** ((j - i) // 2))
                    * (1 if i == j else 2)
                )
                h2[i + j] += g
                if i and j:
                    dh2[i + j - 2] += i * j * g
        self.h2 = arb_poly(h2)
        self.dh2 = arb_poly(dh2)
        self.cross = arb_poly(cross)
        self.dh2mix = self.h2.derivative()
        self.dcross = self.cross.derivative()
        self.q2 = inner(q, q)

    def hnorm(self, x):
        return upper_norm(self.h2(x))

    def combination(self, x, T):
        a = T * T - x * x
        # cross is Re <i*phase*Q,K>; derivative uses the same phase.
        return upper_norm(
            self.q2
            + 4 * x * x * self.h2(x)
            + a * a * self.dh2(x)
            - 4 * x * self.cross(x)
            + 2 * a * (self.dcross(x) - x * self.dh2mix(x))
        )


def certify():
    phi, q, forward, adjoint, resolvent = transform_coefficients()
    scalar = scalar_coefficients(forward, phi)
    r0 = scalar[0]
    Q = inner(q, phi)
    assert r0 > arb("1e-3") and Q > arb("0.5") and resolvent[0] > arb("1e-3")
    r2 = -truncate_unit_power(scalar, 2, 0, 2) * (1 / r0)
    j = truncate_unit_power(scalar, 1, 1, 1) * (1 / Q)
    rr = truncate_unit_power(resolvent, 0, 0) * (1 / resolvent[0])
    fp = Gram(q, phi, forward, 1)
    ap = Gram(q, phi, adjoint, -1)
    P0 = THI * THI / P * ap.hnorm(arb(0))
    P1 = THI * THI / P * fp.hnorm(arb(0))
    assert 1 < TLO < THI and THI < 80 and P < 70 and L_DEG >= 3
    aB = UPPER**2 / P * widen(r0, EPS)
    amin = ALPHA**2 / P * widen(r0, EPS)
    hmin = ALPHA / P * widen(Q, EPS)
    kappa = 1 - widen(r0, EPS)
    assert kappa > 0 and amin > 0 and hmin > 0
    b = UPPER**2 / (P * M)
    R = P / (BETA**2 - UPPER**2)
    W0 = (UPPER**2 - ALPHA**2) / P
    gamma = (BETA**2 - ALPHA**2) / P
    c0 = (M / P) / (2 * (1 + (1 - P * (P - 1) / UPPER**2).sqrt()))
    flux = (UPPER / P) * (UPPER / (2 * M)) * upper_norm(fp.q2)
    L_B = b * (UPPER / (M + 1) + (M + 1) / UPPER)
    # Uniform Lipschitz enclosure for the two endpoint choices in T.
    nsteps = 500
    step = THI / nsteps
    lip = 2 / arb(M) + 6 * THI / (M * (M + 1)) + 2 * THI**2 / (M * (M + 1) * (M + 2))
    U2 = U3 = flux_k = arb(0)
    for idx in range(nsteps + 1):
        x = step * idx
        low = max(TLO, x.lower())
        U2 = max(U2, ap.combination(x, low), ap.combination(x, THI))
        U3 = max(U3, fp.combination(x, low), fp.combination(x, THI))
        flux_k = max(flux_k, fp.hnorm(x))
    U2 = THI / P * (U2 + lip * step / 2)
    U3 = THI / P * (U3 + lip * step / 2)
    flux += THI**2 / P * (flux_k + step / (2 * M * (M + 1)))
    # The cubic self-consistency bound is monotone in d.
    lo, hi = arb(0), arb(1)
    assert hi > R * flux / c0 * (W0 - gamma * hi * hi / (1 + hi * hi))
    for _ in range(40):
        mid = (lo + hi) / 2
        if mid > R * flux / c0 * (W0 - gamma * mid * mid / (1 + mid * mid)):
            hi = mid
        else:
            lo = mid
    d = hi
    d0 = R * P1
    q0 = ((UPPER**2 - ALPHA**2 + UPPER**2 * d0 * d0) / (P * (P - 1))).sqrt()
    Eface = U3 + (UPPER / P) * q0 + L_B * d0
    erate = U2 * d + P0 * R * Eface
    drate = P0 * d * P / UPPER**2 + P0 * R * (d0 + P / UPPER**2 * (P1 + b * d0))

    # Use q(c) = max(1-c, 1/16). The paper bounds K analytically
    # for 15/16 <= c <= 1. The two slope inequalities and overshoot
    # check below apply on the full interval, including its endpoints.
    def point(poly, start, x, rad):
        return widen(poly(x), (start + EPS) * rad + EPS)

    domain = [(fmpq(0), fmpq(1), TLO, THI, 0)]
    while domain:
        ulo, uhi, tlo, thi, depth = domain.pop()
        u = box(arb(ulo + uhi) / 2, arb(uhi - ulo) / 2)
        T = box((tlo + thi) / 2, (thi - tlo) / 2)
        xh, xr = centered(u * T)
        R2 = point(r2, scalar[3] / r0, xh, xr)
        J = point(j, scalar[2] / Q, xh, xr)
        Rratio = 1 - u * u * T * T * R2
        C_loss_over_u = u * (1 + (1 - u * u) * T * T * R2)
        D_over_u = 1 + (1 - u * u) * T * T * J
        qr = 1 - u
        overshoot = 1 + (1 + u) * (Rratio / 16 - u * T * T * J)
        loss = (1 + u) * u * T * T * R2
        q_cert = -u - (1 - u * u) * u * T * T * R2 + (1 + u) * T * T * J
        if ulo >= fmpq(3, 4):
            Rr = point(rr, resolvent[1] / resolvent[0], xh, xr)
            q_cert = (1 + u) * Rratio + 1 / (2 * u) - (1 + u) ** 2 * Rr / (2 * u)
        bcert = D_over_u - qr * C_loss_over_u
        if bcert > 0:
            Aval = max(arb(1), ((1 + C_loss_over_u) / bcert).upper())
            kval = (Aval * Aval + (1 + Aval * qr) ** 2).upper()
        else:
            kval = arb(100)
        if loss < 1 and q_cert > 0 and overshoot > 0 and kval < arb("2.45") ** 2:
            continue
        if depth >= 30:
            raise AssertionError(
                (ulo, uhi, tlo, thi, loss, q_cert, overshoot, bcert, kval)
            )
        if (depth % 2) == 0:
            midway = (ulo + uhi) / 2
            domain.extend(
                [(ulo, midway, tlo, thi, depth + 1), (midway, uhi, tlo, thi, depth + 1)]
            )
        else:
            midway = (tlo + thi) / 2
            domain.extend(
                [(ulo, uhi, tlo, midway, depth + 1), (ulo, uhi, midway, thi, depth + 1)]
            )
    final = (
        arb("2.45")
        * max(erate.upper(), (drate * aB / kappa).upper())
        / min(amin.lower(), hmin.lower())
    )
    print("m", M, "upper bound", final.upper().str(14), flush=True)
    assert final < 1


if __name__ == "__main__":
    inputs = json.loads(Path(__file__).with_name("odd_brackets.json").read_text())
    first, last = map(int, sys.argv[1:3]) if len(sys.argv) > 1 else (9, 66)
    assert 9 <= first <= last <= 66
    for m in range(first, last + 1):
        setup(m, inputs[str(m)])
        certify()
