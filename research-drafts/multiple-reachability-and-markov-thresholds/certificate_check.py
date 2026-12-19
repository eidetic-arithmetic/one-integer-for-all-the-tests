"""Independently check a rational threshold result.

Usage: python3 certificate_check.py INPUT.json RESULT.json

This script never calls the solver. It advances an integer matrix, tests
recurrences by residuals and a Hankel determinant, counts roots by exact
polynomial arithmetic, and proves optimality by strict elimination. The
last test may be expensive on large lists of individually possible times.
"""

import argparse
from decimal import Decimal
from fractions import Fraction as Q
from itertools import combinations, groupby
import json
from math import gcd, lcm
from pathlib import Path
import re

from sympy import Poly, Rational, symbols


def require(ok, what):
    if not ok:
        raise ValueError(f"Invalid certificate or input. Check {what}.")


def fraction(x):
    if type(x) is int:
        return Q(x)
    require(isinstance(x, str), "rational representation")
    s = x.strip()
    if re.fullmatch(r"[+-]?[0-9]+(?:/[0-9]+)?", s):
        a, _, b = s.partition("/")
        return Q(int(Decimal(a)), int(Decimal(b or "1")))
    return Q(s)


def integral(row):
    scale = lcm(*(x.denominator for x in row))
    return [int(x * scale) for x in row], scale


def real_spectrum(M):
    """Reconstruct the characteristic polynomial from traces of integer powers."""
    n = len(M)
    scale = lcm(*(x.denominator for row in M for x in row))
    mat = [[int(x * scale) for x in row] for row in M]
    columns = list(zip(*mat))
    power = mat
    coeff, traces = [1], [0]
    for k in range(1, n + 1):
        traces.append(sum(power[i][i] for i in range(n)))
        # Newton's identities for the monic characteristic polynomial.
        numerator = -sum(coeff[k-j] * traces[j] for j in range(1, k+1))
        require(numerator % k == 0, "characteristic coefficients")
        coeff.append(numerator // k)
        if k < n:
            power = [[sum(x*y for x, y in zip(row, col)) for col in columns]
                     for row in power]
    p = Poly.from_list(coeff, symbols("x"), domain="ZZ").sqf_part()
    return p.count_roots() == p.degree()


def scaled_scores(M, obs, b, vertex, count):
    """Advance integer numerators using one common matrix denominator."""
    den = lcm(*(x.denominator for row in M for x in row))
    mat = [[int(x * den) for x in row] for row in M]
    v, scale = integral(vertex)
    h, hd = integral(obs)
    scores = []
    for _ in range(count):
        scores.append(Q(sum(a * x for a, x in zip(h, v)), hd * scale) - b)
        v = [sum(a * x for a, x in zip(row, v)) for row in mat]
        scale *= den
    return scores


def full_rank(values, d):
    """Nonsingularity of the d by d Hankel matrix over the rationals."""
    table = [values[i:i+d] for i in range(d)]
    for k in range(d):
        pivot = next((i for i in range(k, d) if table[i][k]), None)
        if pivot is None:
            return False
        table[k], table[pivot] = table[pivot], table[k]
        for i in range(k+1, d):
            if table[i][k]:
                factor = table[i][k] / table[k][k]
                for j in range(k, d):
                    table[i][j] -= factor * table[k][j]
    return True


def check_roots(coeff, bounds):
    """Count roots of each exact-multiplicity factor on disjoint intervals."""
    d = len(coeff) - 1
    require(len(bounds) == d and coeff[0] == 1 and coeff[-1] != 0,
            "degree, leading term, and nonzero roots")
    if d == 0:
        return
    p = Poly.from_list([Rational(c.numerator, c.denominator) for c in coeff],
                       symbols("x"), domain="QQ")
    factors = {m: f for f, m in p.sqf_list()[1]}
    last = Q(0)
    for (lo, hi), group in groupby(bounds):
        mult = len(list(group))
        require(last <= lo <= hi and hi > 0 and mult in factors,
                "positive isolated root order and multiplicity")
        f = factors[mult]
        a, b = Rational(lo.numerator, lo.denominator), Rational(hi.numerator, hi.denominator)
        if a == b:
            require(f.eval(a) == 0, "rational root")
        else:
            # Only an interior root counts. Distinct isolators may share an endpoint.
            inside = f.count_roots(a, b) - int(f.eval(a) == 0) - int(f.eval(b) == 0)
            require(inside == 1, "Sturm root count")
        last = hi


def read_pairs(rows):
    require(isinstance(rows, list) and
            all(isinstance(row, list) and len(row) == 2 for row in rows), "interval pairs")
    return [(fraction(a), fraction(b)) for a, b in rows]


def time_list(times):
    return isinstance(times, list) and all(type(t) is int and t >= 0 for t in times)


def check_parity(scores, aug, parity, audit):
    require(type(audit["parity"]) is int and audit["parity"] == parity, "parity")
    t = audit["first_tail_time"]
    require(type(t) is int and t % 2 == parity and t // 2 >= aug, "cutoff")
    start = t // 2
    values = scores[parity::2]
    require(time_list(audit["positive_prefix"]) and audit["positive_prefix"] ==
            [2*i + parity for i in range(start) if values[i] > 0], "positive prefix")
    require(isinstance(audit["minimal_polynomial"], list), "polynomial representation")
    coeff = [fraction(c) for c in audit["minimal_polynomial"]]
    degree = len(coeff) - 1
    require(0 <= degree <= aug, "recurrence length")
    roots = read_pairs(audit["root_intervals"])
    check_roots(coeff, roots)
    # The residual of the shifted sequence satisfies the augmented
    # characteristic equation, so aug consecutive zeros suffice.
    for i in range(aug, 2 * aug):
        require(sum(c * values[i + degree - j] for j, c in enumerate(coeff)) == 0,
                "recurrence residual")
    require(full_rank(values[aug:], degree), "minimal recurrence order")
    sign = audit["tail_sign"]
    require(type(sign) is int, "integer sign")
    layers = read_pairs(audit["layer_intervals"])
    if degree == 0:
        require(sign == 0 and not layers, "zero tail")
        return
    require(sign in (-1, 1) and len(layers) == degree, "tail sign and layer count")
    lo = hi = values[start:start+degree]
    for (a, b), (lower, upper) in zip(roots, layers):
        require((lower, upper) == (lo[0], hi[0]), "difference enclosure")
        require(lower > 0 if sign > 0 else upper < 0, "strict layer sign")
        # Here 0 <= a <= b, so interval multiplication is monotone in
        # the second operand. The lower and upper bounds use opposite ends.
        new_lo = [x - max(a*y, b*y) for x, y in zip(lo[1:], hi[:-1])]
        new_hi = [x - min(a*y, b*y) for x, y in zip(hi[1:], lo[:-1])]
        lo, hi = new_lo, new_hi


def primitive(row):
    nums, _ = integral(row)
    common = gcd(*nums) or 1
    return tuple(x // common for x in nums)


def jointly_possible(rows, width):
    """Strict Fourier–Motzkin elimination on homogeneous weight inequalities.

    A feasible strict schedule can be perturbed to give all vertices
    positive weights. Any such vector may be normalized by its sum.
    """
    constraints = {primitive(row) for row in rows}
    constraints.update(tuple(int(i == j) for i in range(width)) for j in range(width))
    while constraints:
        if any(all(x <= 0 for x in row) for row in constraints):
            return False
        plus = [r for r in constraints if r[-1] > 0]
        minus = [r for r in constraints if r[-1] < 0]
        next_rows = {r[:-1] for r in constraints if r[-1] == 0}
        for p in plus:
            for n in minus:
                next_rows.add(primitive([p[-1]*y - n[-1]*x for x, y in zip(p[:-1], n[:-1])]))
        constraints = next_rows
    return True


def check(data, result):
    require(isinstance(data, dict) and isinstance(result, dict), "JSON objects")
    require(isinstance(data["observation"], list) and
            all(isinstance(data[key], list) and all(isinstance(r, list) for r in data[key])
                for key in ("matrix", "vertices")), "matrix, row, and vertex lists")
    M = [[fraction(x) for x in row] for row in data["matrix"]]
    h = [fraction(x) for x in data["observation"]]
    b = fraction(data["threshold"])
    vertices = [[fraction(x) for x in v] for v in data["vertices"]]
    m = data["visits"]
    n, width = len(M), len(vertices)
    require(n and len(h) == n and all(len(row) == n for row in M), "dimensions")
    require(all(min(col) >= 0 and sum(col) == 1 for col in zip(*M)), "stochastic matrix")
    require(all(len(v) == n and min(v) >= 0 and sum(v) == 1 for v in vertices), "vertices")
    require(type(m) is int and m > 0, "visit count")
    require(real_spectrum(M), "real spectrum")
    require(type(result["feasible"]) is bool, "decision type")
    if not vertices:
        require(type(result["maximum"]) is int and
                result == {"feasible": False, "maximum": 0, "last_possible": None},
                "empty input")
        return
    aug = n + 1
    if result["maximum"] == "unbounded":
        i, t = result["witness_vertex"], result["first"]
        require(type(i) is int and 0 <= i < width and type(t) is int and t >= 0,
                "progression witness")
        cert = result["certificate"]
        require(type(result["step"]) is int and type(result["count"]) is int
                and result["feasible"] and result["last_possible"] == "unbounded"
                and cert["tail_sign"] == 1 and result["step"] == 2
                and result["count"] == m and cert["first_tail_time"] == t, "progression")
        scores = scaled_scores(M, h, b, vertices[i], max(6*aug, t + 2*aug))
        check_parity(scores, aug, t % 2, cert)
        return

    audits = result["vertex_certificates"]
    require(isinstance(audits, list) and len(audits) == 2 * width,
            "one pair of certificates per vertex")
    require(all(type(a["first_tail_time"]) is int and a["first_tail_time"] >= 0
                for a in audits), "cutoffs")
    stop = max(a["first_tail_time"] for a in audits)
    scores = [scaled_scores(M, h, b, v, max(6*aug, stop + 2*aug)) for v in vertices]
    for i in range(width):
        for j in (0, 1):
            a = audits[2*i + j]
            require(a["tail_sign"] <= 0, "finite tail")
            check_parity(scores[i], aug, j, a)
    rows = {t: [s[t] for s in scores] for t in range(stop) if any(s[t] > 0 for s in scores)}
    last = max(rows, default=None)
    require(type(last) is type(result["last_possible"]) and last == result["last_possible"],
            "last possible time")
    require(isinstance(result["witness_weights"], list), "weight list")
    weights = [fraction(x) for x in result["witness_weights"]]
    require(len(weights) == width and min(weights) >= 0 and sum(weights) == 1, "weights")
    times = [n for n, row in rows.items() if sum(x*w for x, w in zip(row, weights)) > 0]
    require(time_list(result["witness_times"]) and type(result["maximum"]) is int
            and times == result["witness_times"] and len(times) == result["maximum"]
            and result["feasible"] == (len(times) >= m), "common witness")
    for subset in combinations(rows, len(times)+1):
        require(not jointly_possible([rows[t] for t in subset], width), "maximum cardinality")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("result", type=Path)
    args = parser.parse_args()
    try:
        check(json.loads(args.input.read_text()), json.loads(args.result.read_text()))
    except (KeyError, ValueError, ZeroDivisionError, TypeError, IndexError) as exc:
        parser.error(str(exc))
    print("The recurrence, tail signs, and reported visit result agree.")


if __name__ == "__main__":
    main()
