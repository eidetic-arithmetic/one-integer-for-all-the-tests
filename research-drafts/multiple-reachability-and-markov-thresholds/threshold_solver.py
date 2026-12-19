"""Decide repeated strict thresholds on a rational polytope exactly.

Read a JSON object with a column-stochastic matrix, observation row,
rational threshold, vertex list, and positive integer visit count.
Times start at zero. Supply rationals as integers or strings p/q.
All eigenvalues of the matrix must be real. No horizon is required.
"""
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
import json
import re
import sys

from sympy import Matrix, Poly, Rational, symbols

T = symbols("t")


def rat(x):
    """Read exact rationals, including long decimal integer pairs."""
    if type(x) is int:
        return Rational(x)
    if type(x) is not str:
        raise ValueError("expected an integer or rational string")
    s = x.strip()
    try:
        if re.fullmatch(r"[+-]?[0-9]+(?:/[0-9]+)?", s):
            p, _, q = s.partition("/")
            # Decimal converts plain digit strings exactly, without changing
            # the process-wide limit on conversions of huge Python integers.
            a, b = int(Decimal(p)), int(Decimal(q or "1"))
            if b == 0:
                raise ValueError("zero denominator")
            return Rational(a, b)
        value = Fraction(s)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("invalid rational or zero denominator") from exc
    return Rational(value.numerator, value.denominator)


def as_text(value):
    """Serialize arbitrarily long integer numerators and denominators."""
    a, b = value.as_numer_denom()
    p = str(Decimal(int(a)))
    return p if b == 1 else p + "/" + str(Decimal(int(b)))


def product_interval(x, y):
    endpoints = [a * b for a in x for b in y]
    return min(endpoints), max(endpoints)


def difference_ladder(values, roots):
    row = [(v, v) for v in values]
    certificate = []
    for root in roots:
        certificate.append(row[0])
        products = [product_interval(root, item) for item in row[:-1]]
        row = [(b[0] - a[1], b[1] - a[0]) for a, b in zip(products, row[1:])]
    return certificate


def parity_denominator(step):
    """Return (1-t) det(I-t M²), including the constant threshold."""
    char = step.charpoly(T).all_coeffs()
    return Poly.from_list(char[::-1], T, domain="QQ") * Poly(1 - T, T, domain="QQ")


def minimal_recurrence(values, denominator):
    """Cancel factors of the exact generating function after the zero modes.

    The sequence begins after a full augmented dimension. The characteristic
    denominator times its generating function is a polynomial of degree less
    than the denominator's degree. Its coefficients need just that many
    input values. Reversing the reduced denominator gives the monic recurrence.
    """
    d = denominator.degree()
    if len(values) < d:
        raise ValueError("insufficient samples for the characteristic denominator")
    coeff = denominator.all_coeffs()[::-1]
    num = [sum(coeff[j] * values[i - j] for j in range(i + 1)) for i in range(d)]
    numerator = Poly.from_list(num[::-1], T, domain="QQ")
    reduced = denominator.exquo(denominator.gcd(numerator))
    return Poly.from_list(reduced.all_coeffs()[::-1], T, domain="QQ").monic()


def root_bounds(poly, bits):
    """Isolate positive roots, preserving multiplicity and rational point roots."""
    rational = poly.ground_roots()
    if sum(rational.values()) == poly.degree():
        intervals = [((x, x), m) for x, m in sorted(rational.items())]
    else:
        intervals = poly.intervals(eps=Rational(1, 2**bits))
    roots = [pair for pair, mult in intervals for _ in range(mult)]
    if (len(roots) != poly.degree() or poly.eval(0) == 0
            or any(a < 0 or b <= 0 for a, b in roots)):
        raise ArithmeticError("the parity recurrence must have positive real roots")
    return roots


def parity_signs(M, observation, b, v, j, step=None, denominator=None):
    size = M.rows + 1
    if step is None:
        step = M * M
    if denominator is None:
        denominator = parity_denominator(step)
    current = v if j == 0 else M * v
    values = []

    def extend(count):
        nonlocal current
        while len(values) < count:
            values.append((observation * current)[0] - b)
            current = step * current

    extend(size + denominator.degree())
    recurrence = minimal_recurrence(values[size:], denominator)
    degree = recurrence.degree()
    start, tail = size, 0
    roots, cert = [], []
    if degree:
        # Refine precision geometrically as well as the prefix length. A
        # small root need not force a search through trillions of times.
        count, bits = 1, 8
        checked = 0
        while not tail:
            roots = root_bounds(recurrence, bits)
            extend(size + count + degree - 1)
            for n in range(size + checked, size + count):
                cert = difference_ladder(values[n:n + degree], roots)
                if all(lo > 0 for lo, _ in cert) or all(hi < 0 for _, hi in cert):
                    tail = 1 if cert[0][0] > 0 else -1
                    start = n
                    break
            # When all roots are exact, failed times never need retesting.
            if all(lo == hi for lo, hi in roots):
                checked = count
            count *= 2
            bits *= 2
    return {
        "parity": j,
        "first_tail_time": 2 * start + j,
        "tail_sign": tail,
        "positive_prefix": [2*i + j for i in range(start) if values[i] > 0],
        "minimal_polynomial": [as_text(x) for x in recurrence.all_coeffs()],
        "root_intervals": [[as_text(a), as_text(b)] for a, b in roots],
        "layer_intervals": [[as_text(a), as_text(b)] for a, b in cert],
    }


def maximum_schedule(rows, vertices):
    """Find an optimum without enumerating subsets of visit times."""
    differences = Matrix.hstack(*[v - vertices[0] for v in vertices])
    dimension = differences.rank()
    width = dimension + 1
    best_times = []
    best_weights = [Rational(1)] + [Rational(0)] * (len(vertices) - 1)
    if not rows:
        return best_times, best_weights

    total = [1] * width + [0]
    rhs = Matrix([1] + [0] * width)
    for support in combinations(range(len(vertices)), width):
        points = [vertices[i] for i in support]
        affine = Matrix.hstack(*points).col_join(Matrix.ones(1, width))
        if affine.rank() != width:
            continue
        # For any nonempty feasible schedule, maximizing its common slack
        # on this simplex attains a positive value at a basic solution.
        coordinate_faces = [[int(i == j) for i in range(width)] + [0]
                            for j in range(width)]
        scaled_rows = {n: [row[i] for i in support] for n, row in rows.items()}
        threshold_faces = [row + [-1] for row in scaled_rows.values()]
        for active in combinations(coordinate_faces + threshold_faces, width):
            basis = Matrix([total, *active])
            if basis.det() == 0:
                continue
            solution = basis.inv() * rhs
            weights = solution[:-1]
            if solution[-1] <= 0 or min(weights) < 0:
                continue
            visits = [n for n, row in scaled_rows.items()
                      if sum(a * w for a, w in zip(row, weights)) > 0]
            if len(visits) > len(best_times):
                best_times = visits
                best_weights = [Rational(0)] * len(vertices)
                for i, w in zip(support, weights):
                    best_weights[i] = w
                if len(visits) == len(rows):
                    return best_times, best_weights
    return best_times, best_weights


def parse_input(data):
    """Validate the complete public input format before any matrix operation."""
    required = ("matrix", "observation", "threshold", "vertices", "visits")
    if not isinstance(data, dict) or not all(k in data for k in required):
        raise ValueError("expected matrix, observation, threshold, vertices, and visits")
    matrix = data["matrix"]
    row = data["observation"]
    points = data["vertices"]
    m = data["visits"]
    if type(m) is not int or m < 1:
        raise ValueError("visits must be a positive integer")
    if not isinstance(matrix, list) or not matrix:
        raise ValueError("expected a nonempty square matrix")
    n = len(matrix)
    if (any(not isinstance(r, list) or len(r) != n for r in matrix)
            or not isinstance(row, list) or len(row) != n):
        raise ValueError("invalid matrix or observation dimensions")
    if not isinstance(points, list) or any(
            not isinstance(v, list) or len(v) != n for v in points):
        raise ValueError("invalid vertex dimensions")
    M = Matrix([[rat(x) for x in r] for r in matrix])
    h = Matrix([[rat(x) for x in row]])
    b = rat(data["threshold"])
    vertices = [Matrix([rat(x) for x in v]) for v in points]
    if min(M) < 0 or any(sum(M.col(j)) != 1 for j in range(n)):
        raise ValueError("expected a column-stochastic matrix")
    if any(min(v) < 0 or sum(v) != 1 for v in vertices):
        raise ValueError("invalid probability vertex")
    if sum(mult for _, mult in M.charpoly(T).as_poly().intervals()) != n:
        raise ValueError("matrix has nonreal spectrum")
    return M, h, b, vertices, m


def solve(data):
    M, h, b, vertices, m = parse_input(data)
    if not vertices:
        return {"feasible": False, "maximum": 0, "last_possible": None}
    step = M * M
    denominator = parity_denominator(step)
    audits = []
    possible = set()
    for i, v in enumerate(vertices):
        for j in (0, 1):
            a = parity_signs(M, h, b, v, j, step, denominator)
            audits.append(a)
            if a["tail_sign"] > 0:
                return {"feasible": True, "maximum": "unbounded",
                        "last_possible": "unbounded", "witness_vertex": i,
                        "first": a["first_tail_time"], "step": 2,
                        "count": m, "certificate": a}
            possible.update(a["positive_prefix"])
    times = sorted(possible)
    if len(vertices) == 1:
        chosen, weights = times, [Rational(1)]
    else:
        rows = {}
        for n in times:
            reading = h * (M**n)
            rows[n] = [(reading * v)[0] - b for v in vertices]
        chosen, weights = maximum_schedule(rows, vertices)
    return {
        "feasible": len(chosen) >= m,
        "maximum": len(chosen),
        "last_possible": times[-1] if times else None,
        "witness_times": chosen,
        "witness_weights": [as_text(w) for w in weights],
        "vertex_certificates": audits,
    }


def main():
    try:
        result = solve(json.load(sys.stdin))
    except ValueError as exc:
        print(f"Invalid input. {exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
