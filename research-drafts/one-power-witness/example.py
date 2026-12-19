"""An exact, finite test of the one-instruction example, using Python 3."""

from fractions import Fraction


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def leading(n, b):
    """Largest b-power at most n, or None if the guard has no witness."""
    if n < 1:
        return None
    p = 1
    while p * b <= n:
        p *= b
    return p


def above(n, b):
    return 1 if n == 0 else b * leading(n, b)


def address(y, a, b):
    A = above(y, a)
    C = leading(A - y, b)
    return A, C, A - y - C


def terminal(F, a, b, R):
    _, _, D = address(F, a, b)
    if D < 1:
        return None
    return b ** (R + 2) * leading(D, b)


def inc_then_halt(F, a, b):
    """Test Reid (2) with R=2, instruction INC1(0,1), using the recovered U.

    The two detection predicates determine their choices. For Pat the
    first and second digits must be the leading powers of r and r-x.
    See Remark 7.2 and Lemma 5.1 of arXiv:2612.19489v3.
    """
    U = terminal(F, a, b, 2)
    if U is None or not b ** 4 <= U < F:
        return False
    bound = (b * b + b + 1) * a * F

    def rest(y, q):
        return address(y, a, b)[2] - U // b ** (3 + q)

    def pattern(y, q, x, z):
        _, C, _ = address(y, a, b)
        r = rest(y, q)
        return (U <= C < y and b ** 5 * r < U and b * z <= x
                and x + z <= r and b * (r - x - z) < z)

    # The terminal state and the two inequalities of det_q.
    r = rest(F, 1)
    if not 0 <= r < U // b ** 4:
        return False
    d = above(r, b)
    rho = b * r + 1 - d
    e = above(rho, b)
    require(r < d <= b * r + 1 and rho < e <= b * rho + 1, "digit guard")
    require(max(d, e) <= bound, "terminal bounds")
    if not pattern(F, 1, Fraction(d, b), Fraction(e, b * b)):
        return False

    # All possibly active transition clauses, including intervening addresses.
    y = U * b
    while y <= F:
        A, C, _ = address(y, a, b)
        A2, C2, _ = address(C, a, b)
        for q in (0, 1):
            r = rest(y, q)
            x = leading(r, b)
            z = None if x is None else leading(r - x, b)
            if z is None or not pattern(y, q, x, z):
                continue
            require(max(y, A, C, A2, C2, x, z) <= bound, "transition bounds")
            if q != 1:
                return False
            if C == U:
                if not (b ** 7 * x == U and b * z == x):
                    return False
            elif not pattern(C, 0, b * x, b * z):
                return False
        y *= b
    return True


def pair_tests(a, b):
    seq = [a ** i + b ** i for i in range(35)]
    for i, u in enumerate(seq):
        for j, v in enumerate(seq):
            require((u < v < a * u) == (j == i + 1), "adjacency")
    for n in range(34):
        X = b ** n
        for base in (a, b):
            values = set()
            for u, v in zip(seq[:n + 1], seq[1:n + 2]):
                numerator = v - b * u if base == a else a * u - v
                value, rem = divmod(numerator, a - b)
                require(rem == 0, "pair integrality")
                if value <= X:
                    values.add(value)
            require(values == {base ** i for i in range(n + 1) if base ** i <= X},
                    "bounded query")


def main():
    require(address(1, 3, 2) == (3, 2, 0), "zero example")
    require(terminal(1, 3, 2, 2) is None, "zero guard")
    for a, b in ((3, 2), (5, 2), (6, 4), (9, 8), (4, 2)):
        pair_tests(a, b)
    for b in (2, 3, 5, 8):
        for n in range(1000):
            v = above(n, b)
            require(n < v <= b * n + 1, "successor half-open interval")
    endpoints = [s for s in range(401) if inc_then_halt(2 ** s, 3, 2)]
    require(endpoints and endpoints[0] == 339, "least exponent through 400")
    F = 2 ** 339
    A, C, D = address(F, 3, 2)
    require((A, C) == (3 ** 214, 2 ** 336), "terminal pair")
    require(leading(D, 2) == 2 ** 332, "terminal leading power")
    require(terminal(F, 3, 2, 2) == 2 ** 336, "initial scale")
    require(2 ** 4 < 3 * (2 ** 2 + 2 + 1) <= 2 ** 5, "padding")
    u, v = (3 ** n + 2 ** n for n in (344, 345))
    require(3 * u - v == F * 2 ** 5, "sum witness")
    print("INC1 then halt, bases 3 and 2. First terminal exponent = 339.")
    print("Leading exponent = 332. Initial exponent = 336.")
    print("Bounded power exponent = 344. Sum witness index = 345.")
    print("Zero, digit, address, transition, and pair tests passed.")


if __name__ == "__main__":
    main()
