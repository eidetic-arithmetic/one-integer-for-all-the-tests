"""Exact polynomial checks for binary-continuation.md. Requires SymPy."""

from sympy import I, cancel, expand, im, re, symbols


def check_residues():
    s, d = symbols("s d")
    A, B = (s + d) / 2, (s - d) / 2
    R = (1 - s**2) * (1 - d**2)
    H = 3 - s**2 - d**2 - s**2 * d**2
    gamma = -2 * (s**2 - d**2) / H
    U, V = R / (4 * A), -R / (4 * B)
    alpha, beta = [], []
    for h in (1, -1):
        alpha.append(
            h * gamma * U * V * (1 - h * A) / (A * ((1 - h * A) ** 2 - B**2) ** 2)
        )
        beta.append(
            -h * gamma * U * V * (1 + h * B) / (B * ((1 + h * B) ** 2 - A**2) ** 2)
        )
    assert cancel(sum(alpha) - 1) == cancel(sum(beta) - 1) == 0
    M, N = alpha[0] - alpha[1], beta[1] - beta[0]
    c = R / H
    for sign, v, w in [(1, s, d), (-1, d, s)]:
        value = sign * 4 * v * (1 - w * w) ** 2 / ((s * s - d * d) * H)
        assert cancel(M + sign * N - value) == 0
        assert (
            cancel(
                4 * gamma**2 * value**2
                - (1 + c - sign * gamma) ** 3 * (1 - 3 * c - sign * gamma)
            )
            == 0
        )


def check_elimination():
    x, y, t = symbols("x y t", real=True)
    c = x + I * y
    plus, minus = [expand((z + c) ** 3 * (z - 3 * c)) for z in (1 + I * t, 1 - I * t)]
    u = expand(re(3 * c * c + 2 * c**3))
    assert expand(im(plus - minus) - 8 * t * (1 - t**2 - u)) == 0
    y2 = 3 * x**2 * (x + 1) ** 2 / (3 * x + 1) ** 2
    average = expand(-im(plus + minus) / 2).subs(t**2, 1 - u)
    assert (
        expand(average - 8 * y * (3 * x**2 * (x + 1) ** 2 - (3 * x + 1) ** 2 * y**2))
        == 0
    )
    assert (
        cancel(
            -u.subs(y**2, y2) - 2 * x * x * (3 * x * x + 8 * x + 3) / (3 * x + 1) ** 2
        )
        == 0
    )
    product = expand(expand(re(plus) * re(minus)).subs(t**2, 1 - u)).subs(y**2, y2)
    assert (
        cancel(
            product
            + 16
            * (x + 1) ** 6
            * (3 * x - 1)
            * (7 * x * x + 4 * x + 1) ** 3
            / (3 * x + 1) ** 5
        )
        == 0
    )


if __name__ == "__main__":
    check_residues()
    check_elimination()
    print("Residue, quartic and real elimination identities verified.")
