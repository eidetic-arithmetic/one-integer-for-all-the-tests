"""Certify the three stationary zeros in stationary-nine.md with python-flint 0.9.0."""

from math import factorial

from flint import acb, acb_mat, arb, arb_mat, ctx


def jet(t, y, i, j):
    unit = acb(0, 1)
    return (unit * t * y).exp() * sum(
        unit ** (i + j - k)
        * y ** (i - k)
        * t ** (j - k)
        / (factorial(i - k) * factorial(j - k) * factorial(k))
        for k in range(min(i, j) + 1)
    )


def evaluate(counts, point):
    # Physical knots (0,x,q) and (0,v,1). Derivative slots x,v,q.
    x, v, q = point
    (a, b, c), (d, e, f) = counts
    assert a + b + c == d + e + f == 9
    rows = [(t, i) for t, m in [(arb(0), a), (x, b), (q, c)] for i in range(m)]
    cols = [(y, j) for y, m in [(arb(0), d), (v, e), (arb(1), f)] for j in range(m)]
    sizes, ends = [b, e, c], [a + b - 1, d + e - 1, 8]
    base = [[jet(t, y, i, j) for y, j in cols] for t, i in rows]

    def det(*changes):
        mat = [row[:] for row in base]
        dx, dy = {}, {}
        for slot, back, step in changes:
            (dy if slot == 1 else dx)[ends[slot] - back] = step
        for l, (t, i) in enumerate(rows):
            for m, (y, j) in enumerate(cols):
                if l in dx or m in dy:
                    mat[l][m] = jet(t, y, i + dx.get(l, 0), j + dy.get(m, 0))
        return acb_mat(mat).det()

    value = det()
    grad = [sizes[j] * det((j, 0, 1)) for j in range(3)]

    def second(i, j):
        n = sizes[i]
        if i != j:
            return n * sizes[j] * det((i, 0, 1), (j, 0, 1))
        out = n * (n + 1) * det((i, 0, 2))
        if n > 1:
            out += n * (n - 1) * det((i, 0, 1), (i, 1, 1))
        return out

    def cross(z, w):
        return (z.conjugate() * w).imag

    u, w, r = grad
    aa, ab, bb, aq, bq = [
        second(i, j) for i, j in [(0, 0), (0, 1), (1, 1), (0, 2), (1, 2)]
    ]
    F = arb_mat([[value.real], [value.imag], [cross(u, w)]])
    J = arb_mat(
        [
            [z.real for z in grad],
            [z.imag for z in grad],
            [cross(z, w) + cross(u, h) for z, h in zip([aa, ab, aq], [ab, bb, bq])],
        ]
    )
    split = det((1, 0, 2)) + det((1, 1, 2)) if e == 2 else 0
    return F, J, (u, w, r, aa, ab, bb, split)


def certify(counts, guess):
    ctx.prec = 400
    u, v, q = map(arb, guess)
    center = [u * q, v, q]
    # Only the later inclusion test is used as a proof.
    for _ in range(12):
        F, J, _ = evaluate(counts, center)
        step = J.solve(F)
        center = [(center[i] - step[i, 0]).mid() for i in range(3)]
        if max(abs(step[i, 0]) for i in range(3)) < arb("1e-70"):
            break
    F, J, _ = evaluate(counts, center)
    radius = arb(2) ** (-155)
    box = [arb(t, radius) for t in center]
    x, v, q = box
    assert 0 < x < q and 0 < v < 1
    _, whole, (u, w, r, aa, ab, bb, split) = evaluate(counts, box)
    R = J.inv()
    assert not R.det().contains(0)
    S = R * whole
    step = R * F
    for i in range(3):
        bound = sum(abs(int(i == j) - S[i, j]) for j in range(3))
        assert abs(step[i, 0]) + radius * bound < radius
    corner = (u.conjugate() * r).imag
    assert not corner.contains(0)
    slope = (w / u).real
    curvature = (
        -(u.conjugate() * (slope * slope * aa - 2 * slope * ab + bb)).imag / corner
    )
    print(counts, "u,v,q", *(t.str(22) for t in (x / q, v, q)))
    print("corner pairing", corner.str(9), "curvature", curvature.str(9))
    split_curvature = -2 * (u.conjugate() * split).imag / corner
    if counts[1][1] == 2:
        print("split curvature", split_curvature.str(12))
    return x / q, v, q, corner, curvature, split_curvature


def check():
    first = (2, 1, 6)
    for second, guess, corner_bounds, curvature_bounds in [
        (
            (3, 1, 5),
            (".566249346586", ".719650566012", "17.933106093082"),
            (-2, -1),
            (-38, -37),
        ),
        (
            (2, 2, 5),
            (".472306605832", ".379895678548", "23.936186502710"),
            (122, 123),
            (1316, 1317),
        ),
        (
            (2, 1, 6),
            (".265027113290", ".265027113290", "31.491164048089"),
            (457229800, 457229801),
            (742, 743),
        ),
    ]:
        u, v, q, corner, curvature, split = certify((first, second), guess)
        for t, approx in zip((u, v, q), guess):
            assert abs(t - arb(approx)) < arb("1e-12")
        assert corner_bounds[0] < corner < corner_bounds[1]
        assert curvature_bounds[0] < curvature < curvature_bounds[1]
        if second[1] == 2:
            assert -440 < split < -439


if __name__ == "__main__":
    check()
