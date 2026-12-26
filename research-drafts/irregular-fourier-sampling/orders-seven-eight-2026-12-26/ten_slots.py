"""Exact degree-ten Fourier certificate for orders five through fifteen.

The only fixed-width calculations use signed int64. The asserted global
bounds on each factor and the number of terms apply to every partial sum.
Requires NumPy and python-flint. Restrict BLAS threads to one.
"""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import comb, lcm, perm, prod
from sys import argv

import numpy as np
from flint import fmpz_mat

from cosine_moments import C, partitions, terms

SCALE = 2_000_000
LIMIT = 2**63


@cache
def centered(rho):
    """Product of central moments in products of uncentered moments."""
    if not rho:
        return {(): 1}
    result = Counter()
    d = rho[0]
    for j in range(d + 1):
        c = comb(d, j) * (-1) ** (d - j)
        for p, b in centered(rho[1:]).items():
            seq = p + (1,) * (d - j) + ((j,) if j else ())
            result[tuple(sorted(seq, reverse=True))] += b * c
    return result


@cache
def groupings(rho):
    """Set partitions of labelled factors, counted by exponent sums."""
    if not rho:
        return {(): 1}
    result = Counter()
    for p, k in groupings(rho[1:]).items():
        result[tuple(sorted((rho[0], *p), reverse=True))] += k
        for j, t in enumerate(p):
            seq = p[:j] + (rho[0] + t,) + p[j + 1 :]
            result[tuple(sorted(seq, reverse=True))] += k
    return result


def lift(n, rho):
    """In distinct-index averages, scaled by n**sum(rho)."""
    result = Counter()
    for p, b in centered(rho).items():
        for v, h in groupings(p).items():
            result[v] += b * n ** (sum(rho) - len(p)) * h * perm(n, len(v))
    return result


def numerators(d, n, raw):
    """X, Y and denominators so the kernel is a dot product X(a).Y(b)."""
    parts = [p for p in partitions(d) if 1 not in p]
    k = min(n, 10)
    weights = [perm(k, len(v)) * prod(comb(10, i) for i in v) for v in raw]
    den = lcm(*weights)
    A = fmpz_mat(
        [
            [values[v] * (den // w) for v, w in zip(raw, weights, strict=True)]
            for values in (lift(n, p) for p in parts)
        ]
    ).transpose()
    # M includes all centred moment coefficients for this degree.
    pieces = [(prod(n + i for i in c.elements()), rows) for c, rows in terms(d, n)]
    common = lcm(*(t for t, _ in pieces))
    M = fmpz_mat(len(parts), len(parts))
    for t, rows in pieces:
        for p, q, b in rows:
            M[parts.index(p), parts.index(q)] += (
                b * n ** (len(p) + len(q)) * (common // t)
            )
    assert M == M.transpose()
    return [(A * SCALE, den * n**d), (A * M * SCALE, den * n**d * common * C)]


def tables(k):
    """Bernstein coefficients of distinct-index averages, before division.

    For a product with l labelled factors assigned to j slots, use the
    sum over injections. A factor of degree r has integer weight bounded
    by binom(10,r). Drop the last slot or choose the factor going there.
    """
    labels = np.array(list(combinations_with_replacement(range(11), k)), dtype=np.int64)
    labels = labels[labels.sum(1) <= 5 * k]
    px = np.array(
        [
            [
                sum(
                    (-1) ** (r - z) * comb(i, z) * comb(10 - i, r - z)
                    for z in range(r + 1)
                )
                for r in range(11)
            ]
            for i in range(11)
        ],
        dtype=np.int64,
    )
    parts = [p for d in range(11) for p in partitions(d) if len(p) <= k]
    for p in parts:
        assert (
            perm(k, len(p)) * prod(comb(10, r) for r in p)
            <= perm(10, 10) * 10**10
            < LIMIT
        )
    out = {(): np.ones(len(labels), dtype=np.int64)}
    for j in range(k):
        b = px[labels[:, j]].T.copy()
        # Descending total degree ensures all right sides use only j slots.
        for p in reversed(parts[1:]):
            if len(p) > j + 1:
                continue
            column = out.get(p, 0)
            for r, multiplicity in Counter(p).items():
                i = p.index(r)
                column = column + multiplicity * b[r] * out[p[:i] + p[i + 1 :]]
            out[p] = column
    return out


def vectors(n, out):
    k = min(10, n)
    sides = [[], []]
    for d in range(0, 11, 2):
        raw = [p for p in partitions(d) if len(p) <= k]
        data = np.column_stack([out[p] for p in raw])
        transforms = numerators(d, n, raw)
        batches = [[], []]
        for j in range(0, len(data), 6000):
            block = fmpz_mat(data[j : j + 6000].tolist())
            for batch, (T, den) in zip(batches, transforms, strict=True):
                values = (block * T).entries()
                entries = np.array([int(x // den) for x in values], dtype=np.int64)
                batch.append(entries.reshape(-1, T.ncols()))
        for side, batch in zip(sides, batches, strict=True):
            side.append(np.vstack(batch))
    return [np.column_stack(side) for side in sides]


def check(n, out):
    x, y = vectors(n, out)
    assert x.shape == y.shape and x.shape[1] == 27
    assert y.min() >= -20 * SCALE and y.max() <= 20 * SCALE
    assert x.min() >= -100 * SCALE and x.max() <= 100 * SCALE
    assert 27 * 100 * 20 * SCALE**2 < LIMIT
    # Flooring the two vectors changes the exact product by < .002.
    assert 27 * (120 * SCALE + 1) * 1000 < 2 * SCALE**2
    w = np.max(abs(y), axis=0)
    pos = np.maximum(0, y).T.copy()
    neg = np.minimum(0, y).T.copy()
    waiting = [np.arange(len(x))]
    leaves = 0
    minimum = SCALE**2
    while waiting:
        new = []
        for i in range(0, len(waiting), 16):
            groups = waiting[i : i + 16]
            lo = np.stack([x[g].min(0) for g in groups])
            hi = np.stack([x[g].max(0) for g in groups])
            bounds = (lo @ pos + hi @ neg).min(1)
            for g, a, b, z in zip(groups, lo, hi, bounds, strict=True):
                if int(z) * 1000 >= 12 * SCALE**2:
                    leaves += 1
                    minimum = min(minimum, int(z))
                else:
                    j = ((b - a) * w).argmax()
                    pivot = (a[j] + b[j]) // 2
                    mask = x[g, j] <= pivot
                    assert mask.any() and not mask.all()
                    new.extend([g[mask], g[~mask]])
        waiting = new
    print(n, len(x), leaves, minimum * 10**6 // SCALE**2, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The certificate requires Python assertions.")
    orders = list(map(int, argv[1:])) if len(argv) > 1 else range(5, 16)
    last = 0
    print("order, shapes, boxes, lower bound in millionths before rounding loss")
    for n in orders:
        assert 5 <= n <= 15
        if min(n, 10) != last:
            last = min(n, 10)
            data = tables(last)
        check(n, data)
