"""Binary reports. Exhaust local tables and test all policies on sampled graphs."""

from itertools import combinations, combinations_with_replacement, product
from random import Random


def union(seq):
    m = 0
    for u in seq:
        m |= u
    return m


def local(L, R, detail=True):
    opts = [(l | r, i, j) for i, l in enumerate(L) for j, r in enumerate(R)]
    t = min(o.bit_count() for o, i, j in opts)
    opt = [(o, i, j) for o, i, j in opts if o.bit_count() == t]
    A = {i for o, i, j in opt}
    B = {j for o, i, j in opt}
    U = union(o for o, i, j in opt)
    for i in A & B:
        assert (L[i] | R[i]).bit_count() == t
    if detail:
        for _, e, f in opt:
            for _, g, a in opt:
                if e == a:
                    assert (L[g] | R[f]).bit_count() == t
    x = min(v.bit_count() for v in L)
    for mask in range(1 << len(L)) if detail else [0]:
        D = {i for i in range(len(L)) if mask >> i & 1}
        drop = union(L[i] | R[i] for i in D)
        assert (U & ~drop).bit_count() <= x * len(A - D) + (t - x) * len(B - D)
    return t, A & B, U


def small():
    total = 0
    for r, m in [(2, 6), (3, 4), (4, 3), (5, 2)]:
        patterns = list(product(range(1, 1 << r), range(1, 4)))
        for spec in combinations_with_replacement(patterns, m):
            L, R = [
                [
                    sum(1 << j for j, (e, v) in enumerate(spec) if e >> i & 1 and v & s)
                    for i in range(r)
                ]
                for s in [1, 2]
            ]
            local(L, R)
            total += 1
    print("local", total)


def graph(n, edges, rows):
    money = {}
    for v in range(n):
        on = [i for i, e in enumerate(edges) if v in e]
        L, R = [
            [
                sum(1 << j for j, (e, f) in enumerate(rows) if f >> i & 1 and e[v] & s)
                for i in on
            ]
            for s in [1, 2]
        ]
        t, A, U = local(L, R, False)
        money[v] = t, {on[i] for i in A}, U
    T = min(t for t, A, U in money.values())
    S = union(U for t, A, U in money.values() if t == T)
    exact = set()
    for t, A, _ in money.values():
        if t == T:
            exact.update(A)
    tiny = [
        sum(1 << j for j, (_, f) in enumerate(rows) if f >> i & 1)
        for i in range(len(edges))
    ]
    assert exact == {i for i, row in enumerate(tiny) if row.bit_count() == T}
    counted = union(tiny[i] for i in exact)
    untouched = set(range(n)) - {a for i in exact for a in edges[i]}
    P = {}
    for v, (t, _, U) in money.items():
        if t != T:
            continue
        cost = sum(v in e and i not in exact for i, e in enumerate(edges)) - int(
            v in untouched
        )
        P[v] = U & ~counted
        assert P[v].bit_count() <= cost * T
    assert union(P.values()) | counted == S
    assert S.bit_count() <= T * (2 * len(edges) - len(exact) - len(untouched))
    return T, len(exact), len(untouched), S.bit_count()


def check():
    rng = Random(782454)
    count = cases = 0
    for n in range(2, 9):
        for _ in range(1200):
            while True:
                E = [e for e in combinations(range(n), 2) if rng.random() < 0.48]
                if len(set(sum(E, ()))) == n:
                    break
            X = [
                ([rng.randint(1, 3) for i in range(n)], rng.randrange(1, 1 << len(E)))
                for j in range(rng.randint(2, 24))
            ]
            t, a, z, _ = graph(n, E, X)
            count += 1
            cases += bool(t and a and z)
    print("graphs", count, cases)


if __name__ == "__main__":
    small()
    check()
