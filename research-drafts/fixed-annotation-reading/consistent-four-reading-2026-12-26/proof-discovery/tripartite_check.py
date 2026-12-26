"""Cross-check the graph and flag calculations and intersect faces one triple at a time.

The masks, row conventions and five-page score tables are shared with
tripartite.py. This replay varies the symmetry handling and the join.
"""

import json
from functools import cache
from itertools import combinations, permutations, product
from itertools import combinations_with_replacement as multisets

import numpy as np

import tripartite as u

data = json.loads((u.HERE / "tripartite.json").read_text())
P = tuple(permutations(range(3)))
C = range(3)


def edges(n):
    return tuple(combinations(range(n), 2))


@cache
def trans(mask, p):
    return sum(
        1 << sum(((i >> k) & 1) << j for j, k in enumerate(p))
        for i in range(8)
        if (mask >> i) & 1
    )


def transport():
    for q in multisets(C, 3):
        for pi, p in product(P, repeat=2):
            s = tuple(pi[q[i]] for i in p)
            if tuple(sorted(s)) == s:
                for label, mask in enumerate(u.words(q)):
                    assert trans(mask, p) == u.words(s)[u.renamed(q, label, pi)]
    print("mask transport", flush=True)


def graph_audit(certificate):
    G = {(r, k): v for r, k, v in certificate["graphs"]}
    lookup = {}
    for r in (0, 2, 3, 4):
        m = (6 - r) // 2
        ij = tuple((i, j) for i, j in edges(r + m) if j >= r)

        def canonical(w, r=r, m=m, ij=ij):
            d = dict(zip(ij, w))

            def word(p):
                f = tuple(range(r)) + p
                return tuple(d[min(f[i], f[j]), max(f[i], f[j])] for i, j in ij)

            return min(map(word, permutations(range(r, r + m))))

        words = list(product((0, 1), repeat=len(ij)))
        cs = sorted(set(map(canonical, words)))
        lookup[r] = {w: cs.index(canonical(w)) for w in words}
    E = edges(6)
    moves = [
        tuple(E.index(tuple(sorted((p[i], p[j])))) for i, j in E)
        for a in range(5)
        for p in [[i + 1 if i == a else i - 1 if i == a + 1 else i for i in range(6)]]
    ]
    seen = set()
    best = 10**100
    count = 0
    for w in product((0, 1), repeat=15):
        if w in seen:
            continue
        count += 1
        orbit = {w}
        stack = [w]
        while stack:
            cur = stack.pop()
            for move in moves:
                y = tuple(cur[j] for j in move)
                if y not in orbit:
                    stack.append(y)
                    orbit.add(y)
        seen.update(orbit)
        mass = 0
        corr = 0
        for y in orbit:
            d = dict(zip(E, y))

            def code(q, d=d):
                return sum(d[edge] * 2**k for k, edge in enumerate(combinations(q, 2)))

            mass += sum(certificate["delta"][code(q)] for q in combinations(range(6), 4))
            for r in (0, 2, 3, 4):
                vectors = G.get((r, code(range(r))))
                if vectors is None:
                    continue
                m = (6 - r) // 2

                def flag(a, vectors=vectors, r=r, d=d, m=m):
                    return vectors[
                        lookup[r][
                            tuple(
                                d[i, j]
                                for i, j in combinations(
                                    [*range(r), *range(a, a + m)], 2
                                )
                                if j >= r
                            )
                        ]
                    ]

                corr += sum(a * b for a, b in zip(flag(r), flag(r + m)))
        best = min(
            best, (720 // len(orbit)) * ((10**16) * mass - 15 * 10**9 * corr) // 15
        )
    print("graph margin", count, best, flush=True)
    assert count == 156 and len(seen) == 32768
    return best


def check_flags():
    H, idx = u.flag_gram(data)
    assert H.shape == (1776, 1776)

    @cache
    def pal(q):
        return range(len(u.words(tuple(sorted(q)))))

    @cache
    def flags(q):
        return tuple(
            (h,) + x
            for h in C
            for x in product(*(pal((q[i], q[j], h)) for i, j in edges(3)))
        )

    def ren(q, x, pi):
        if sorted(q) == [0, 1, 2] and x in (1, 2, 3):
            return 1 + pi[x - 1]
        return x

    for q in multisets(C, 3):
        fs = flags(q)
        for label in pal(q):
            numbers = [idx(q, h)[label, a, b, c] for h, a, b, c in fs]
            target = H[np.ix_(numbers, numbers)]
            roots = []
            for p, pi in product(P, P):
                dest = tuple(pi[q[j]] for j in p)
                key = (dest, ren(q, label, pi))
                if key not in u.ROOTS:
                    continue
                V = data["vectors"][4 + u.ROOTS.index(key)]
                rows = []
                for f in fs:
                    h = f[0]
                    labels = {
                        frozenset((i, j)): ren((q[i], q[j], h), x, pi)
                        for (i, j), x in zip(edges(3), f[1:])
                    }
                    z = (pi[h],) + tuple(
                        labels[frozenset(pair)] for pair in combinations(p, 2)
                    )
                    rows.append(V[flags(dest).index(z)])
                v = np.array(rows, dtype=np.int64)
                roots.append(v @ v.T)
            lhs = sum(roots) * (72 // len(roots))
            for z, (i, j) in enumerate(edges(3), 1):
                e = 3 - i - j
                pairs = []
                for pi in P:
                    a, b = sorted((pi[q[i]], pi[q[j]]))
                    key = a, b, pi[q[e]]
                    if key not in u.PAIR_ROOTS:
                        continue
                    V = data["vectors"][u.PAIR_ROOTS.index(key)]
                    pairfs = [(h, x) for h in C for x in pal((a, b, h))]
                    rows = []
                    for f in fs:
                        h = f[0]
                        rows.append(
                            V[pairfs.index((pi[h], ren((q[i], q[j], h), f[z], pi)))]
                        )
                    v = np.array(rows, dtype=np.int64)
                    pairs.append(v @ v.T)
                lhs += sum(pairs) * (24 // len(pairs))
            assert np.array_equal(target, lhs)
    print("all direct flags", flush=True)


def audit(q, low):
    """Build one trie per face and intersect three tries at each triple."""
    triples = list(combinations(range(6), 3))
    incidence = [tuple(i for i in range(6) if i not in t) for t in triples]
    trees = []
    for omitted in range(6):
        left = [i for i in range(5, -1, -1) if i != omitted]
        colors = [q[i] for i in left]
        pi = sorted((2, 1, 0), key=lambda c: -colors.count(c))
        ordered = sorted(left, key=lambda i: pi.index(q[i]))
        canonical = tuple(pi.index(q[i]) for i in ordered)
        face = tuple(t for t in triples if omitted not in t)
        remap = [
            (face.index(tuple(sorted(t))), len({q[i] for i in t}) == 3)
            for t in combinations(ordered, 3)
        ]
        tree = {}
        for labels, value in low[canonical]:
            y = [None] * 10
            for (k, rainbow), x in zip(remap, labels):
                y[k] = pi[x - 1] + 1 if rainbow and 1 <= x <= 3 else x
            curr = tree
            for b in y[:-1]:
                curr = curr.setdefault(b, {})
            curr[y[-1]] = value
        trees.append(tree)
    count = 0
    minimum = 10**30

    def walk(k):
        nonlocal count, minimum
        if k == 20:
            count += 1
            minimum = min(minimum, sum(trees))
            return
        i, j, l = incidence[k]
        a, b, c = trees[i], trees[j], trees[l]
        for x in a:
            if x not in b or x not in c:
                continue
            trees[i], trees[j], trees[l] = a[x], b[x], c[x]
            walk(k + 1)
        trees[i], trees[j], trees[l] = a, b, c

    walk(0)
    print(q, count, minimum, flush=True)
    assert minimum >= u.SIX_TARGET


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    transport()
    assert graph_audit(data) == 3786770880000000000
    check_flags()
    s = u.scores5(data)
    lim = u.SIX_TARGET - 5 * min(int(a.min()) for a in s.values())
    print("threshold", lim, flush=True)
    low = {
        q: [(tuple(map(int, x)), int(a[tuple(x)])) for x in np.argwhere(a < lim)]
        for q, a in s.items()
    }
    for q in ["000000", "000001", "000011", "000012", "000111", "000112", "001122"]:
        audit(tuple(map(int, q)), low)
