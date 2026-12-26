"""Check the four-reading bound for tripartite pair graphs with integer arithmetic."""

import json
from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod
from pathlib import Path

import numpy as np
from cube_check import maximum, minimal_covers, triple_masks

HERE = Path(__file__).resolve().parent
UNIT = 10**9
SIX_TARGET = 2334083692
SCALE = 10**7
SIGN_SCALE = 10**8
COLORS = (0, 1, 2)
PERMS = tuple(permutations(COLORS))
PAIRS = tuple(combinations(COLORS, 2))
ROOTS = tuple(((0, 0, 0), i) for i in range(2)) + tuple(
    ((0, 0, 1), i) for i in range(4)) + tuple(((0, 1, 2), i) for i in (0, 4, 1))
PAIR_ROOTS = ((0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 2))


def gram(rows, n, scale):
    assert len(rows) == n and all(len(x) == len(rows[0]) for x in rows)
    assert all(type(v) is int for row in rows for v in row)
    assert max(sum(v*v for v in row) for row in rows) <= 24 * scale**2
    z = np.array(rows, dtype=np.int64)
    return z @ z.T


@cache
def edges(n):
    return tuple(combinations(range(n), 2))


def bits(value, count):
    return tuple((value >> i) & 1 for i in range(count))


def graph_test(certificate):
    """Every induced four-vertex graph contributes an integer in units of 1/UNIT."""
    delta = certificate["delta"]
    assert len(delta) == 64 and all(type(v) is int and abs(v) <= 10*UNIT for v in delta)
    for code in range(64):
        for p in permutations(range(4)):
            z = sum(((code >> edges(4).index(tuple(sorted((p[i], p[j]))))) & 1) << k
                    for k, (i, j) in enumerate(edges(4)))
            assert delta[z] == delta[code]

    # A continuation has one, two or three vertices, unordered within each group.
    tables = {}
    for r, code, vectors in certificate["graphs"]:
        assert r in (0, 2, 3, 4) and (r, code) not in tables
        length = (6-r)//2
        local = tuple((i, j) for i, j in edges(r+length) if j >= r)
        actions = []
        for p in permutations(range(r, r+length)):
            s = tuple(range(r)) + p
            actions.append(tuple(local.index(tuple(sorted((s[i], s[j])))) for i, j in local))
        words = list(product(range(2), repeat=len(local)))
        canonical = [min(tuple(w[i] for i in a) for a in actions) for w in words]
        labels = {w: i for i, w in enumerate(sorted(set(canonical)))}
        lookup = {w: labels[v] for w, v in zip(words, canonical)}
        tables[r, code] = (local, lookup, gram(vectors, len(labels), SIGN_SCALE).tolist())

    @cache
    def replace(p, e):
        return tuple(edges(6).index(tuple(sorted((p[i], p[j])))) for i, j in e)

    def codeof(w, idx):
        return sum(w[i] << j for j, i in enumerate(idx))

    def contribution(w):
        result = 0
        for r in (0, 2, 3, 4):
            k = (6-r)//2
            key = r, codeof(w, replace(tuple(range(6)), edges(r)))
            if key in tables:
                local, lookup, G = tables[key]

                def flag(offset, r=r, k=k, lookup=lookup, local=local):
                    p = tuple(range(r)) + tuple(range(offset, offset+k))
                    return lookup[tuple(w[i] for i in replace(p, local))]

                result += G[flag(r)][flag(r+k)]
        return result

    actions = tuple(replace(p, edges(6)) for p in permutations(range(6)))
    small = tuple(replace(p, edges(4)) for p in combinations(range(6), 4))
    seen = set()
    margin = None
    count = 0
    for code in range(1 << 15):
        if code in seen:
            continue
        count += 1
        lab = bits(code, 15)
        mass = sum(delta[codeof(lab, e)] for e in small)
        correction = 0
        for p in actions:
            w = tuple(lab[i] for i in p)
            seen.add(codeof(lab, p))
            correction += contribution(w)
        diff = (720//15)*SIGN_SCALE**2*mass - UNIT*correction
        margin = diff if margin is None else min(margin, diff)
    assert count == 156 and len(seen) == (1 << 15)
    return margin


def words(q):
    if len(set(q)) == 1:
        return 1, 22
    if len(set(q)) == 3:
        assert q == COLORS
        return 22, 60, 90, 102, 104
    return (22, 24, 103, 105) if q[0] == q[1] else (22, 66, 61, 105)


def palette(q):
    return range((0, 2, 4, 5)[len(set(q))])


def positions(n):
    return tuple(combinations(range(n), 3))


@cache
def loss_table(q):
    legal = [words(tuple(q[i] for i in t)) for t in positions(4)]
    arr = np.empty(tuple(map(len, legal)), dtype=np.int64)
    for codes in np.ndindex(arr.shape):
        arr[codes] = 11-maximum(tuple(group[i] for group, i in zip(legal, codes)))
    assert 0 <= arr.min() <= arr.max() <= 7
    return arr


def renamed(q, label, pi):
    if len(set(q)) == 3 and 1 <= label <= 3:
        return pi[label-1]+1
    return label


def extensions(q, h):
    return tuple(palette((q[i], q[j], h)) for i, j in PAIRS)


@cache
def flags(q):
    return [(h,) + x for h in COLORS for x in product(*extensions(q, h))]


def change(q, flag, pi, p):
    h, *x = flag
    v = [pi[h]]
    for i, j in PAIRS:
        a, b = sorted((p[i], p[j]))
        v.append(renamed((q[a], q[b], h), x[PAIRS.index((a, b))], pi))
    return tuple(v)


@cache
def maps(q, label):
    out = []
    for pi, p in product(PERMS, repeat=2):
        t = tuple(pi[q[i]] for i in p), renamed(q, label, pi)
        if t in ROOTS:
            out.append((ROOTS.index(t), pi, p))
    assert len({g[0] for g in out}) == 1 and 12 % len(out) == 0
    return out


def flag_gram(certificate):
    """Sum the root term and the three possible pair terms in units of 1/(72*SCALE^2)."""
    assert len(certificate["vectors"]) == 13
    V = certificate["vectors"]
    pv = [[(h, a) for h in COLORS for a in palette((i, j, h))]
          for i, j, e in PAIR_ROOTS]
    Gp = [gram(z, len(f), SCALE) for z, f in zip(V[:4], pv)]
    cuts = [0]
    for q, label in ROOTS:
        cuts.append(cuts[-1]+len(flags(q)))
    full = np.zeros((cuts[-1], cuts[-1]), dtype=np.int64)
    for k, (q, label) in enumerate(ROOTS):
        fs = flags(q)
        indices = {f: i for i, f in enumerate(fs)}
        g = 6*gram(V[4+k], len(fs), SCALE)
        for l, (i, j) in enumerate(PAIRS):
            e = 3-i-j
            relabel = []
            for pi in PERMS:
                pair = tuple(sorted((pi[q[i]], pi[q[j]]))) + (pi[q[e]],)
                if pair in PAIR_ROOTS:
                    relabel.append((PAIR_ROOTS.index(pair), pi))
            assert len(relabel) in (1, 2)
            for group, pi in relabel:
                rows = [pv[group].index((pi[f[0]], renamed((q[i], q[j], f[0]), f[1+l], pi)))
                        for f in fs]
                g += (2//len(relabel))*Gp[group][np.ix_(rows, rows)]
        corner = full[cuts[k]:cuts[k+1], cuts[k]:cuts[k+1]]
        stabilizer = maps(q, label)
        for r, pi, p in stabilizer:
            assert r == k
            rows = [indices[change(q, f, pi, p)] for f in fs]
            corner += (12//len(stabilizer))*g[np.ix_(rows, rows)]

    @cache
    def lookup(q, h):
        table = np.empty((len(palette(q)),) + tuple(map(len, extensions(q, h))), dtype=np.int16)
        for w in palette(q):
            k, pi, p = maps(q, w)[0]
            dest = flags(ROOTS[k][0])
            for u in product(*extensions(q, h)):
                table[(w,)+u] = cuts[k]+dest.index(change(q, (h,)+u, pi, p))
        return table

    return full, lookup


def shapes(n):
    return tuple(q for q in combinations_with_replacement(COLORS, n)
                 if q.count(0) >= q.count(1) >= q.count(2))


def scores5(certificate):
    """All labelled assignments, with the colours ordered by decreasing multiplicity."""
    for q in combinations_with_replacement(COLORS, 3):
        assert set(words(q)) == set(triple_masks(q))
    G, lookup = flag_gram(certificate)
    ts = positions(5)
    delta = np.asarray(certificate["delta"], dtype=np.int64)
    out = {}
    for q in shapes(5):
        dims = tuple(len(palette(tuple(q[i] for i in t))) for t in ts)
        values = np.empty(prod(dims), dtype=np.int64)
        for start in range(0, len(values), 50000):
            stop = min(len(values), start+50000)
            a = np.unravel_index(np.arange(start, stop), dims)

            def label(t, a=a):
                return a[ts.index(tuple(sorted(t)))]

            raw = np.zeros(stop-start, dtype=np.int64)
            for e in combinations(range(5), 4):
                z = tuple(q[i] for i in e)
                raw += loss_table(z)[tuple(label(t) for t in combinations(e, 3))]
            raw *= 144*SCALE**2
            for t in ts:
                z = tuple(q[i] for i in t)

                def extend(h, t=t, z=z, q=q, label=label):
                    key = (label(t),) + tuple(label((t[i], t[j], h)) for i, j in PAIRS)
                    return lookup(z, q[h])[key]

                i, j = (extend(h) for h in range(5) if h not in t)
                raw -= G[i, j]
            raw //= (720*SCALE**2)//UNIT
            if q == (0, 0, 0, 0, 1):
                sign = sum((label((i, j, 4)) == 0).astype(np.int64) << k
                           for k, (i, j) in enumerate(edges(4)))
                raw -= delta[sign]
            values[start:stop] = raw
        out[q] = values.reshape(dims)
    return out


def normalized(rows, q):
    p = tuple(sorted(COLORS, key=lambda i: (-q.count(i), i)))
    canonical = tuple(sorted(p.index(i) for i in q))
    order = sorted(range(len(q)), key=lambda i: p.index(q[i]))
    ts = positions(len(q))
    idx = [ts.index(tuple(sorted(order.index(i) for i in t))) for t in ts]
    triples = [tuple(q[i] for i in t) for t in ts]
    out = {tuple(renamed(colors, x[k], p) for colors, k in zip(triples, idx)): v
           for x, v in rows[canonical].items()}
    assert len(out) == len(rows[canonical])
    return out


def extend(rows, q):
    """Join the first two faces, fill the remaining triples from two more, and test all faces."""
    n = len(q)
    ts = positions(n)
    order = (n-1, n-2) + tuple(range(n-2))
    nodes = []
    known = set()
    for i in order:
        data = normalized(rows, q[:i]+q[i+1:])
        fields = [(k, t) for k, t in enumerate(ts) if i not in t]
        used = [(l, k) for l, (k, _) in enumerate(fields) if k in known]
        free = [(l, k) for l, (k, _) in enumerate(fields) if k not in known]
        lookup = defaultdict(list)
        for x, v in data.items():
            lookup[tuple(x[l] for l, k in used)].append((tuple(x[l] for l, k in free), v))
        nodes.append(([k for _, k in used], [k for _, k in free], lookup))
        known.update(k for k, t in fields)
    assert len(known) == len(ts)
    state = [None]*len(ts)

    def walk(depth, total):
        if depth == n:
            yield total
            return
        fixed, free, lookup = nodes[depth]
        for new, value in lookup.get(tuple(state[k] for k in fixed), ()):
            for k, val in zip(free, new):
                state[k] = val
            yield from walk(depth+1, total+value)

    yield from walk(0, 0)


def all_graphs():
    """Allow arbitrary errors in the pair graph when bounding the edit cost."""
    count = 0
    for entries in product((1, 6), repeat=6):
        pairs = dict(zip(edges(4), entries))
        palettes = [tuple(minimal_covers(tuple(pairs[e] for e in combinations(t, 2))))
                    for t in positions(4)]
        for faces in product(*palettes):
            assert 4 <= maximum(faces) <= 11
            count += 1
    print("All four-page scores in [4, 11] on", count, "assignments")


def test(certificate):
    assert __debug__ and 720*SCALE**2 % UNIT == 0
    all_graphs()
    gm = graph_test(certificate)
    print("Minimum signed graph margin", gm)
    assert gm >= 0
    rows = scores5(certificate)
    worst = min(int(v.min()) for v in rows.values())
    print("Five pages", sum(v.size for v in rows.values()), worst, flush=True)
    cap = SIX_TARGET - 5*worst
    live = {q: {tuple(map(int, x)): int(tab[tuple(x)]) for x in np.argwhere(tab < cap)}
            for q, tab in rows.items()}
    print("Five below threshold", sum(map(len, live.values())), cap, flush=True)
    for q in shapes(6):
        count = 0
        smallest = None
        for value in extend(live, q):
            count += 1
            smallest = value if smallest is None else min(smallest, value)
        assert smallest is None or smallest >= SIX_TARGET, (q, smallest, SIX_TARGET)
        print(q, count, smallest, flush=True)
    print("Certified loss at least", SIX_TARGET, "/", 6 * UNIT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    test(json.loads((HERE/"tripartite.json").read_text()))
