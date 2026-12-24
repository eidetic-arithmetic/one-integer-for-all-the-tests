"""Proof checks for Safe exits in a fixed reading game. Python 3.10+, no solver.

Run python3 -B exits.py beside fixed.py and profiles.py. All arithmetic in
the certificates is integral. Graph and word masks use increasing bit order.
"""
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb
from collections import defaultdict
from fixed import solve, direct
from profiles import bits, covers, extensions, instances


def sets(n, k):
    return sorted(combinations(range(n), k), key=lambda t: sum(1 << i for i in t))


def restrict(w, t):
    return sum(((w >> i) & 1) << j for j, i in enumerate(t))


def local(family, t):
    return sum({1 << restrict(w, t) for w in bits(family)})


def graph(pairs, t):
    return sum(1 << i for i, (x, y) in enumerate(sets(len(t), 2))
               if pairs[t[x], t[y]] != 1)


@cache
def price(g, u, h):
    def rename(p, word):
        return sum(1 << p[i] for i in bits(word))

    def label(p):
        a = sum(1 << (2-p[2-i]) for i in bits(g))
        b = sum(1 << rename(p, word) for word in bits(u))
        return a, b, rename(p, h)

    key = min(label(p) for p in permutations(range(3)))
    return PRICES[key]


PRICES = {
    (0, 1, 1): 0, (0, 22, 0): 14,
    (1, 6, 0): 27, (1, 6, 5): 14, (1, 37, 1): 35,
    (1, 37, 6): 7, (1, 97, 1): 19,
    (3, 22, 0): 27, (3, 22, 3): 27, (3, 22, 6): 27,
    (3, 61, 1): 35, (3, 61, 6): 31, (3, 66, 0): 35,
    (3, 66, 2): 35, (3, 66, 3): 35, (3, 105, 1): 39,
    (3, 105, 2): 43, (7, 22, 3): 27, (7, 60, 1): 35,
    (7, 60, 6): 49, (7, 104, 1): 24,
}


def exits(pairs, triples):
    """For each possible alternative, return its cost, its line, and
    the list of top lines it could rescue before testing privacy."""
    for t, f in triples.items():
        g, u = graph(pairs, t), local(f, t)
        extra = 15 ^ sum(1 << i for i in t)

        def line(w):
            return (1 << w) | (1 << (w | extra))

        parents = extensions(pairs, t, 2)
        for h in range(16):
            if h & extra or (f >> h) & 1:
                continue
            children = [line(w) for w in bits(f)
                        if (1 << w) | (1 << h) in parents]
            if children:
                assert restrict(h, t) != 7
                yield price(g, u, restrict(h, t)), line(h), children


def bill(top, options):
    supplied = credit = free = 0
    ways = [[] for _ in range(16)]
    for cost, line, children in options:
        hit = 0
        for child in children:
            part = top & child
            if part.bit_count() == 1:
                hit |= part
        if not top & line:
            supplied += 1
            credit += cost
            free |= hit
        else:
            for w in bits(hit):
                ways[w].append((cost, hit))

    @cache
    def minimum(left):
        if not left:
            return 0, 0
        w = (left & -left).bit_length()-1
        assert ways[w]
        choices = [(cost, minimum(left & ~hit)) for cost, hit in ways[w]]
        # Independent minima for cardinality and price.
        return (1 + min(v[0] for c, v in choices),
                min(c + v[1] for c, v in choices))

    demand, debit = minimum(top & ~free)
    minimum.cache_clear()
    return supplied, demand, credit, debit


TOLLS = {
    0x00010000: 0, 0x00010002: 0, 0x00010200: 203, 0x00010600: 662,
    0x00010800: 0, 0x00010802: 394, 0x00010810: 394, 0x00010a00: 741,
    0x00010e00: 955, 0x00011600: 486, 0x00011800: 0, 0x00011a00: 844,
    0x00011e00: 1095, 0x00012800: 730, 0x00012802: 0, 0x00012804: 665,
    0x00012a00: 0, 0x00012c00: 885, 0x00012e00: 1206, 0x00013c00: 956,
    0x00013e00: 0, 0x00016800: 959, 0x00016802: 953, 0x00016a00: 1090,
    0x00016e00: 1236, 0x00017e00: 1453, 0x00160000: 0, 0x00160001: -101,
    0x00160100: 204, 0x00160800: 0, 0x00160801: 139, 0x00160900: 746,
    0x00162800: 0, 0x00162801: 520, 0x00162900: 204, 0x00166800: 0,
    0x00166801: 948, 0x00166900: 1210, 0x01060000: -28, 0x01060001: -132,
    0x01060020: 13, 0x01060060: -132, 0x01060100: 290, 0x01060800: 706,
    0x01060801: 706, 0x01060820: 799, 0x01060860: 706, 0x01060900: 682,
    0x01061000: 313, 0x01061001: 96, 0x01061020: -132, 0x01061060: 96,
    0x01061100: 578, 0x01061800: 96, 0x01061801: 404, 0x01061820: 404,
    0x01061860: 593, 0x01061900: 622, 0x01062000: 395, 0x01062001: 125,
    0x01062040: 125, 0x01062100: 518, 0x01062800: 830, 0x01062801: 616,
    0x01062840: 616, 0x01062900: 952, 0x01063000: 722, 0x01063001: 335,
    0x01063040: 335, 0x01063100: 518, 0x01063800: 873, 0x01063801: 696,
    0x01063840: 696, 0x01063900: 1087, 0x01066000: 526, 0x01066100: 1046,
    0x01066800: 953, 0x01066900: 1284, 0x01067000: 844, 0x01067100: 1067,
    0x01067800: 1052, 0x01067900: 1337, 0x01250000: -28, 0x01250002: -146,
    0x01250040: 13, 0x01250042: -184, 0x01250200: 210, 0x01250240: 181,
    0x01250800: 706, 0x01250802: 164, 0x01250840: 799, 0x01250842: 73,
    0x01250a00: 210, 0x01250a40: -21, 0x01251000: 313, 0x01251002: 175,
    0x01251040: 96, 0x01251042: -184, 0x01251200: 740, 0x01251240: 121,
    0x01251800: 370, 0x01251802: 175, 0x01251840: 404, 0x01251842: 73,
    0x01251a00: 860, 0x01251a40: 747, 0x01254000: 395, 0x01254002: 122,
    0x01254200: 286, 0x01254800: 830, 0x01254802: 381, 0x01254a00: 820,
    0x01255000: 722, 0x01255002: 629, 0x01255200: 780, 0x01255800: 873,
    0x01255802: 691, 0x01255a00: 954, 0x01610000: -28, 0x01610002: -106,
    0x01610006: -43, 0x01610200: 210, 0x01610204: 12, 0x01610600: 572,
    0x01610800: 706, 0x01610802: 164, 0x01610806: 43, 0x01610a00: 728,
    0x01610a04: 350, 0x01610e00: 840, 0x01611000: 313, 0x01611002: 175,
    0x01611006: 534, 0x01611200: 740, 0x01611204: 567, 0x01611600: 787,
    0x01611800: 370, 0x01611802: 175, 0x01611806: 534, 0x01611a00: 860,
    0x01611a04: 679, 0x01611e00: 1016, 0x03160000: 14, 0x03160001: -215,
    0x03160008: -59, 0x03160040: -70, 0x03160041: -276, 0x03160048: -276,
    0x03160100: 264, 0x03160140: 41, 0x03160800: 498, 0x03160840: -2,
    0x03160900: 662, 0x03160940: 435, 0x03162800: 673, 0x03162840: 561,
    0x03162900: 1065, 0x03162940: 972, 0x03164000: 587, 0x03164001: 111,
    0x03164008: 111, 0x03164100: 541, 0x03164800: 512, 0x03164900: 1007,
    0x03166800: 952, 0x03166900: 1286, 0x033d0000: 14, 0x033d0002: -106,
    0x033d0040: -70, 0x033d0042: -268, 0x033d0200: 303, 0x033d0240: 41,
    0x033d4000: 587, 0x033d4002: 60, 0x033d4200: 370, 0x03420000: 14,
    0x03420001: -59, 0x03420004: 363, 0x03420005: -153, 0x03420008: -59,
    0x0342000c: -153, 0x03420018: -153, 0x03420100: 264, 0x03420104: 151,
    0x03420400: 260, 0x03420401: 177, 0x03420408: 177, 0x03420420: 177,
    0x03420500: 481, 0x03420800: 498, 0x03420804: 119, 0x03420810: 119,
    0x03420900: 662, 0x03420904: 669, 0x03420910: 669, 0x03420c00: 576,
    0x03420d00: 733, 0x03421400: 720, 0x03421401: 507, 0x03421408: 507,
    0x03421500: 817, 0x03421800: 391, 0x03421900: 705, 0x03421c00: 823,
    0x03421d00: 1075, 0x03422800: 673, 0x03422804: 539, 0x03422900: 1065,
    0x03422904: 883, 0x03422c00: 876, 0x03422d00: 934, 0x03423c00: 953,
    0x03423d00: 1231, 0x03690000: -56, 0x03690002: -106, 0x03690004: 363,
    0x03690006: -318, 0x03690200: 303, 0x03690204: 84, 0x03690400: 260,
    0x03690402: 68, 0x03690600: 470, 0x03691400: 720, 0x03691402: 392,
    0x03691600: 688, 0x07160000: 98, 0x07160008: -130, 0x07160028: -275,
    0x07160100: 556, 0x07160108: 169, 0x07160128: -55, 0x07160800: 455,
    0x07160820: 12, 0x07160900: 682, 0x07160920: 458, 0x07162800: 526,
    0x07162900: 991, 0x07166800: 953, 0x07166900: 1287, 0x073c0000: 98,
    0x073c0002: -70, 0x073c0040: -130, 0x073c0042: -352, 0x073c0100: 556,
    0x073c0102: 179, 0x073c0140: 169, 0x073c0142: -16, 0x073c0200: 439,
    0x073c0240: -22, 0x073c0300: 535, 0x073c0340: 317, 0x073c4000: 455,
    0x073c4002: 122, 0x073c4100: 682, 0x073c4102: 458, 0x073c4200: 452,
    0x073c4300: 788, 0x07680000: 98, 0x07680002: -70, 0x07680006: -70,
    0x07680100: 556, 0x07680102: 179, 0x07680106: 179, 0x07680200: 439,
    0x07680204: 179, 0x07680300: 535, 0x07680304: 398, 0x07680600: 446,
    0x07680700: 647, 0x07681600: 755, 0x07681700: 953,
}


@cache
def labels(g, u, b, r):
    """All relabelings of a face signature, packed as four bytes."""
    def permute(p, x):
        return sum(1 << sum(1 << p[i] for i in bits(w)) for w in bits(x))
    return sorted({(sum(1 << (2-p[2-i]) for i in bits(g)) << 24)
                   | (permute(p, u) << 16) | (permute(p, b) << 8) | permute(p, r)
                   for p in permutations(range(3))})


def star_bill(pairs, triples, top, registry):
    """Choose a minimal external request set after taking free exits.
    Keep ALL absent words of weight at most two in each face record."""
    faces = []
    free = 0
    rescue = {}
    for t, f in triples.items():
        u = local(f, t)
        b = 127 & ~local(top, t)
        base = 8*len(faces)
        faces.append((graph(pairs, t), u, b))
        extra = 15 ^ sum(1 << i for i in t)
        for line in extensions(pairs, t, 2):
            child = line & f
            if child.bit_count() != 1:
                continue
            w = child.bit_length()-1
            private = top & (child | (1 << (w | extra)))
            if private.bit_count() != 1:
                continue
            h = restrict((line ^ child).bit_length()-1, t)
            if b >> h & 1:
                free |= private
            else:
                key = 1 << (base+h)
                rescue[key] = rescue.get(key, 0) | private
    left = top & ~free
    by_word = [[] for _ in range(16)]
    for key, hit in rescue.items():
        for w in bits(hit & left):
            by_word[w].append(key)

    def requests(rest, chosen, owned):
        if not rest:
            yield chosen
            return
        w = (rest & -rest).bit_length()-1
        for key in by_word[w]:
            hit = rescue[key]
            new = [x & ~hit for x in owned]
            if all(new):
                yield from requests(rest & ~hit, chosen | key, new + [hit & rest])

    peak = None
    for req in requests(left, 0, []):
        total = 666*top.bit_count()
        for j, (g, u, b) in enumerate(faces):
            orbit_ = labels(g, u, b, (req >> (8*j)) & 255)
            total += TOLLS[orbit_[0]]
            for z in orbit_:
                registry[z >> 16].add(z)
        if peak is None or total > peak:
            peak = total
    assert peak is not None
    return peak


def check_stars(registry):
    seen = set()
    minimum = 10**6
    for gu, records in registry.items():
        g, u = divmod(gu, 256)
        if gu != labels(g, u, 0, 0)[0] >> 16:
            continue
        toll = {}
        for a in records:
            key = labels(g, u, (a >> 8) & 255, a & 255)[0]
            seen.add(key)
            toll[a] = TOLLS[key]
        for a, b, c in combinations_with_replacement(records, 3):
            union = a | b | c
            safe = (union >> 8) & 255
            if (union & 255) & ~safe:
                continue
            paid = sum(1 for i in range(3) if (g >> (2-i)) & 1
                       and safe & 1 and (safe >> (1 << i)) & 1)
            gap = toll[a]+toll[b]+toll[c] - 84*(4*paid-g.bit_count())
            minimum = min(minimum, gap)
    print(len(seen), 'incidence signatures, minimum star slack:', minimum)
    assert seen == set(TOLLS) and minimum >= 0


def local_checks():
    maxima, table, best = {}, {}, 0
    count = templates = 0
    registry = defaultdict(set)
    peak = -10**6
    for score, layers, _ in instances(4, 4, 2):
        templates += 1
        pairs, triples = layers[2:]
        g = graph(pairs, (0, 1, 2, 3))
        maxima[g] = max(maxima.get(g, 0), score)
        lines = extensions(triples, (0, 1, 2, 3), 2)
        options = list(exits(pairs, triples))
        for top in covers(lines):
            count += 1
            assert all(top & line for line in lines)
            assert all(any(top & line == 1 << w for line in lines)
                       for w in bits(top))
            k = top.bit_count()
            peak = max(peak, star_bill(pairs, triples, top, registry))
            b, r, credit, debit = bill(top, options)
            b0, r0 = table.get(k, (0, 100))
            table[k] = max(b, b0), min(r, r0)
            assert b <= 3*(11-k) and 6-r+b <= 4*(11-k)
            if k == 11:
                assert b == 0 and r >= 6
                for i in range(4):
                    t = tuple(j for j in range(4) if j != i)
                    assert local(top, t) & 127 == 127
            best = max(best, 201*k + 2*credit - debit)
    print(templates, 'triple assignments,', count, 'top covers')
    print('Maximum supply and minimum external demand:', sorted(table.items()))
    print('Maximum weighted expression:', best)
    assert best == 2009
    print('Maximum incidence expression:', peak)
    assert peak == 6479
    check_stars(registry)
    assert len(maxima) == 11
    return maxima


def orbit(g):
    pairs = sets(4, 2)
    return {sum(1 << pairs.index(tuple(sorted((p[i], p[j]))))
                for k, (i, j) in enumerate(pairs) if g >> k & 1)
            for p in permutations(range(4))}


def flags(g):
    def edge(i, j):
        return g >> sets(4, 2).index(tuple(sorted((i, j)))) & 1
    tests = [(0, 3, (2, 0, 0, -1)), (0, 2, (2, 3, 3, -1)),
             (0, 1, (3, 1, 1, -2)), (1, 1, (1, -2, -2, 3)),
             (1, 10, (0, 1, -1, 0))]
    return sum(c * v[edge(i, k)+2*edge(j, k)] * v[edge(i, l)+2*edge(j, l)]
               for i, j, k, l in permutations(range(4))
               for e, c, v in tests if edge(i, j) == e)


def density(maxima):
    assert len(set.union(*(orbit(g) for g in maxima))) == 64
    for g in (0, 1, 3, 7, 11, 12, 13, 15, 30, 31, 63):
        k, = [val for a, val in maxima.items() if g in orbit(a)]
        z = flags(g)
        print('graph, maximum, flag sum:', g, k, z)
        assert z + 24 <= 240*(11-k)


@cache
def relation(g):
    """All four-triple rows permitting eleven, in lexicographic face order."""
    pairs = {t: (6 if g >> j & 1 else 1) for j, t in enumerate(sets(4, 2))}
    # Convert 01 and 10 to padded masks on each actual pair.
    for t in pairs:
        if pairs[t] != 1:
            pairs[t] = sum(1 << (1 << i) for i in t)
    ts = list(combinations(range(4), 3))
    rows = []
    for f in product(*(covers(extensions(pairs, t, 2)) for t in ts)):
        lines = extensions(dict(zip(ts, f)), (0, 1, 2, 3), 2)
        if any(x.bit_count() == 11 for x in covers(lines)):
            rows.append(tuple(local(x, t) for x, t in zip(f, ts)))
    return rows


def compatible(tables):
    """Branch on one triple, using the intersection of its current supports."""
    domain = {}
    for ts, rows in tables:
        if not rows:
            return False
        for t, col in zip(ts, zip(*rows)):
            domain.setdefault(t, set(col)).intersection_update(col)
            if not domain[t]:
                return False
    uncertain = [t for t in domain if len(domain[t]) > 1]
    # Propagate singletons before accepting or branching.
    reduced = [(ts, [r for r in rows if all(x in domain[t]
                                             for x, t in zip(r, ts))])
               for ts, rows in tables]
    if any(len(a[1]) != len(b[1]) for a, b in zip(reduced, tables)):
        return compatible(reduced)
    if not uncertain:
        return True
    t = min(uncertain, key=lambda t: len(domain[t]))
    for x in sorted(domain[t]):
        if compatible(tables + [((t,), [(x,)])]):
            return True
    return False


def threshold():
    # At seven the normalized triple masks follow the 3+3+1 construction.
    for n, complement in [
        (7, [(0,1),(0,2),(1,2),(3,4),(3,5),(4,5)]),
        (8, [(0,1),(0,2),(1,2),(3,4),(3,5),(4,5),(6,7)]),
        (8, [(0,1),(0,2),(1,2),(3,4),(4,5),(5,6),(6,7),(3,7)])]:
        pairs = {p: 1 if p in complement else 6 for p in combinations(range(n), 2)}
        tables = []
        for e in combinations(range(n), 4):
            ts = list(combinations(e, 3))
            rows = relation(graph(pairs, e))
            if n == 7:
                def entry(t):
                    k = sum(pairs[p] == 6 for p in combinations(t, 2))
                    return {0: 1, 2: 105, 3: 102}[k]
                assert tuple(map(entry, ts)) in rows
            tables.append((ts, rows))
        if n == 8:
            assert not compatible(tables)
        print(n, 'pages checked, complement', complement)


def tripartite():
    for parts, expected in [('AAAA',4), ('AAAB',11), ('AABB',11),
                            ('AABC',11), ('ABBC',11), ('ABCC',8)]:
        p = {t: 1 if parts[t[0]] == parts[t[1]] else
             sum(1 << (1 << j) for j in t) for t in sets(4, 2)}
        f = {}
        for t in sets(4, 3):
            k = len({parts[i] for i in t})
            mask = {1: 1, 2: 105, 3: 102}[k]
            f[t] = sum(1 << sum(1 << t[i] for i in bits(w)) for w in bits(mask))
            assert f[t] in covers(extensions(p, t, 2))
        assert max(map(int.bit_count, covers(extensions(f, tuple(range(4)), 2)))) == expected


def replay():
    for n, size, words in [
        (5, 37, [29327, 18531, 5514, 7988, 29742]),
        (5, 26, [17028, 16929, 9222, 8182, 4105]),
        (6, 134, [28123, 29646, 17563, 15057, 19389, 11577, 22654, 26508,
                  26277, 26023, 27763, 15804, 14718, 23118, 27769])]:
        assert len(words) == comb(n, 4)
        tasks = [tuple((i, w >> j & 1) for j, i in enumerate(t))
                 for t, mask in zip(sets(n, 4), words) for w in bits(mask)]
        assert len(tasks) == size
        assert solve(n, 4, 2, tasks) == set(range(size))
        assert not direct(n, 4, tasks)
        for i in range(size):
            assert direct(n, 4, tasks[:i] + tasks[i+1:])
        print(n, 'pages, full loss and', size, 'deletions verified')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('run without -O')
    replay()
    density(local_checks())
    tripartite()
    threshold()
    print('All checks passed.')

