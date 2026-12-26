"""Independent exact replay of Pair-Colors. No imports from the search or local tables.

Scan cube subsets directly for private lines. Integrate each labelling by
expanding its own probability over the three independent two-bit coordinates.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod


EDGES = tuple(combinations(range(4), 2))
FACES = tuple(combinations(range(4), 3))


@cache
def covers(faces):
    """All triple masks or just the largest attainable size on the fourth page."""
    n = len(faces)
    words = range(1 << n)
    lines = []
    for coords, face in zip(combinations(range(n), n-1), faces, strict=True):
        def project(w):
            return sum(((w >> i) & 1) << pos for pos, i in enumerate(coords))
        for word in range(1 << (n-1)):
            if (face >> word) & 1:
                lines.append(sum(1 << w for w in words if project(w) == word))
    result = []
    for size in reversed(range(len(words)+1)):
        for members in combinations(words, size):
            selected = sum(1 << m for m in members)
            private = 0
            for line in lines:
                hits = selected & line
                if not hits:
                    break
                if hits.bit_count() == 1:
                    private |= hits
            else:
                if private == selected:
                    if n == 4:
                        return size
                    result.append(selected)
    return tuple(result)


def legal(colors):
    return covers(tuple(1 if i == j else 6 for i, j in combinations(colors, 2)))


def face_mask(colors, vertices, marks):
    if colors == "AAA":
        return 1 if len({marks[pair] for pair in combinations(vertices, 2)}) == 1 else 22
    if colors == "ABC":
        return 60
    if colors[0] == colors[2]:
        return 1
    if colors[:2] == "AA" and marks[vertices[:2]] == colors[2]:
        return 22
    return 105


@cache
def moment(edges):
    """One copy contributes -1 precisely for a difference of 11 in binary."""
    total = sum(prod(-1 if u[i] ^ u[j] == 3 else 1 for i, j in edges)
                for u in product(range(4), repeat=4))
    return Fraction(total, 4**4)**3


def average(edges, factors):
    """Expectation of the product of (a + b h) / 9 on the specified edges."""
    total = Fraction(0)
    for bits in product((0, 1), repeat=len(edges)):
        h = moment(tuple(e for e, b in zip(edges, bits, strict=True) if b))
        total += prod(f[b] for f, b in zip(factors, bits, strict=True)) * h
    return total / 9**len(edges)


def scores(colors):
    aa = [e for e in EDGES if colors[e[0]] == colors[e[1]] == "A"]
    fair, colored = Counter(), Counter()
    for values in product("BC", repeat=len(aa)):
        marks = dict(zip(aa, values, strict=True))
        faces = []
        for vertices in FACES:
            sub = "".join(colors[i] for i in vertices)
            mask = face_mask(sub, vertices, marks)
            if mask not in legal(sub):
                raise ValueError((sub, mask))
            faces.append(mask)
        score = covers(tuple(faces))
        fair[score] += Fraction(1, 2**len(aa))
        colored[score] += average(aa, [(4, 4) if m == "B" else (5, -4) for m in values])
    for dist in (fair, colored):
        if sum(dist.values()) != 1 or min(dist.values()) < 0:
            raise ValueError((colors, dist))
    return fair, colored


def verify():
    # Ordered faces of AABC are AAB, AAC, ABC, ABC.
    control = {(a, b): covers((a, b, 60, 60)) for a, b in product((22, 105), repeat=2)}
    print("Two outside faces of AABC", control)
    cycle = ((0, 1), (1, 2), (2, 3), (0, 3))
    print("Moments", average(cycle, [(-1, 8)]*4), average(EDGES, [(-1, 8)]*6))
    totals = [Fraction(), Fraction()]
    sizes = (Fraction(285334, 10**6), Fraction(14269, 50000))
    for colors in combinations_with_replacement("ABC", 4):
        n, m = colors.count("A"), colors.count("B")
        multiplicity = comb(4, n) * comb(4-n, m)
        for i, dist in enumerate(scores(colors)):
            a = sizes[i]
            weight = multiplicity * a**n * ((1-a)/2)**(4-n)
            totals[i] += weight * sum(v*p for v, p in dist.items())
    print("Independent and correlated means", *totals)
    if totals != [Fraction(21221680128810225063302913, 2000000000000000000000000),
                  Fraction(93984282732099467390736533, 8857350000000000000000000)]:
        raise ValueError("mean score mismatch")


if __name__ == "__main__":
    verify()
