"""Four readings from a growing library. Verify both density bounds.

This needs only the standard library and the neighboring profiles.py and
fixed.py. The integer arrays below are inputs. No optimization is needed.
"""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
from math import prod

from profiles import bits, covers, extensions, instances


def restrict(words, order):
    """Reindex a family on a triple in the given order."""
    return sum(1 << sum(((w >> j) & 1) << i for i, j in enumerate(order))
               for w in bits(words))


def expand(words, indices):
    return sum(1 << sum(1 << indices[i] for i in bits(w)) for w in bits(words))


def construction():
    # Change only the mask on ACC. The two C's see a single A.
    sizes = dict(A=350683, B=392229, C=257088)
    total = sum(sizes.values())
    price = 0
    mass = 0
    for colors in combinations_with_replacement("ABC", 4):
        p = {s: expand(1 if colors[s[0]] == colors[s[1]] else 6, s)
             for s in combinations(range(4), 2)}
        triples = {}
        for t in combinations(range(4), 3):
            letters = "".join(colors[i] for i in t)
            h = {1: 1, 2: 105, 3: 102}[len(set(letters))]
            if letters == "ACC":
                h = 22
            triples[t] = expand(h, t)
            assert triples[t] in covers(extensions(p, t, 2))
        k = max(w.bit_count() for w in covers(extensions(triples, tuple(range(4)), 2)))
        name = "".join(colors)
        assert k == (4 if len(set(colors)) == 1 else {"ACCC": 8, "AACC": 10}.get(name, 11))
        multiplicity = len(set(permutations(colors)))
        units = multiplicity * prod(sizes[c] for c in colors)
        mass += units
        price += k * units
        print(name, "top", k)
    assert mass == total**4
    a, b, c = sizes.values()
    assert 11*mass-price == 7*(a**4+b**4+c**4)+12*a*c**3+6*a*a*c*c
    assert Fraction(price, mass) > Fraction(1057760495, 10**8)
    print("lower bound", Fraction(price, mass))


# Given an ordered initial pair, the two further edge bits and a triple
# mask name a column. Columns in different arrays are never multiplied.
SCALE = 100_000

KEYS_0 = (
    (0, 0, 1), (0, 0, 22), (0, 1, 20), (0, 1, 25), (0, 1, 37),
    (0, 1, 41), (1, 0, 18), (1, 0, 25), (1, 0, 67), (1, 0, 73),
    (1, 1, 22), (1, 1, 24), (1, 1, 103), (1, 1, 105),
)
ROWS_0 = (
    (0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1),
    (-1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0),
    (11, -44, 0, 0, 0, 0, 0, 0, 0, 0, 5, -16, -4, -5),
    (-7459, -2294, 1722, 2259, 1900, 1588, 1722, 2259, 1900, 1588, -699, -4985, 17716, 3403),
    (-7553, -863, -10192, 5815, 18345, 41617, -10192, 5815, 18345, 41617, -815, -36, -14899, 3459),
    (0, 0, 2830, -23680, 48261, -28233, -2830, 23680, -48261, 28233, 0, 0, 0, 0),
    (0, 0, 32717, -58885, -12367, 31528, -32717, 58885, 12367, -31528, 0, 0, 0, 0),
    (2593, 1592, 19873, -72124, 271, 17167, 19873, -72124, 271, 17167, 183, -5417, 11404, -1178),
    (-39559, 10638, -6278, -11113, 52773, -33940, -6278, -11113, 52773, -33940, -5396, -54983, -35643, 18221),
    (-56574, 5986, 52680, 15410, -50091, 17675, 52680, 15410, -50091, 17675, -7030, -52805, -49772, 25991),
    (0, 0, 98914, 20818, -42682, -80503, -98914, -20818, 42682, 80503, 0, 0, 0, 0),
    (-42642, -68855, 116288, 18748, 72741, -15873, 116288, 18748, 72741, -15873, 159, 164555, -24377, 19061),
    (0, 0, -129179, -112919, -120418, -124081, 129179, 112919, 120418, 124081, 0, 0, 0, 0),
    (-244998, -125207, -143969, -61160, -79899, -25895, -143969, -61160, -79899, -25895, -19208, 149224, -34184, 111457),
)

KEYS_1 = (
    (0, 0, 6), (0, 0, 37), (0, 0, 67), (0, 0, 97), (0, 1, 22),
    (0, 1, 36), (0, 1, 91), (0, 1, 105), (1, 0, 22), (1, 0, 61),
    (1, 0, 66), (1, 0, 105), (1, 1, 22), (1, 1, 60), (1, 1, 90),
    (1, 1, 102), (1, 1, 104),
)
ROWS_1 = (
    (0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 1, 0, 1, -1, 0, 0),
    (0, 0, 0, 0, -1, 0, 0, 0, -1, 0, 0, 0, 0, -1, -1, 1, 0),
    (0, 0, 0, 0, -6, -4, -3, -2, -6, -3, -4, -2, -13, 4, 4, 1, -9),
    (0, 0, 0, 0, 26, -17, 6, -19, 26, 6, -17, -19, -33, 0, 0, 45, 40),
    (0, 0, 0, 0, -110, 112, -345, -84, 110, 345, -112, 84, 0, -1, 1, 0, 0),
    (10, 85, -85, 3, -29788, 27576, 26627, -32943, 29780, -26619, -27580, 32939, 5, -6107, 6113, 2, 1),
    (-56712, -890, -889, -14516, 23408, 10235, -23250, 11593, 23419, -23260, 10224, 11606, -26374, -16471, -16468, -14250, -8835),
    (0, 77428, -77428, 0, -22268, -2539, 2202, 16490, 22268, -2201, 2539, -16489, -1, 18859, -18860, 0, 0),
    (-23051, -36760, -36760, 118123, 839, 10571, 4367, 426, 839, 4367, 10571, 426, -9573, -588, -588, -534, -21),
    (1079, 8288, 8286, 12097, -14483, 19973, -80597, -24428, -14483, -80597, 19973, -24428, 44030, 20330, 20330, 41445, 27082),
    (-77071, 87816, 87816, 49376, 2384, -38625, 21077, -12002, 2384, 21078, -38625, -12002, 51708, 6203, 6203, 23371, -38551),
    (-22799, 42476, 42477, 27224, -69510, -45674, -19565, 43744, -69510, -19565, -45675, 43743, -57200, 2218, 2217, -105003, 168598),
    (0, 69821, -69821, 0, 73229, -73479, -16980, -122547, -73230, 16981, 73479, 122548, 0, -100951, 100951, -1, 1),
    (-1, -51898, 51898, 0, -151044, -193628, -5497, -38003, 151043, 5497, 193630, 38003, 0, 42534, -42533, 0, 1),
    (-141876, 19582, 19582, -56073, -89296, 174435, 101936, -50106, -89298, 101937, 174433, -50107, -54474, 66342, 66343, 65442, 71072),
    (-216388, -180670, -180670, -115464, -70734, -146707, 22319, -26487, -70734, 22320, -146707, -26487, 158394, 44585, 44585, 26943, 30876),
)


def gram(keys, rows):
    assert len(keys) == len(set(keys))
    assert all(len(r) == len(keys) for r in rows)
    cols = dict(zip(keys, zip(*rows)))
    return {(a, b): sum(x*y for x, y in zip(cols[a], cols[b])) for a in keys for b in keys}


def upper():
    tables = [gram(KEYS_0, ROWS_0), gram(KEYS_1, ROWS_1)]
    largest = max(v for table in tables for (x, y), v in table.items() if x == y)
    assert largest < 10*SCALE**2
    seen, peak, tests = set(), 0, 0
    for k, layers, _ in instances(4, 4, 2):
        pairs, triples = layers[2:]
        tests += 1

        def edge(i, j):
            return int(pairs[tuple(sorted((i, j)))] != 1)

        def column(i, j, h):
            mask = restrict(triples[tuple(sorted((i, j, h)))], (i, j, h))
            key = (edge(i, h), edge(j, h), mask)
            seen.add((edge(i, j), key))
            return key

        price = 24*k*SCALE**2
        for i, j, h, l in permutations(range(4)):
            price += tables[edge(i, j)][column(i, j, h), column(i, j, l)]
        peak = max(peak, price)

    assert tests == 2769 and len(seen) == 31
    assert peak == 2561462428392
    limit = Fraction(peak, 24*SCALE**2)
    assert limit < Fraction(10672761, 10**6)
    print("templates", tests, "largest diagonal", largest, "upper bound", limit)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    construction()
    upper()
