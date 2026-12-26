"""Finite checks of the dilation, cell counts and staggered split schedules."""

from fractions import Fraction
from itertools import product
from math import factorial, gcd, prod


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def minkowski(first, second):
    return {add(x, y) for x in first for y in second}


def power(alphabet, n):
    result = {(0,) * len(next(iter(alphabet)))}
    for _ in range(n):
        result = minkowski(result, alphabet)
    return result


def simplex(p, degree):
    if p == 0:
        yield ()
        return
    for i in range(degree + 1):
        for tail in simplex(p - 1, degree - i):
            yield (i, *tail)


def check_simplex():
    # X is the fine integer sum, BASE a possible coarse sum.  During a
    # block X/g - BASE belongs to the simplex of radius p + t/g.
    tested = distinct = 0
    for p, g in product((1, 2, 3), (2, 3, 4)):
        reserve = set(simplex(p, p))
        unit = tuple(simplex(p, 1))
        full = set(simplex(p, p * g))
        for t in range(g):
            for offset in simplex(p, p * g + t):
                assert tuple(i // g for i in offset) in reserve
                tested += 1
        for offset in simplex(p, (p + 1) * g):
            candidates = [a for a in unit
                          if tuple(v - g*i for i, v in zip(a, offset, strict=True)) in full]
            assert candidates
        for marks in (unit, unit[::2], tuple(simplex(p, 2))):
            coarse = minkowski(marks, reserve)
            fine = minkowski([tuple(g*i for i in x) for x in marks],
                             tuple(simplex(p, (p+1)*g - 1)))
            assert len(fine) <= (g**p) * len(coarse)
            distinct += 1
    print(f"Simplex: {tested} intermediate offsets and {distinct} union counts")


def check_lattices():
    # The vertices of a 2 by 3 rectangle generate a lattice of index
    # six in the full grid. Extra marks generate all missing residues.
    vertices = set(product((0, 2), (0, 3)))
    dense = vertices | {(1, 0), (0, 1)}
    checked = 0
    for g in range(1, 10):
        lengths = (2*g, 3*g)
        reps = set(product(range(2*g), range(3*g)))
        assert len(reps) == 6 * g**2
        # All reps have a word with at most 5g-2 marks and zero padding.
        assert all(sum(point) <= 5*g-2 for point in reps)
        for depth in (1, 2, 4):
            base = power(vertices, depth)
            expanded = minkowski({(g*x, g*y) for x, y in base}, reps)
            assert len(expanded) == len(reps) * len(base)
            checked += 1
        if gcd(g, 6) == 1:
            residues = {(2*x % g, 3*y % g) for x, y in product(range(g), repeat=2)}
            assert len(residues) == g**2
    # A common translation absorbs the (+/-1) rounding error box:
    # after translation by (1,1), use h vertex letters for the
    # coordinate quotients capped at h, then <=4 unit letters.
    for h in range(1, 13):
        target = set(product(range(2*h + 3), range(3*h + 3)))
        assert target <= power(dense, h + 4)
        checked += 1
    print(f"Lattice cosets and translated box containment: {checked} cases")


def charge(b, phase, r):
    halvings, remainder = divmod(phase + r, b)
    return 2**halvings * (b + remainder)


def interval_checks():
    for n in range(2, 101):
        cap = 4 * (n - 1)
        assert Fraction(cap, n+1) <= 4 <= Fraction(cap, n-1)
        for g in (1, 2, 3, 11):
            delay = g * (n - 1)
            actual = 2 if delay == 1 else 4 * (delay - 1)
            assert actual <= g * cap
    print("Primitive segment brackets: 99 delays")


def split_schedule():
    tests = 0
    for p in range(1, 21):
        for q in range(1, 4*p+1):
            bound = Fraction(2**(q+1)*factorial(2*p-1), q**p*factorial(p-1))
            for scale in (1, 2, 7):
                b = p * scale
                r = q * scale
                for phase in range(b):
                    count, size = 1, b + phase
                    for _ in range(r):
                        size += 1
                        if size == 2*b:
                            count *= 2
                            size = b
                    assert count * size == charge(b, phase, r)
                maxima = max(prod(charge(b, u + i*scale, r) for i in range(p))
                             for u in range(scale))
                assert maxima <= bound * r**p
                endpoint = prod(charge(b, (i+1)*scale, r) for i in range(p))
                assert endpoint == bound * r**p
                tests += 1
    assert Fraction(2**4 * factorial(3), 3**2) == Fraction(32, 3) < 16
    print(f"Offset product bounds: {tests} exact schedules in dimensions 1 through 20")


if __name__ == "__main__":
    check_simplex()
    check_lattices()
    interval_checks()
    split_schedule()
