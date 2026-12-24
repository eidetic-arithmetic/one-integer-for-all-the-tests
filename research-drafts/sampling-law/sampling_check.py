"""Compare the two-test certificate with the vertices of the entire feasible region."""
from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def certificate(tests):
    single = []
    for theta, delta in tests:
        a = abs(2*theta-1)
        if delta >= a and a != 1:
            single.append((delta-a)/(1-a))
        else:
            single.append((delta-a)/(1+a))
    pairs = [((2*z-1)*d-(2*t-1)*e)/(2*(z-t))
             for (t, d), (z, e) in product(tests, repeat=2)
             if t < F(1, 2) < z]
    return max(single+pairs)


def vertices(tests):
    inequalities = [(t, 1-t, d) for t, d in tests]
    inequalities += [(F(a), F(b), F(-1)) for a, b in ((1, 0), (0, 1), (-1, 0), (0, -1))]
    values = []
    for (a, b, c), (d, e, f) in combinations(inequalities, 2):
        det = a*e-b*d
        if det:
            x, y = (c*e-b*f)/det, (a*f-c*d)/det
            if all(i*x+j*y >= k for i, j, k in inequalities):
                values.append((x+y)/2)
    return min(values)


def main():
    grid = list(product([F(i, 6) for i in range(7)], [F(i, 3) for i in range(-3, 4)]))
    count = 0
    rng = Random(24365)
    for tests in [*(combinations(grid, 1)), *(combinations(grid, 2)),
                  *(rng.choices(grid, k=3+i % 8) for i in range(300))]:
        assert certificate(tests) == vertices(tests), tests
        count += 1
    print(count, "exact mixture tests")


if __name__ == "__main__":
    main()
