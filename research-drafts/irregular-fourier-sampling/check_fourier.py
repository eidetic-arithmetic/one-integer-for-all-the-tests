"""Adversarial diagnostics for fourier.md. Not a proof. Requires mpmath."""

import itertools
from mpmath import mp


def rectangular_matrix(times, frequencies):
    return mp.matrix([[mp.exp(mp.j * x * y) for y in frequencies] for x in times])


def log_squared_volumes(points, count):
    """Use positive products to avoid cancellation from clustered inputs."""
    answers = []
    for j in range(count + 1):
        pieces = (
            mp.fprod((x - y) ** 2 for x, y in itertools.combinations(subset, 2))
            for subset in itertools.combinations(points, j)
        )
        answers.append(mp.log(mp.fsum(pieces)))
    return answers


def test_grids(times, frequencies, start=1):
    mat = rectangular_matrix(times, frequencies)
    sigmas = mp.svd(mat, compute_uv=False)
    n = min(len(times), len(frequencies))
    s1, s2 = (log_squared_volumes(grid, n) for grid in (times, frequencies))
    coefficients = [mp.mpf(1)] + [mp.mpf(0)] * n
    ratios = []
    for j, sigma in enumerate(sigmas, 1):
        for r in range(j, 0, -1):
            coefficients[r] += sigma**2 * coefficients[r - 1]
        prediction = mp.exp((s1[j] - s1[j - 1] + s2[j] - s2[j - 1]) / 2)
        prediction /= mp.factorial(j - 1)
        if j >= start:
            ratios.append(sigma / prediction)
    gap = (mp.pi**2/3 - (2*mp.pi)**2/15) / mp.hypot(2*mp.pi**2/3, 2*mp.pi)
    for j in range(3, n + 1):
        factorial = mp.fprod(mp.factorial(p) for p in range(j))
        normalized = mp.sqrt(coefficients[j] / mp.exp(s1[j] + s2[j])) * factorial
        assert gap <= normalized <= 1 + mp.mpf("1e-70"), (j, normalized)
    print("shape", mat.rows, mat.cols, "from", start, "ratios",
          mp.nstr(min(ratios), 7), mp.nstr(max(ratios), 7),
          "last sigma", mp.nstr(sigmas[n-1], 7))


def main():
    mp.dps = 240
    tiny = mp.mpf("1e-14")
    times = [tiny*j for j in range(5)] + [1-tiny*j for j in range(6)]
    frequencies = [2*mp.pi*j/9 for j in range(10)]
    test_grids(times, frequencies, 4)
    test_grids(times, [x/2 for x in frequencies])
    # Aperture at 2 pi: coalescing grids force failure in small orders.
    for e in (mp.mpf("1e-3"), tiny):
        grid = [mp.mpf(0), e, mp.mpf(1)]
        test_grids(grid, [2*mp.pi*x for x in grid])
    # Common sensor alias even for distinct positive times and frequencies.
    assert abs(mp.det(rectangular_matrix([1, 3], [-mp.pi/2, mp.pi/2]))) < mp.eps * 20


if __name__ == "__main__":
    main()
