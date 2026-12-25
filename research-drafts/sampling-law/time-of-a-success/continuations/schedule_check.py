"""Direct replay on small trials and exact exposure counts on very long clocks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from random import Random

from success_schedule import exposures, pack, question, reply, unpack, windows


def clock(exponents):
    return [Q(1, 1 << e) for e in exponents]


def replay():
    w = clock([3, 6, 9, 14, 21, 32, 48, 72, 108, 162])
    through = 8200
    rng = Random(158)
    cases = 0
    for labels in (2, 3, 4, 6):
        data = [()] + [question(w, t, labels) for t in range(1, through+1)]
        for t, assignments in enumerate(data[1:], start=1):
            assert len(assignments) == len(set(assignments)) < labels
            for j, i in enumerate(assignments, 1):
                assert reply(assignments, i) == j
            assert reply(assignments, None) is None
            assert reply(assignments, 30) == 0
        for _ in range(180):
            lo = rng.randrange(1, through)
            hi = rng.randrange(lo, min(through, lo+500)+1)
            target = set(rng.sample(range(1, 11), rng.randrange(8)))
            direct = Counter(tuple(sorted(target.intersection(v))) for v in data[lo:hi+1])
            assert exposures(w, lo, hi, target, labels) == direct
            cases += 1
    print("exposure replays", cases)
    tests = 0
    for size in range(1, 4):
        for counts in product(range(16), repeat=size):
            word = pack(counts)
            assert unpack(word, size) == counts
            assert unpack(word+(0, 1), size) == counts
            assert all(unpack(word[:k], size) is None for k in range(len(word)))
            tests += 1
    print("complete, padded and all incomplete private messages", tests)


def long():
    for d in (2, 3):
        for e in (32, 128, 1024, 4096):
            # Shift the experiment to dates 3 onward. The powers alternate
            # between 3 and 3/2 along the active triple in the second clock.
            exponents = [3, 6, e, 4*e, 16*e, 64*e, 256*e] if d == 2 else [
                3, 6, e, 3*e, 9*e//2, 9*e, 18*e, 36*e, 72*e
            ]
            N = 1 << (5*e if d == 2 else 19*e//4)
            w = clock(exponents)
            targets = tuple(range(3, 3+d))
            assert tuple(i for i, a, b in windows(w, N) if a <= N <= b) == targets
            for K in (2, 3, 4):
                groups = exposures(w, 1, N, targets, K)
                amounts = [sum(n for sites, n in groups.items() if i in sites) for i in targets]
                share = min(1, Q(K-1, d))
                differences = [abs(a - share*N) for a in amounts]
                assert max(differences) * 2**(e//8) < N
                print(d, e, K, N.bit_length(), *(round(float(Q(a, N)), 9) for a in amounts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    replay()
    long()
