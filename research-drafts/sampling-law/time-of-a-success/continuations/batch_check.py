"""Exhaustive private states, independent replay and exact mark completion."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import comb
from random import Random

from batches import Reader, block_size, complete, state_count, transition, transmit
from last_question import parameters


def tables():
    for width in (2, 3):
        b = block_size(width)
        assert comb(b+width, width) <= 2**b
        assert all(comb(r+width, width) > 2**r for r in range(1, b))
        # Independently generate reachable states and their meanings, beginning
        # at *every* possible preceding histogram, not just the first word.
        zero = (0,)*(width+1)
        limit = comb(b+width, width)
        layer = {word: (word, zero) for word in range(limit)}
        checks, counts = 0, []
        for phase in range(b):
            assert set(layer) == set(range(state_count(width, phase)))
            counts.append(len(layer))
            next_layer = {}
            for state, (suffix, hist) in layer.items():
                for cell in range(width+1):
                    checks += 1
                    bit, new = transition(width, phase, state, cell)
                    expected, rest = divmod(suffix, 2**(b-1-phase))
                    assert bit == expected
                    h = tuple(x+(i == cell) for i, x in enumerate(hist))
                    value = (rest, h)
                    assert next_layer.setdefault(new, value) == value
            layer = next_layer
        assert set(layer) == set(range(limit))
        words = [layer[z][1] for z in range(limit)]
        assert len(set(words)) == limit and words == sorted(words)
        print("slots, block length, phase sizes, transitions", width, b, counts, checks)


def replay(width, exponents, trials, seed):
    w = [Q(1, 2**e) for e in exponents]
    labeler, reader = Reader(w, width), Reader(w, width)
    rng = Random(seed)
    state, raw = 0, []
    reports, all_successes, changes, modes = [], 0, [], Counter()
    b = reader.size
    for t in range(1, trials+1):
        # A sudden later date, an older background and stretches of failures.
        limit = 1 if t < 350 else (width if t < 70000 else width+1)
        date = rng.choice([None]*8+[1, rng.randrange(1, limit+1), limit])
        raw.append(date)
        bit, state = transmit(labeler, state, date)
        assert (bit is None) == (date is None)
        all_successes += date is not None
        old = reader.stage
        report = reader.read(bit)
        assert labeler.read(bit) == report
        assert reader.question == labeler.question
        assert 0 <= state < state_count(width, reader.phase)
        if old != reader.stage:
            assert reader.stage == old+1 <= limit
            changes.append((t, reader.stage))
        if report:
            q = report.question
            a = q.first
            assert (a == 1 or (a-1)**4*parameters(w, a-1)[1] < report.start)
            assert report.start <= a**4*parameters(w, a)[1]
            marks = [z for z in raw[report.start-1:report.end] if z]
            assert len(marks) == b
            assert report.start == (reports[-1].end+1 if reports else 1)
            assert report.count(q.stage) == marks.count(q.stage)
            expected = sum(x > q.stage and (q.tracking or x < a+width) for x in marks)
            assert report.later() == expected
            if not q.tracking:
                for i in range(a, a+width):
                    assert report.count(i) == marks.count(i)
            reports.append(report)
            modes[q.tracking] += 1
        # Counts missing from a prefix after decoding all available reports.
        assert 0 <= all_successes-b*len(reports) < 2*b
    assert len(modes) == 2 and reader.stage == width+1
    print("replay", width, trials, all_successes, len(reports), dict(modes), changes)


def delay():
    # The last date can enter the window after many trials. Before then
    # even its repeated occurrence may be assigned to the remainder cell.
    w = [Q(1, 2**e) for e in (3, 6, 9, 14, 21, 32, 48, 72, 108)]
    tests, tight = 0, 0
    for width in (2, 3):
        b = block_size(width)
        for last in range(2, width+3):
            j = last-width
            release = int(j**4*parameters(w, j)[1]) if j > 0 else 0
            for offset in range(b):
                reader, state = Reader(w, width), 0
                count = 0
                for t in range(1, release+2*b*last+2):
                    date = last if t > release-offset else None
                    bit, state = transmit(reader, state, date)
                    reader.read(bit)
                    count += t > release
                    if reader.stage == last:
                        break
                assert reader.stage == last and count <= b*(2*last-1)
                tight += count == b*(2*last-1)
                tests += 1
    print("adversarial delay cases, tight", tests, tight)


def extend(dist, p, pseudo=None):
    out = defaultdict(Q)
    for h, w in dist.items():
        probs = p if pseudo is None else [
            Q(v+pseudo, sum(h)+len(h)*pseudo) for v in h
        ]
        for i, prob in enumerate(probs):
            out[h[:i]+(h[i]+1,)+h[i+1:]] += w*prob
    return out


class Ticket:
    """Select one specified point of a finite uniform draw."""
    def __init__(self, value):
        self.value = value

    def randrange(self, size):
        assert 0 <= self.value < size
        return self.value


def restoration():
    # Compare ordered one-at-a-time prediction to fresh iid draws at
    # *every* output histogram. Include laws on proper faces.
    tests, exact, missed = 0, 0, 0
    rng = Random(110)
    for k in (2, 3, 4, 5):
        for weights in [list(range(1, k+1)), [1]+[0]*(k-1), [1]*(k-1)+[0]]:
            p = [Q(x, sum(weights)) for x in weights]
            for m, r in [(0, 1), (1, 2), (3, 2), (7, 2), (10, 3)]:
                full = {(0,)*k: Q(1)}
                for _ in range(m):
                    full = extend(full, p)
                imputed = raw = full
                for _ in range(r):
                    full = extend(full, p)
                    if all(p):
                        for h in imputed:
                            outcomes = Counter(
                                complete(h, 1, Ticket(x)) for x in range(sum(h)+k)
                            )
                            for i, v in enumerate(h):
                                assert outcomes[h[:i]+(v+1,)+h[i+1:]] == v+1
                    imputed = extend(imputed, p, 1)
                    if m:
                        raw = extend(raw, p, 0)
                lower = Q(comb(m+k-1, k-1), comb(m+r+k-1, k-1))
                assert sum(imputed.values()) == 1
                for h, prob in full.items():
                    if prob:
                        tests += 1
                        assert imputed[h] >= prob*lower
                        exact += imputed[h] == prob*lower
                        missed += bool(m and raw[h] < prob*lower)
                y = complete((m,)+(0,)*(k-1), r, rng)
                assert sum(y) == m+r and y[0] >= m
    assert exact and missed
    print("positive outputs, exact equality, empirical violations", tests, exact, missed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    tables()
    replay(2, (3, 6, 9, 18, 36, 72, 144, 288), 100000, 550)
    replay(3, (3, 6, 9, 14, 21, 32, 48, 72), 140000, 551)
    delay()
    restoration()
