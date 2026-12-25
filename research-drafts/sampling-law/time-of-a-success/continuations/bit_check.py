"""Check public reports, the hidden carry and crossings of calendar epochs."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from random import Random

from one_bit import Reader, reconstruct, transmit

WEIGHTS = [Q(1, 1 << e) for e in (3, 6, 9, 14, 21, 32, 48, 72, 108, 162)]


def waiting(target):
    r = Reader(WEIGHTS)
    r._enter(3)
    r.stage, r.target = 2, target
    return r


def carry():
    starts = [(None, 0), (0, 0), (0, 1), (2, 0), (2, 1)]
    steps = 0
    for t, f in starts:
        # Allow either carry at the start. Check every prefix through length 13.
        for word in product((1, 2), repeat=13):
            r, flag = waiting(t), f
            raw = reported = 0
            for x in word:
                assert r.keep
                bit, flag = transmit(r, flag, x)
                r.read(bit)
                raw += x == 2
                reported += r.increment
                assert raw + f == reported + flag and r.stage == 2
                assert r.target is not None or flag == 0
                steps += 1
        # Four repeated inputs reach an opportunity, from every state.
        for x in (1, 2):
            r, flag = waiting(t), f
            for _ in range(4):
                if r.kind == "ask":
                    break
                bit, flag = transmit(r, flag, x)
                r.read(bit)
            assert r.kind == "ask"
            bit, flag = transmit(r, flag, 3)
            r.read(bit)
            assert r.stage == 3 and r.kind == "pilot" and not flag
    print("prefix steps, forced advances", steps, 2*len(starts))


def probabilities():
    tested = 0
    for t, f in [(None, 0), (0, 0), (0, 1), (2, 0), (2, 1)]:
        totals = Counter()
        for word in product((1, 2, 3), repeat=5):
            r, flag = waiting(t), f
            for x in word:
                bit, flag = transmit(r, flag, x)
                r.read(bit)
            if r.stage == 3:
                totals[tuple(word.count(i) for i in (1, 2, 3))] += 1
        for a in range(16):
            for b in range(16-a):
                c = 16-a-b
                mass = sum(n*a**i*b**j*c**k for (i, j, k), n in totals.items())
                assert mass >= c*16**3  # 16^5 * (c/16) / 16
                tested += 1
    print("five-step probability bounds", tested)


def sample(n, seed):
    rng = Random(seed)
    s, r, state = Reader(WEIGHTS), Reader(WEIGHTS), 0
    raw, groups = [], []
    dirty = 0
    for i in range(n):
        a = s.epoch
        x = rng.choices((None, 1, a, a+1, a+2, a+3), (50, 24, 17, 5, 3, 1))[0]
        raw.append(x)
        bit, state = transmit(s, state, x)
        assert state in (0, 1) and (bit is None) == (x is None)
        result = r.read(bit)
        assert result == s.read(bit)
        if result is None:
            continue
        groups.append(result)
        data = [v for v in raw[result.first-1:i] if v is not None]
        assert len(data) == result.epoch**5
        z = [result.order.index(v-a+1 if a <= v <= a+2 else 0) for v in data]
        first = next((v for v in z if v >= 2), None)
        if first is not None:
            assert result.counts == (0, 0, int(first == 2), int(first == 3))
            dirty += 1
        else:
            assert result.counts == (z.count(0), z.count(1), 0, 0)
    assert r.epoch == 3 and 0 < dirty < len(groups)
    counts = reconstruct(groups, (3,), r.successes, rng, cutoff=2)
    assert sum(counts) == r.successes and len(counts) == 2
    print("trials, successes, reports, with first types", n, r.successes, len(groups), dirty)


def final_stage():
    # Force carry intervals through several calendar resets without waiting for
    # the astronomical trial numbers. Preserve all other transition rules.
    class Fast(Reader):
        def _enter(self, a):
            super()._enter(a)
            self.end = 3000*a

    rng = Random(1023)
    steps = crossed = probes = 0
    for j in (1, 2, 3, 4, 5):
        for chance in (0.1, 0.7, 1.0):
            r, state = Fast(WEIGHTS), 0
            discrepancy = 0
            first = None
            for _ in range(17999):
                x = None if rng.random() < .25 else j if rng.random() < chance else 1
                stage, epoch, kind, take = r.stage, r.epoch, r.kind, r.keep
                active = stage == j and epoch >= j
                if active and first is None:
                    first = r.trials+1
                bit, state = transmit(r, state, x)
                r.read(bit)
                assert stage <= r.stage <= j
                if r.stage > stage:
                    probes += kind == "probe"
                    assert x > stage and bit == 1
                if active:
                    steps += 1
                    if take:
                        discrepancy += int(x == j)-r.increment
                    assert discrepancy in (0, 1)
                    if discrepancy:
                        assert state == 1 and r.kind == "count"
                        crossed += epoch != r.epoch
            assert first and r.stage == j
    assert crossed and probes
    print("last-stage trials, carries across resets, probe advances", steps, crossed, probes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    carry()
    probabilities()
    sample(130000, 417)
    final_stage()
