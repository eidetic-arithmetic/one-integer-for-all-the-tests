"""Exercise the public switching rule and its claim of reaching every active date."""

from fractions import Fraction as Q
from itertools import product
from math import lcm
from random import Random

from clock import Clock
from menu import _cover, action, advance, menu, replay


def family():
    steps = 0
    choices = 0
    for h in range(1, 8):
        for mode in (0, 1, 2):
            powers = [4]
            for i in range(h + 1):
                x = powers[-1]
                powers.append(
                    (3 * x + 1) // 2 + 2 if mode == 0 else 2 * x if mode == 1 else 4 * x
                )
            w = [Q(1, 2**x) for x in powers]
            for k, m, rnd in product(range(1, 5), range(1, 5), (False, True)):
                price, menu_list = menu(w[:h], k, m, randomize=rnd)
                blocks = _cover(w[:h], price, rnd)
                assert all(a == b for a, b in blocks[3:])
                assert menu_list[-1].last == h - 1
                slots = min(1 + m * (k - 1), h)
                extra = h - slots
                if mode == 2 or (mode == 1 and not rnd) or slots == 1:
                    assert price == (w[0] / w[extra]) ** 2
                if mode == 1 and rnd and 1 < slots < h:
                    assert price == 1 / w[extra - 1] ** 2
                for i in range(h):
                    (target,) = [
                        j for j, c in enumerate(menu_list) if c.first <= i <= c.last
                    ]
                    for state in range(target + 1):
                        q = action(menu_list, state, 1)
                        a = menu_list[q].rows
                        # A later occupied time can force progress. A record
                        # stopping here cannot move us past its channel.
                        if state < target:
                            assert (1 - a[i][0]) ** 2 * price >= Q(64, 81)
                            assert advance(menu_list, state, 1, 1) == state + 1
                        elif q > state:
                            assert all(row[0] == 1 for row in a[: i + 1])
                        assert advance(menu_list, state, 1, 0) == state
                        assert advance(menu_list, state, 1, None) == state
                        assert advance(menu_list, state, 0, 1) == state
                        steps += 1
                    c = menu_list[target]
                    clock = Clock(w[: i + 3], c.rows[: i + 1])
                    norm = clock.gap_squared * clock.w[-1] / clock.d[-1] ** 2
                    assert norm**2 * price >= Q(1, 64**2)
                    if target >= 3:
                        assert norm == 1
                choices += 1
    print("menus, state checks", choices, steps)


def transcripts():
    # Small exact counts, with one batch spoiled. Choose the first
    # successful probe that has strictly positive probability.
    rng = Random(19084)
    w = [Q(1, d) for d in (8, 64, 512, 12288, 2000000)]
    histories = 0
    for k, m in ((1, 1), (2, 1), (2, 2), (3, 2)):
        _, channels = menu(w[:3], k, m)
        for n in range(1, 4):
            model = Clock(w[: n + 2], channels[0].rows[:n])
            for digits in product(*[(0, r) for r in model.L]):
                state = 0
                incoming = []
                for t in range(2 * len(channels)):
                    p = action(channels, state, t)
                    c = Clock(w[: n + 2], channels[p].rows[:n])
                    mass = c.image(digits)
                    reply = next((i for i, x in enumerate(mass) if i and x > 0), None)
                    incoming.append(reply)
                    state = advance(channels, state, t, reply)
                which = next((i for i in reversed(range(n)) if digits[i]), 0)
                assert channels[state].first <= which <= channels[state].last
                data = Clock(w[: n + 2], channels[state].rows[:n]).image(digits)
                size = lcm(8, *(x.denominator for x in data))
                assert all((x * size).denominator == 1 for x in data)
                sample = [i for i, x in enumerate(data) for _ in range(int(x * size))]
                sample += [None] * (size - len(sample))
                rng.shuffle(sample)
                for tail in (0, 1, 2, 3):
                    # Vary where the halfway point lands, also relative to
                    # the parity of the probe schedule.
                    length = 12 * size + tail
                    offset = length // 2
                    seq = incoming + [None] * (length - len(incoming))
                    start = offset + offset % 2
                    assert len(seq[start::2]) // 3 == size
                    seq[start : start + 4 * size : 2] = sample + sample
                    recovered = replay(w, channels, n, seq, batches=3)
                    assert recovered == digits, (
                        k,
                        m,
                        n,
                        digits,
                        state,
                        data,
                        size,
                        tail,
                        recovered,
                    )
                    histories += 1
    print("synthetic transcripts", histories)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    transcripts()
    family()
