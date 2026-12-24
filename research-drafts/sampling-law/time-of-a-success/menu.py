"""A menu of time labels and a public switching rule for Clock."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q

from clock import Clock, _soft, design


@dataclass(frozen=True)
class Channel:
    first: int
    last: int
    rows: tuple


def _cover(w, price, randomized):
    """Greedily make each interval as long as possible at the stated price."""
    out = []
    start = 0
    while start < len(w):
        end = start
        exponent = 1 if randomized and start else 2
        while end + 1 < len(w) and (w[start] / w[end + 1]) ** exponent <= price:
            end += 1
        out.append((start, end))
        start = end + 1
    return out


def menu(weights, k, m, *, randomize=True):
    """Return squared interval price and <= m public choices of label rule.

    k is the number of success labels. Supply only active weights.
    Positions and channel indices are zero based.
    """
    if k < 1 or m < 1:
        raise ValueError("positive alphabet and number of channels required")
    w = tuple(map(Q, weights))
    k = min(k, len(w))
    price, _, _ = design(w, 1 + m * (k - 1), randomize=randomize)
    blocks = _cover(w, price, randomize)
    channels = []
    for j in range(0, max(1, len(blocks) - 1), max(1, k - 1)):
        group = blocks[j + 1 : j + k]
        first = group[0][0] if j else 0
        last = group[-1][1] if group else len(w) - 1
        matrix = [[Q(1)] + [Q(0)] * (k - 1) for _ in w]
        for b, (start, end) in enumerate(group, 1):
            for i in range(start, end + 1):
                v = _soft(w[i] / w[end]) if randomize else Q(1)
                matrix[i][0] = 1 - v
                matrix[i][b] = v
        # When used as a probe, any even later success should signal progress too.
        for i in range(last + 1, len(w)):
            matrix[i][0], matrix[i][1] = Q(0), Q(1)
        channels.append(Channel(first, last, tuple(map(tuple, matrix))))
    assert len(channels) <= m
    return price, tuple(channels)


def action(channels, state, trial):
    """Even trials take data. Odd ones probe the next channel."""
    return min(state + trial % 2, len(channels) - 1)


def advance(channels, state, trial, reply):
    """None is a failure. Zero is a successful trial with label zero."""
    if reply is None or reply == 0:
        return state
    return action(channels, state, trial)


def replay(weights, channels, n, replies, *, batches=1):
    """Decode an adaptive transcript. n is the active length, unknown to the rule.

    Supply the menu's full weights plus the two population weights, the
    success labels (None on failure), and an optional number of batches
    for a whole-record majority. No trial numbers are skipped.
    """
    if not 1 <= n <= len(channels[0].rows) or len(weights) != len(channels[0].rows) + 2:
        raise ValueError("invalid horizon or weight list")
    k = len(channels[0].rows[0])
    if batches < 1 or any(
        r is not None and (not isinstance(r, int) or not 0 <= r < k) for r in replies
    ):
        raise ValueError("invalid number of batches or label")
    halfway = len(replies) // 2
    state = 0
    for t in range(halfway):
        state = advance(channels, state, t, replies[t])
    c = channels[state]
    if n <= c.first:
        raise ValueError("the supplied transcript reached an impossible state")
    length = min(n, c.last + 1)
    clock = Clock(weights[: length + 2], c.rows[:length])
    start = halfway + halfway % 2
    size = (len(replies) - start + 1) // (2 * batches)
    if size < 1:
        raise ValueError("insufficient data trials")
    records = Counter()
    for b in range(batches):
        first = start + 2 * b * size
        counts = Counter(replies[first : first + 2 * size : 2])
        estimate = clock.decode([Q(counts[j], size) for j in range(k)])
        records[estimate] += 1
    return records.most_common(1)[0][0] + (0,) * (n - length)
