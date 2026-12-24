"""A streaming binary question rule for a growing record.

Use one-based dates, success labels 0 and 1, and None for failure.
The rule reads weights only through two beyond its current stage.
Use a sequence with exact rational entries, evaluated on demand if needed.
Only the decoder receives the active horizon. No trial budget is required.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil, isqrt

from folded_rule import Grid


@dataclass(frozen=True)
class Question:
    kind: str
    stage: int

    def answer(self, time):
        """Produce a label at the encoder, including a reported failure."""
        if time is None:
            return None
        if self.kind == "look ahead":
            return int(time > self.stage)
        return int(time == self.stage - (self.kind == "previous"))


def near_grid(h, yes, step, k):
    """Distance from yes/h to an integer multiple of step is <= step/(100*k)."""
    u = h * step.numerator
    v = (yes * step.denominator) % u
    return 100 * k * min(v, u - v) <= u


def parameters(weights, stage):
    a, b, c = (Q(weights[i]) for i in range(stage - 1, stage + 2))
    if not (a <= Q(1, 8) and 0 < 8 * c <= b and 8 * b <= a):
        raise ValueError("need positive weights starting at most 1/8, dropping eightfold")
    if b**2 > a**3 or c**2 > b**3:
        raise ValueError("need w[i+1]^2 <= w[i]^3")
    step = a / (a // (b + 4 * c))
    return step, a / step**2, max(2, stage)


def nearest(weights, stages, value):
    """Closest legal sum through stages. Success probabilities are ordered."""
    total = sum((Q(weights[i]) for i in range(stages)), start=Q(0))
    digits = []
    for index in range(stages):
        step, _, _ = parameters(weights, index + 1)
        level = Q(weights[index]) // step
        total -= Q(weights[index])
        count = max(0, min(level, round((value - total / 2) / step)))
        digits.append(count)
        value -= count * step
    return tuple(digits)


class Recorder:
    def __init__(self, weights):
        self.weights = weights
        self.trials = 0
        self.stage = self.scale = 0
        self._enter()

    def _enter(self):
        self.stage += 1
        prior = self.scale
        self.step, self.scale, self.k = parameters(self.weights, self.stage)
        self.start = ceil(16 * self.k**4 * self.scale)
        r = prior * self.scale
        self.warm = 1 + isqrt((r.numerator - 1) // r.denominator) if r else 0
        self.previous = self.used = 0
        self.data = self.yes = self.other = self.probes = 0
        self.pending = False
        self.prefix = Question("previous", self.stage)
        self.current = Question("current", self.stage)
        self.probe = Question("look ahead", self.stage)

    @property
    def question(self):
        if self.used < self.warm:
            return self.prefix
        return self.probe if self.pending else self.current

    def observe(self, reply):
        if reply not in (None, 0, 1):
            raise ValueError("supply None on failure or one success bit")
        self.trials += 1
        if self.used < self.warm:
            self.used += 1
            self.previous += reply == 1
        elif self.pending:
            self.probes += 1
            self.pending = False
            if reply == 1:
                self._enter()
        else:
            self.data += 1
            self.yes += reply == 1
            self.other += reply == 0
            self.pending = (
                self.data >= self.start
                and self.data % self.k != 0
                and near_grid(self.data, self.yes, self.step, self.k)
            )

    def decode(self, horizon):
        j, n = self.stage, horizon
        if not 1 <= j <= n:
            raise ValueError("reported a later success beyond the supplied horizon")
        if not self.data:
            return (0,) * n
        levels = Q(self.weights[j - 1]) // self.step
        freq = Q(self.other, self.data)
        if j < n:
            last = min(levels, round(Q(self.yes, self.data) / self.step))
            return (*nearest(self.weights, j - 1, freq), last) + (0,) * (n - j)
        last = Grid(self.data, self.step, levels, weighted=not self.probes)(self.yes)
        if j >= 2:
            d, before, _ = parameters(self.weights, j - 1)
            c = self.trials / self.scale
            if c**4 <= self.scale / before:
                upper = Q(self.weights[j - 2]) // d
                previous = max(0, min(upper, round(Q(self.previous, self.used) / d)))
                return (*nearest(self.weights, j - 2, freq - previous * d), previous, last)
        return (*nearest(self.weights, j - 1, freq), last)


def questions(weights):
    """Send back public replies to get successive questions."""
    recorder = Recorder(weights)
    while True:
        reply = yield recorder.question
        recorder.observe(reply)
