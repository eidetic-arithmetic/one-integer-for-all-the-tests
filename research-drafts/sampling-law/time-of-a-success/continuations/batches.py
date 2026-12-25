"""Report one bit on each success, with bounded private memory.

Only the argument state of transmit is private between trials. Both ends
know the public trial number, the weights and all previous replies. Run
the same Reader at each end. A returned Report describes a *past* batch.
Dates and trials start at one. Failure is None, never a zero bit.

Use width=3 on the general clocks, width=2 under the two-window condition.
"""

from dataclasses import dataclass
from functools import lru_cache
from math import comb

from last_question import parameters


def block_size(width):
    if width not in (2, 3):
        raise ValueError("use two or three date slots")
    return 4 if width == 2 else 7


def state_count(width, phase):
    """Number of possible private states just before the next success."""
    b = block_size(width)
    if not 0 <= phase < b:
        raise ValueError("phase outside batch")
    return comb(phase+width, width)*min(1 << (b-phase), comb(b+width, width))


def _partitions(total, cells):
    if cells == 1:
        yield (total,)
        return
    for i in range(total+1):
        for tail in _partitions(total-i, cells-1):
            yield (i, *tail)


@lru_cache(None)
def _words(width, phase):
    histograms = tuple(_partitions(phase, width+1))
    return histograms, {h: r for r, h in enumerate(histograms)}


@lru_cache(None)
def transition(width, phase, state, cell):
    """Read a cell, emit one old bit and return the next private state."""
    b = block_size(width)
    if not 0 <= state < state_count(width, phase) or not 0 <= cell <= width:
        raise ValueError("invalid state or cell")
    rank, remaining = divmod(state, 1 << (b-phase))
    count = list(_words(width, phase)[0][rank])
    count[cell] += 1
    new = _words(width, phase+1)[1][tuple(count)]
    bit, rest = divmod(remaining, 1 << (b-phase-1))
    return bit, (new << (b-phase-1)) + rest


@dataclass(frozen=True)
class Question:
    first: int
    stage: int
    width: int

    @property
    def tracking(self):
        return self.stage < self.first

    def cell(self, date):
        """Cell zero is the remainder in either mode."""
        if self.tracking:
            return 1 if date == self.stage else 2 if date > self.stage else 0
        j = date-self.first
        return 1+j if 0 <= j < self.width else 0


@dataclass(frozen=True)
class Report:
    start: int
    end: int
    question: Question
    counts: tuple

    def later(self):
        q = self.question
        if q.tracking:
            return self.counts[2]
        return sum(self.counts[2+q.stage-q.first:])

    def count(self, date):
        """Return the exact count, or None if this date was not isolated."""
        q = self.question
        if q.tracking:
            return self.counts[1] if date == q.stage else None
        j = q.cell(date)
        return self.counts[j] if j else None


class Reader:
    """Public state only. Keep a returned report if it is needed later."""

    def __init__(self, weights, width=3):
        self.weights = weights
        self.width, self.size = width, block_size(width)
        self.trials = self.phase = self.word = 0
        self.start, self.stage = 1, 1
        self.prior = None
        self.question = self._next(1)

    def _next(self, i):
        while self.start > i**4 * parameters(self.weights, i)[1]:
            i += 1
        assert self.stage < i+self.width
        return Question(i, self.stage, self.width)

    def read(self, reply):
        self.trials += 1
        if reply is None:
            return None
        if reply not in (0, 1):
            raise ValueError("expected a bit or failure")
        self.word = 2*self.word+reply
        self.phase += 1
        if self.phase != self.size:
            return None
        old = None
        if self.prior is not None:
            words = _words(self.width, self.size)[0]
            if self.word >= len(words):
                raise ValueError("invalid histogram")
            old = Report(*self.prior, words[self.word])
            if old.question.stage == self.stage and old.later():
                self.stage += 1
        elif self.word:
            raise ValueError("initial word must be zero")
        self.prior = (self.start, self.trials, self.question)
        self.start = self.trials+1
        self.question = self._next(self.question.first)
        self.phase = self.word = 0
        return old


def transmit(public, state, date):
    """Return (reply, next state). Do not change public until read(reply)."""
    if date is None:
        return None, state
    return transition(public.width, public.phase, state, public.question.cell(date))


def complete(counts, missing, rng):
    """Rebuild a histogram after erasing fixed positions of iid marks.

    Pass e.g. a random.Random instance. Include an 'other' cell. The new
    law dominates the full iid histogram law times the ratio of numbers
    of possible histograms before and after completion.
    """
    if not counts or missing < 0 or min(counts) < 0:
        raise ValueError("need a nonempty histogram and nonnegative counts")
    ans = list(counts)
    size = sum(ans)+len(ans)
    for n in range(missing):
        u = rng.randrange(size+n)
        for i, v in enumerate(ans):
            u -= v+1
            if u < 0:
                ans[i] += 1
                break
    return tuple(ans)
