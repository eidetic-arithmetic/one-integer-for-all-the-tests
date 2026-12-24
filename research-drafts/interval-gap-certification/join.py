"""Two expressions in a displacement x. Return the tail operator and its defect.

Each line is a rate followed by polynomial coefficients in ascending order:
    rate c0 c1 ...
It stands for exp(rate*x) times sum c_i*x**i. Use one line per term,
fractions allowed. A line with just / separates the x<0 and x>0 formulas.
Run 'python3 -B join.py < input'. Output coefficients ascend in D.
"""
import sys
from fractions import Fraction as F
from math import comb, factorial


def piece(lines):
    parts = {}
    for line in lines:
        if not line.strip():
            continue
        rate, *c = map(F, line.split())
        if not c:
            raise ValueError("missing coefficients")
        result = parts.setdefault(rate, [])
        result.extend([F(0)]*(len(c)-len(result)))
        for i, ci in enumerate(c):
            result[i] += ci
        while result and not result[-1]:
            result.pop()
    return {r: c for r, c in parts.items() if c}


def parse(text):
    rows = [s.strip() for s in text.splitlines()]
    i = rows.index("/")
    return piece(rows[:i]), piece(rows[i+1:])


def jet(tail, j):
    return sum(comb(j, i)*factorial(i)*c[i]*r**(j-i)
               for r, c in tail.items() for i in range(min(j+1, len(c))))


def analyze(left, right):
    roots = [r for r in sorted(left.keys() | right.keys())
             for _ in range(max(len(left.get(r, [])), len(right.get(r, []))))]
    p = [1]
    for r in roots:
        p = [a-r*b for a, b in zip([0]+p, p+[0])]
    jumps = [jet(right, j)-jet(left, j) for j in range(len(roots))]
    q = [sum(p[i]*jumps[i-j-1] for i in range(j+1, len(p))) for j in range(len(roots))]
    while q and not q[-1]:
        q.pop()
    return roots, p, jumps, q or [0]


def card(left, right):
    roots, p, jumps, q = analyze(left, right)
    def seq(row):
        return "["+", ".join(map(str, row))+"]"
    return (f"Tail calculation. D differentiates the displacement. Rates with multiplicity {seq(roots)}.\n"
            f"P(D)=product of D-r over these rates. Ascending coefficients {seq(p)}.\n"
            f"Right minus left derivatives at the join, starting at order zero: {seq(jumps)}.\n"
            f"P(D)K=Q(D)delta_0 as distributions. Q ascending coefficients {seq(q)}.\n"
            "Each derivative of a jump contributes the jump times a point mass.\n"
            "For each r the legal sample shift T_h satisfies\n"
            "(T_h-exp(rh))g(t)=integral from 0 to h of exp(r(h-v)) (D-r)g(t+v) dv.\n"
            "The identity also holds on distributions. The product of the left sides is a polynomial in T_h.")


if __name__ == "__main__":
    print(card(*parse(sys.stdin.read())))
