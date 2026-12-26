"""Verify the optimal four-page template deficit on the 3+3+3 pair graph."""
from itertools import combinations, product
from pathlib import Path
import os
import subprocess
import tempfile

from overlap import masks, score, tables
from cube_check import check_tables


def permute(mask, order):
    return sum(1 << sum(((word >> i) & 1) << j for j, i in enumerate(order))
               for word in range(8) if mask >> word & 1)


def local_data():
    mono, two, three = map(masks, ('AAA', 'AAB', 'ABC'))
    if (mono, two, three) != ((1, 22), (22, 24, 103, 105), (22, 60, 90, 102, 104)):
        raise ValueError("Unexpected mask ordering")
    if any(permute(x, (1, 0, 2)) != x for x in two):
        raise ValueError("A repeated-color pair is ordered")

    # AAAB, AABB, AABC. The row for AAAB is indexed by the omitted A
    # page, so its least significant digit describes the pair (1, 2).
    for w in mono:
        for x in product(two, repeat=3):
            yield 11 - score((w, *x))
    for x, y, u, v in product(two, repeat=4):
        yield 11 - score((x, y, permute(u, (2, 0, 1)), permute(v, (2, 0, 1))))
    for x, u in product(two, repeat=2):
        for p, q in product(three, repeat=2):
            yield 11 - score((x, u, p, q))
    for order in [(0, 1, 2), (1, 0, 2), (2, 0, 1), (0, 2, 1)]:
        for p in three:
            yield three.index(permute(p, order))


def witness():
    colors = 'AAABBBCCC'

    def choice(face):
        a, b, c = face
        key = ''.join(colors[i] for i in face)
        if len(set(key)) == 1:
            return 22 if key == 'AAA' else 1
        if key == 'ABC':
            return 60
        if (key == 'AAB' and b == 1) or (key == 'AAC' and b == 2):
            return 22
        return 105

    deficits = [11 - row[tuple(map(choice, faces))]
                for _, faces, row in tables(colors)]
    if sorted(deficits) != [0] * 111 + [1] * 15:
        raise ValueError(deficits)
    print("Witness gives deficit", sum(deficits), flush=True)


def controls():
    """Old inequalities stop at seven. The old construction is sharp on 332."""
    losses = {(0,1,6,7), (0,2,5,8), (0,3,4,8), (1,2,4,8),
              (1,3,5,8), (2,3,6,7), (4,5,6,7)}
    for i, j in combinations(range(9), 2):
        if i//3 == j//3:
            continue
        exceptional = tuple(x for x in range(9) if x//3 in (i//3, j//3) and x not in (i,j))
        ordinary = sum(i not in row and j not in row for row in losses)
        if ordinary + (exceptional in losses) < 2:
            raise ValueError("seven-page inequality violated")
    for colors, expected in [('AAABBBCC', 3), ('AAABBBCCC', 18)]:
        def homogeneous(face):
            key = ''.join(colors[i] for i in face)
            return 22 if key == 'ACC' else {1: 1, 2: 105, 3: 102}[len(set(key))]

        loss = sum(11 - row[tuple(map(homogeneous, faces))]
                   for _, faces, row in tables(colors))
        if loss != expected:
            raise ValueError((colors, loss))
    print("Seven units pass all 27 old inequalities. Old losses on 332 and 333: 3, 18.")


if __name__ == '__main__':
    controls()
    witness()
    print("Independent cover checks", check_tables(), flush=True)
    data = list(local_data())
    if min(data) < 0 or max(data) > 5:
        raise ValueError("Outside the expected local score range")
    home = Path(__file__).resolve().parent
    stream = ' '.join(map(str, data)) + '\n' + (home / 'nine-prices.txt').read_text()
    with tempfile.TemporaryDirectory() as scratch:
        binary = Path(scratch) / 'nine'
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3',
                        str(home / 'nine.cpp'), '-o', str(binary)], check=True)
        subprocess.run([str(binary)], input=stream, text=True, check=True)
