"""All homogeneous tripartite templates, with ties ordered by page."""
from collections import Counter
from itertools import combinations, combinations_with_replacement as multisets, product, permutations
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1] /
    'ops/repo-map-2026-12/reusable-mathematics/continuations'))
from four_bounds import expand, covers, extensions

def patterns(n):
    return list(map(''.join,multisets('ABC',n)))

def masks(key):
    pairs = {p:expand(1 if key[i]==key[j] else 6,p)
             for p in combinations(range(3),2) for i,j in [p]}
    return covers(extensions(pairs,(0,1,2),2))

def local(key,choices):
    faces = list(combinations(range(4),3))
    indices = [patterns(3).index(''.join(key[i] for i in f)) for f in faces]
    scope = sorted(set(indices))
    table = {}
    for values in product(*(choices[i] for i in scope)):
        assignment = dict(zip(scope,values))
        triples = {f:expand(assignment[i],f) for f,i in zip(faces,indices)}
        table[values] = max(map(int.bit_count,covers(extensions(triples,(0,1,2,3),2))))
    return scope,table

def run():
    sizes = dict(A=350683,B=392229,C=257088)
    choices = list(map(masks,patterns(3)))
    rows = []
    for key in patterns(4):
        scope,table = local(key,choices)
        weight = len(set(permutations(key)))*prod(sizes[c] for c in key)
        rows.append((scope,table,weight))
        print(key,sorted(set(table.values())),flush=True)
    profiles = Counter()
    for assignment in product(*choices):
        profile = tuple(table[tuple(assignment[i] for i in scope)] for scope,table,_ in rows)
        profiles[profile] += 1
    best = max(sum(k*w for k,(_,_,w) in zip(p,rows)) for p in profiles)
    winners = [p for p in profiles if sum(k*w for k,(_,_,w) in zip(p,rows))==best]
    print(sum(profiles.values()),len(profiles),best,sum(profiles[p] for p in winners))
    expected = tuple(4 if len(set(k))==1 else {'ACCC':8,'AACC':10}.get(k,11)
                     for k in patterns(4))
    if winners != [expected] or profiles[expected]!=1:
        raise ValueError(winners)
    orbit = {tuple(expected[patterns(4).index(''.join(sorted(k.translate(
        str.maketrans('ABC',''.join(perm))))))] for k in patterns(4))
        for perm in permutations('ABC')}
    remaining = [p for p in profiles if not any(all(x<=y for x,y in zip(p,q)) for q in orbit)]
    print('undominated by orbit',len(remaining),flush=True)
    print('subdivisions',sum(certify(tuple(1057760495-10**8*k for k in p),0) for p in remaining))

def transforms():
    words = patterns(4)
    for corners in [('AA','AB','AC'),('AB','BB','BC'),('AC','BC','CC'),('AB','BC','AC')]:
        matrix = []
        for key in words:
            entries = Counter(words.index(''.join(sorted(term))) for term in
                              product(*(corners['ABC'.index(c)] for c in key)))
            matrix.append(tuple(entries.items()))
        yield matrix

def certify(p,depth):
    if min(p)>0:
        return 0
    if depth>=12:
        raise ValueError(p)
    return 1+sum(certify(tuple(sum(p[i]*m for i,m in row) for row in matrix),depth+1)
                 for matrix in matrices)

matrices = list(transforms())

if __name__=='__main__':
    run()
