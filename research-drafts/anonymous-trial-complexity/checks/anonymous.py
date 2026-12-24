"""Small exhaustive tests of anonymous action recovery."""
from itertools import product, combinations

def requirements(a):
    return frozenset((i,j) for i,x in enumerate(a) if x>=0
                     for j,y in enumerate(a) if j>=i and y>=0 and (i==j or y!=x))

def actions(n,r):
    seen = {}
    for a in product(range(-1,r),repeat=n):
        if max(a)>=0:
            seen[requirements(a)] = a
    return list(seen.values())

def succeeds(catalogue,rows):
    for aa in product(catalogue, repeat=len(rows[0])):
        out={tuple(a[x] for x,a in zip(row,aa)) for row in rows}
        if len(out)==len(rows) and all(min(v)>=0 for v in out):
            return True
    return False

def run():
    for n,r in [(3,2),(4,3)]:
        if r==2:
            old=[tuple(-1 if x==i else 0 for x in range(n)) for i in range(n)]
            old.append((0,1,-1))
            a=(0,)*n
            groups=[(i,) for i in range(n)]
        else:
            a=(0,0,1,1)
            groups=list(product(range(2),range(2,4)))
            old=[tuple(2 if x in pair else v for x,v in enumerate(a)) for pair in groups]
            old.append((0,1,2,-1))
        new=old+[a]
        z=range(r)
        for h in (1,2):
            tags=list(product(z,repeat=h))
            for sub in combinations(groups,min(len(groups),len(tags))):
                rows=[(x,)+t for g,t in zip(sub,tags) for x in g]
                assert succeeds(new,rows)
                assert succeeds(old,rows)==(h==1)
        print("Sharp tag separation",n,r,"at width 3")
    catalogues=actions(3,2)
    checked=0
    for W in combinations(catalogues,2):
        if max(len(set(a)-{-1}) for a in W)!=2: continue
        z=next(pair for pair in combinations(range(3),2)
               if succeeds(W,[(x,) for x in pair]))
        for a in catalogues:
            demands=requirements(a)
            groups=[ij for ij in demands if ij[0]!=ij[1]]
            if not groups: groups=[(i,) for i,j in demands]
            rows=[(x,)+tag for g,tag in zip(groups,product(z,repeat=2)) for x in g]
            assert succeeds(W,rows)==any(demands<=requirements(b) for b in W)
            checked+=1
    print("Exhaustive three-letter partition tests",checked)

if __name__=="__main__":
    run()
