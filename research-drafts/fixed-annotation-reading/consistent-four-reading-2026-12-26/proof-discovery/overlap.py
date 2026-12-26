"""Shared triple masks on a complete tripartite pair graph."""
from itertools import combinations, product
from functools import lru_cache
from pages import masks, covers, extensions, expand

@lru_cache(None)
def score(m):
    triples = {f:expand(x,f) for f,x in zip(combinations(range(4),3),m)}
    return max(map(int.bit_count,covers(extensions(triples,(0,1,2,3),2))))

def tables(colors):
    def key(f):
        return ''.join(colors[i] for i in f)
    for four in combinations(range(len(colors)),4):
        faces = list(combinations(four,3))
        options = [masks(key(f)) for f in faces]
        yield four,faces,{m:score(m) for m in product(*options)}

def solve(colors):
    import z3
    s = z3.Solver()
    var = {}
    for f in combinations(range(len(colors)),3):
        domain = masks(''.join(colors[i] for i in f))
        var[f] = {x:z3.Bool(str((f,x))) for x in domain}
        s.add(z3.PbEq([(v,1) for v in var[f].values()],1))
    rows = list(tables(colors))
    flags = {}
    def allowed(faces,table,target):
        return z3.Or([z3.And([var[f][x] for f,x in zip(faces,m)])
                      for m,k in table.items() if k>=target])
    for four,faces,table in rows:
        if max(table.values())!=11:
            raise ValueError(four)
        flags[four] = z3.Bool(str(four))
        s.add(z3.Implies(flags[four],allowed(faces,table,11)))

    def trial(skip=None,limit=0):
        assumptions = [v for f,v in flags.items() if f!=skip]
        if limit:
            assumptions.append(allowed(*next((fs,tbl) for f,fs,tbl in rows if f==skip),limit))
        result = s.check(*assumptions)
        if result==z3.unknown:
            raise RuntimeError(s.reason_unknown())
        if result==z3.unsat:
            return None
        model = s.model()
        assignment = {f:next(x for x,v in opts.items() if z3.is_true(model[v]))
                      for f,opts in var.items()}
        values = {f:tbl[tuple(assignment[g] for g in fs)] for f,fs,tbl in rows}
        if any(k<(limit if f==skip else 11) for f,k in values.items()):
            raise ValueError(values)
        return tuple(assignment.values())

    witness = trial()
    print(colors,'all',witness,flush=True)
    if (witness is None) != (colors=='AAABBCC'):
        raise ValueError('unexpected feasibility')
    if witness is None:
        seen = set()
        for f in flags:
            key = ''.join(colors[i] for i in f)
            if key in seen:
                continue
            seen.add(key)
            repair = trial(f,10)
            print(key,repair,flush=True)
            if (repair is not None) != (key=='BBCC'):
                raise ValueError('unexpected unit defect')

if __name__=='__main__':
    for key in ['AABBCC','AAABBC','AAABBBC','AAABBCC']:
        solve(key)
