"""Finite witnesses for One Integer. Python 3, no third-party packages."""
from itertools import combinations, product
from math import factorial, prod


def mixed(h):
    return h[0] - h[1] - h[2] + h[3]


def representatives():
    count = 0
    for h in product(*(range(a-18, a+19, 6) for a in [0, 3, -2, 1])):
        assert mixed(h) or mixed([a*a for a in h])
        count += 1
    print("four values:", count)
    count = 0
    for a, b, c in product(*[range(k-12, k+13, 6) for k in [0, 3, -2]]):
        for d, e in combinations(range(-11, 14, 6), 2):
            def test(x):
                return (x-d)*(x-e)
            assert test(a)-test(b)-test(c) or a*test(a)-b*test(b)-c*test(c)
            count += 1
    print("five values, joint split:", count)


def matrices():
    for n in (2, 3, 4):
        values = set()
        count = 0
        for word in product((0, 1), repeat=n*n):
            rows = [word[i*n:i*n+n] for i in range(n)]
            r = all(sum(row) == 1 for row in rows)
            c = all(sum(col) == 1 for col in zip(*rows))
            sign = 0
            if r and c:
                pi = [row.index(1) for row in rows]
                sign = (-1)**sum(i > j for i, j in combinations(pi, 2))
                count += 1
            a = 9*r - 2*c + 6*sign
            assert a % 2 == r and a % 3 == c
            assert a*a == 81*r + 4*c + 84*sign
            assert (3*r-2*c)**2 == 9*r + 4*c - 12*r*c
            values.add(a-6)
        assert count == factorial(n) and values == {-8, -6, -5, 3, 7}
        print("matrix order", n, "words", 2**(n*n), "joint", count)
    candidates = []
    for w,b,c,d in product(range(-12,13,6), range(-21,22,6),
                           range(-20,23,6), range(-18,19,6)):
        if d*d+2*b*c == 0:
            candidates.append(max(map(abs, (w,w+b,w+c,w+b+c+d,w+b+c-d))))
    assert min(candidates) == 8


def local_and_hidden():
    e = {}
    for m in range(2, 501):
        two = m & -m
        e[m] = next(x for x in range(m) if x % two == 1 % two and x % (m//two) == 0)
        assert (e[m]**2-e[m]) % m == 0
        assert all(e[m] % b == e[b] for b in e if m % b == 0)
    for t in range(1, 6):
        sums = []
        for r in range(6):
            vals = [sum(u)+(r-sum(u)) % 6 for u in product(range(6), repeat=t)]
            assert all(a % 6 == r for a in vals)
            sums.append(tuple(sum(a**i for a in vals) for i in range(1,t+1)))
        assert len(set(sums)) == 1
    print("compatible idempotents through 500, hidden moments through 5")


def hierarchy():
    for k in range(2, 8):
        primes = [2,3,5,7,11,13,17][:k]
        M = prod(primes)
        coeffs = [M//p*pow(M//p, -1, p) for p in primes]
        entries = [(sum(a*b for a,b in zip(coeffs,x)), (-1)**(k-sum(x)))
                   for x in product((0,1), repeat=k)]
        for j in range(k+1):
            assert sum(s*v**j for v,s in entries) == (factorial(k)*prod(coeffs) if j==k else 0)
    # One AND gate with two source bits and an acceptance port, subdivided.
    for k in (2, 3, 4):
        # The six port labels are source a, source b, gate in a, gate in b,
        # gate out and the acceptance pin. Put a chain on each port.
        solutions = []
        for word in product((0,1),repeat=6*(k-1)):
            a,b,i,j,o,y = word[:6]
            if not (o == i*j and y):
                continue
            if any(word[t] != word[t-6] for t in range(6,len(word))):
                continue
            A,B,I,J,O,Y = word[-6:]
            if A == I and B == J and O == Y:
                solutions.append((a,b))
        assert solutions == [(1,1)]
    print("CRT interactions k=2..7, one accepting extension k=2..4")


def certificate():
    for p,t in product(range(-13,14), repeat=2):
        y,z = 1-t*p, t**3
        assert y*(1+2*t*p)-y*y*t*p+z*p**3 == 1
        assert y*(1+t*p+t*t*p*p)+z*p**3 == 1
    print("both IPS identities on 729 pairs")


def ranks():
    # Ports of K4, vertex blocks of size 3, edge blocks of size 2.
    ports = [(u,v) for u in range(4) for v in range(4) if u != v]
    blocks = [[{i for i,p in enumerate(ports) if p[0] == u} for u in range(4)],
              [{i for i,p in enumerate(ports) if set(p) == set(e)}
               for e in combinations(range(4),2)]]
    floor = min(max(sum(bool(S & B and B-S) for B in family) for family in blocks)
                for k in range(4,9) for S in map(set,combinations(range(12), k)))
    assert floor >= 1
    print("K4 minimum worst split count", floor)



def digits():
    for a,b in product(range(2), repeat=2):
        choices = [(w,u,v,t) for w,u,v,t in product(range(2), repeat=4)
                   if (u+w-a)%3 == (v+w-b)%3 == (u+v+t-1)%3 == 0]
        assert choices == [(a*b, a-a*b, b-a*b, 1-a-b+2*a*b)]
    for i,j in product(range(3), repeat=2):
        assert (i%2 == j%2) == any(i+2*c == j+2*d for c,d in product(range(2),repeat=2))
    for n,b in ((1,0),(2,0),(2,1),(3,1)):
        row = [2*b]*min(n,2) + [0]*max(0,n-2)
        assert sum(row) == b+3*b
        for z in product(range(2), repeat=n):
            assert (sum(z)%3 == b) == (sum(z) == b)
    print("unique AND extension, binary rows and even carry rule")


def two_digits():
    # Nonlinear triangular change F and a deliberately redundant third name.
    # The successful surface is c=a*b, and the off-surface error has rank one.
    for p in (3,5):
        q = p*p
        fibers = {}
        for x,y in product(range(q),repeat=2):
            a,b = (x-y*y)%q,y
            c = a*b%q
            assert (a+b*b)%q == x
            fibers.setdefault((a%p,b%p,c%p), []).append((a,b,c,x,y))
        assert len(fibers)==p**2
        for points in fibers.values():
            a,b,c,x,y = points[0]
            directions = set()
            for A,B,C,X,Y in points:
                da,db,dc,dx,dy = [(v-u)//p for u,v in zip(points[0],(A,B,C,X,Y))]
                assert (da+2*b*db-dx)%p == 0 and db == dy
                error = dc-b*da-a*db
                assert error%p == 0
                directions.add((dx%p,dy%p))
            assert len(directions) == p**2
            for u,v in product(range(p), repeat=2):
                da,db = u-2*b*v,v  # solve pins with dc fixed at zero
                e = -b*da-a*db
                result = (da+2*b*db+db+e, da+2*b*db-db+2*e)
                assert (result[1]-(u-v)-2*(result[0]-(u+v)))%p == 0
    print("Walsh shear, all lifts modulo 9 and 25, rank-one feedback defect")


def minor_sum(rows):
    # Pfaffian via expansion in the first row, for small orders only.
    if len(rows)%2:
        rows = [r+[0] for r in rows]+[[0]*len(rows[0])+[1]]
    def pair(a,b):
        return sum(a[i]*b[j]-b[i]*a[j] for i,j in combinations(range(len(a)),2))
    def pf(R):
        if not R:
            return 1
        return sum((-1)**(j+1)*pair(R[0],R[j])*pf(R[1:j]+R[j+1:])
                   for j in range(1,len(R)))
    return pf(rows)


def six_values():
    for n in range(2,7):
        A = [[(7*i+3*j+i*j*j+5)%17-8 for j in range(n)] for i in range(n)]
        total = 0
        signs = set()
        for js in product(range(n),repeat=n):
            k = next((i for i,j in enumerate(js) if j in js[:i]), n)
            if k < n:
                sign = (-1)**sum(i>j for i,j in combinations(js[:k],2))
                signs.add(sign)
                total += sign*prod(row[j] for row,j in zip(A,js))
        assert signs == ({1} if n==2 else {-1,1})
        predicted = 0
        for k in range(1,n):
            full = minor_sum(A[:k])
            for j in range(n):
                drop = minor_sum([r[:j]+r[j+1:] for r in A[:k]])
                predicted += A[k][j]*(full-drop)*prod(map(sum,A[k+1:]))
        assert total == predicted
    cells = [[-6],[-3,9],[-8,4],[7]]
    for i,cell in enumerate(cells):
        assert all((v%2,v%3)==(i%2,i//2) for v in cell)
    assert [mixed([sum(v**d for v in cell)//len(cell) for cell in cells])
            for d in range(1,5)] == [0,0,0,-1800]
    print("first repetition vs Pfaffian orders 2..6, mixed powers 0 0 0 -1800")


def totals():
    E = [-6,-5,-2,0,3,4]
    lam = [-1,2,-3,3,-2,1]
    keys = [e%2+2*(e%3) for e in E]
    def masses(hist):
        return [sum(m for m,k in zip(hist,keys) if k==i) for i in range(4)]
    assert masses(lam) == [2,-2,-2,2]
    def powers(hist):
        return [sum(a*e**d for a,e in zip(hist,E)) for d in range(6)]
    assert powers(lam) == [0]*5+[2160]
    hist = []
    mu = [a-(2,-2,-2,2)[k]*(j==keys.index(k)) for j,(k,a) in enumerate(zip(keys,lam))]
    B = [max(-m,0) for m in mu]
    for i in range(4):
        H = [b+2*(j==keys.index(i))+(i==3)*mu[j] for j,b in enumerate(B)]
        assert min(H)>=0 and masses(H)==[x+2*(k==i) for k,x in enumerate(masses(B))]
        hist.append(H)
    assert list(map(mixed,zip(*hist))) == lam
    assert list(map(mixed,zip(*map(powers,hist)))) == powers(lam)
    print("six-value histograms, K=2, mixed powers through five", powers(lam))




def fourth_alternatives():
    from fractions import Fraction as Q
    admissible = [a for a in range(-10, 11) if a%3 < 2]
    total = exceptional = 0
    def key(a):
        return a%2 + 2*(a%3)
    examples = {}
    patterns = set()
    for E in combinations(admissible,6):
        cells = [[a for a in E if key(a)==i] for i in range(4)]
        if not all(cells):
            continue
        total += 1
        patterns.add(tuple(map(len,cells)))
        l = {a:Q(1,prod(a-b for b in E if b!=a)) for a in E}
        sums = [sum(l[a] for a in c) for c in cells]
        assert sum(sums)==0
        if sum(map(len,cells[::2]))==3:
            residue = sums[0]+sums[2]
            assert residue.denominator%2 and residue.numerator%4 == 2
        if sums[1]+sums[3] or sums[2]+sums[3]:
            continue
        exceptional += 1
        assert tuple(map(len,cells)) in ((2,1,2,1),(1,2,1,2))
        theta = {a:l[a]/sums[key(a)] for a in E}
        assert any(2*theta[c[0]]!=1 for c in cells if len(c)==2)
        for j in range(5):
            means = [sum(theta[a]*a**j for a in c) for c in cells]
            assert mixed(means)==0
            for c in cells:
                for a in c:
                    delta = int(a == c[0])-theta[c[0]]
                    assert a**j == means[key(a)]+delta*(c[0]**j-c[-1]**j)
                    if len(c)==2:
                        z=theta[c[0]]
                        assert delta**2 == (1-2*z)*delta+z*(1-z)
        examples[E] = theta
    assert len(patterns)==10
    assert [E for E in examples if max(map(abs,E))<=6]==[(-6,-5,-2,0,3,4)]
    assert examples[-6,-5,-2,0,3,4][-6]==Q(-1,2)
    assert examples[-8,-6,-3,1,4,6][-6]==Q(3,4)
    print("legal six-point sets in [-10,10]",total,"patterns",len(patterns),"exceptions",exceptional)


def simultaneous_sign():
    # Compare prefix continuation via Pfaffians with direct summation.
    for n in (2,3,4):
        a = [[1+(5*i+i*j+4*j*j)%7 for j in range(n)] for i in range(n)]
        raw = [0]*4
        for word in product(range(2), repeat=n*n):
            rows = [word[i*n:i*n+n] for i in range(n)]
            cols = list(zip(*rows))
            R = all(sum(r)==1 for r in rows)
            C = all(sum(c)==1 for c in cols)
            seq=[]
            for col in cols:
                if sum(col)!=1 or col.index(1) in seq:
                    break
                seq.append(col.index(1))
            sign=(-1)**sum(i>j for i,j in combinations(seq,2))
            raw[R+2*C] += sign*prod(a[i//n][i%n] for i,x in enumerate(word) if x)
        def prefix(j, free, suffix=None):
            # Clear column denominators by summing the minors separately.
            ans=0
            for used in combinations(free,j):
                rows=[[a[i][b] for i in used] for b in range(j)]
                rest=1 if suffix is None else prod(sum(a[i][suffix:]) for i in free if i not in used)
                ans += minor_sum(rows)*rest
            return ans
        I = list(range(n))
        for restrict in ("all","R","C"):
            calc=0
            for j in range(n+1):
                def term(free,k):
                    if restrict=='R':
                        return prefix(j,free,k)
                    factors=[sum(c) if restrict=='C' else prod(x+1 for x in c)
                             for c in list(zip(*a))[k:]]
                    return prefix(j,free)*prod(factors)
                calc+=term(I,j)
                if j<n:
                    calc-=sum(a[i][j]*term([r for r in I if r!=i],j+1) for i in I)
            assert calc=={"all":sum(raw),"R":raw[1]+raw[3],"C":sum(raw[2:])}[restrict]
        assert raw[3]==prefix(n,I)
    print("one signing on four cells, Pfaffian prefix checks orders 2..4")


def prime_and_questions():
    from fractions import Fraction
    # Every ternary quadratic in two variables. Count using actual derivative ranks.
    grid=list(product(range(3),repeat=2))
    for a,b,c,d,e,f in product(range(3),repeat=6):
        good=[(x,y) for x,y in grid if (a*x*x+b*x*y+c*y*y+d*x+e*y+f)%3==0]
        def rank(x,y):
            return int(bool((2*a*x+b*y+d)%3 or (b*x+2*c*y+e)%3))
        assert sum(Fraction(3,2)**rank(x,y) for x,y in good)<=9
    # Verify fiber weights and Frobenius at both precisions.
    for x,y in grid:
        lifts={((a+b*b)%9,(a*a+b)%9) for a,b in product(range(9),repeat=2)
               if (a%3,b%3)==(x,y)}
        assert len(lifts)==3**(1+int((1-4*x*y)%3!=0))
        assert ((x+y)**3-x**3-y**3)%3==0
    # One-hot questions on a 3 by 3 block, tested as original paired weights.
    for x in grid:
        for y in grid:
            v=0
            for choice in product(range(3),repeat=2):
                R=1
                C=int(len(set(choice+(2,)))==3)
                lift=3*R-2*C+6*(choice[0]-choice[1])
                if choice==x and choice==y:
                    v+=lift**4
            assert v%2==int(x==y)
    print("729 ternary quadratics, 9 derivative fibers and 81 address pairs")


def propagation():
    assert (2+2)%3 == 1 and (1+2)%3 == 0
    options=[z for z in product(range(3),repeat=2) if sum(z)%3==1]
    assert options==[(0,1),(1,0),(2,2)]
    for B in range(1,9):
        for pairs in product(options,repeat=B):
            ok=all(2 not in pairs[i-1] or all(x%2==0 for x in pairs[i]) for i in range(B))
            if ok:
                assert sum(p.count(2) for p in pairs) in (0,2*B)
    print("private pin edits and complement propagation cycles 1..8")



if __name__ == "__main__":
    representatives()
    matrices()
    local_and_hidden()
    hierarchy()
    certificate()
    ranks()

    digits()
    two_digits()
    six_values()
    totals()
    fourth_alternatives()
    simultaneous_sign()
    prime_and_questions()
    propagation()
