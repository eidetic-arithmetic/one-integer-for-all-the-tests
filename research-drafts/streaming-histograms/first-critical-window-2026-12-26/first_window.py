"""Independent exact checks for the sharp first histogram window."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import factorial, isqrt
from random import Random


def packing(K, g, d, xi, loads):
    """Return exact ideal load corrections and bounded error after packing."""
    width = max(loads)-min(loads)
    assert width <= 2*g*d
    corrections = [F(sum(loads), K)-v for v in loads]
    pending = set(range(K))
    order, prefix = [], []
    total = F(0)
    while pending:
        index = next(i for i in sorted(pending) if total*corrections[i] <= 0)
        pending.remove(index)
        total += corrections[index]
        assert abs(total) <= width
        order.append(index)
        prefix.append(total)
    assert total == 0
    # Check the path orientation independently before quantizing.
    for j, index in enumerate(order):
        previous = prefix[j-1] if j else 0
        assert prefix[j]-previous == corrections[index]

    step = xi*g*d/K
    parts = (F(16)/xi).__ceil__()
    ideal = [F(v) for v in loads]
    noise = [0]*K
    used_arrays = 0
    chunks = []
    for parity in (0,1):
        edges = list(range(parity,K-1,2))
        chunks += [edges[j:j+K//8] for j in range(0,len(edges),K//8)]
    assert len(chunks) <= 14
    for batch in chunks + [[]]*(14-len(chunks)):
        selected = [None]*K
        used = set()
        swaps = []
        for edge in batch:
            distance = round(abs(prefix[edge])/(parts*step))
            assert distance <= K//4
            if not distance:
                continue
            low = next(a for a in range(K-distance) if a not in used and a+distance not in used)
            high = low+distance
            used.update((low,high))
            i,j = order[edge],order[edge+1]
            if prefix[edge] > 0:
                selected[i],selected[j] = high,low
            else:
                selected[i],selected[j] = low,high
            swaps.append((i,j))
        unused = iter(sorted(set(range(K))-used))
        for i in range(K):
            if selected[i] is None:
                selected[i] = next(unused)
        complementary = [K-1-a for a in selected]
        for i,j in swaps:
            complementary[i],complementary[j] = complementary[j],complementary[i]
        assert sorted(selected) == sorted(complementary) == list(range(K))
        for i,(a,b) in enumerate(zip(selected,complementary)):
            ideal[i] += parts*step*(a+b-(K-1))
        # Each distinct noisy physical array has the same ideal index interval.
        # The ideal common shift is omitted, since only deviation from mean matters.
        for pair in range(parts):
            for i,(a,b) in enumerate(zip(selected,complementary)):
                first = ((7*a+11*(used_arrays+2*pair)) % 5-2)*g*g
                second = ((7*b+11*(used_arrays+2*pair+1)) % 5-2)*g*g
                noise[i] += first+second
        used_arrays += 2*parts
    mean = F(sum(loads),K)
    assert sum(ideal) == sum(loads)
    assert max(abs(x-mean) for x in ideal) <= parts*step
    actual = [x+y for x,y in zip(ideal,noise)]
    actual_mean = sum(actual)/K
    assert max(abs(x-actual_mean) for x in actual) <= parts*step+4*used_arrays*g*g


def check_packing():
    rng = Random(116)
    cases = 0
    for K, xi, g in product((24,25,31,36,47,64), (F(1,3),F(3,4),F(1)), (2,5)):
        d = (3*K+1)//2
        patterns = ([0]*(K-1)+[2*g*d], [2*g*d]*(K//2)+[0]*(K-K//2),
                    [rng.randrange(2*g*d+1) for _ in range(K)])
        for loads in patterns:
            packing(K,g,d,xi,loads)
            cases += 1
    print(f"{cases} exact noisy-array packings, including polarized and single-outlier loads.")


def check_groups():
    cases = 0
    for d,g in ((3,2),(4,2),(4,3),(5,2),(5,3)):
        for b in range(1,g+1):
            for centers in permutations(range(d),b):
                external = sorted(set(range(d))-set(centers))
                subsets = [set(s) for size in range(len(external)+1)
                           for s in combinations(external,size)]
                for extras in product(subsets,repeat=b):
                    held = [set(centers[i:])|extra for i,extra in enumerate(extras)]
                    if max(map(len,held))-min(map(len,held)) > g:
                        continue
                    full = {tuple(sorted((j,u,v))) for j,star in zip(centers,held)
                            for u in star for v in range(d)}
                    expanded = set()
                    for k,(j,star) in enumerate(zip(centers,held)):
                        usable = set(range(d))-set(centers[:k])
                        order = sorted(star)+sorted(usable-star)
                        output = [(u,set(order[i:])) for i,u in enumerate(order[:len(star)])]
                        assert [len(S) for _,S in output] == list(range(d-k,d-k-len(star),-1))
                        for start in range(0,len(output),g):
                            chunk = output[start:start+g]
                            marks = [u for u,_ in chunk]
                            for i,(u,S) in enumerate(chunk):
                                assert set(marks[i:]) <= S and not (set(marks[:i]) & S)
                                assert len(chunk[0][1])-len(S) <= g
                                expanded.update(tuple(sorted((j,u,v))) for v in S)
                    assert expanded == full
                    cases += 1
    print(f"{cases} exhaustive grouped-star expansions and regrouping invariants.")


def pi_interval():
    def arctan(x):
        lo = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(24))
        return lo,lo+x**49/49
    a,b = arctan(F(1,5))
    c,d = arctan(F(1,239))
    return 16*a-4*d,16*b-4*c


def profile(d):
    unit = 10**21
    pi_lo,pi_hi = pi_interval()
    # Outward rational mesh values for pi. The Taylor remainder is bracketed
    # by the next positive term on the first quadrant.
    pi_a = (unit*pi_lo).__floor__()
    pi_b = (unit*pi_hi).__ceil__()
    coefficients = [(unit**(2*j)*factorial(2*j+1), 2*j+1) for j in range(13)]

    def sine(x):
        below = above = 0
        for j,(den,power) in enumerate(coefficients[:12]):
            num = x**power
            lo,hi = num//den,-((-num)//den)
            if j%2:
                below -= hi
                above -= lo
            else:
                below += lo
                above += hi
        den,power = coefficients[12]
        above -= (-(x**power))//den
        return below,above

    def bounds(i):
        xlo = pi_a*i//(2*d+1)
        xhi = -((-pi_b*i)//(2*d+1))
        return sine(xlo)[0],sine(xhi)[1]

    lower,upper = bounds(1)
    result = [(F(0),F(0))]
    for j in range(1,d+1):
        lo,hi = bounds(j)
        result.append((F(lo,upper),F(hi,lower)))
    return result


def check_weights():
    cases = 0
    for d,h in ((240,1),(420,2),(1500,2),(4096,4),(8000,4)):
        weights = profile(d)
        G,l = F(h*h,d),1-F(40*h,d)
        W = [(l*s,l*s) if s <= h else (min(l*s,lo-12*G),min(l*s,hi-12*G))
             for s,(lo,hi) in enumerate(weights)]
        assert W[d][0] >= F(d,2)
        assert W[d][0]*(1-F(2*h,d)) >= l*weights[d][1]
        assert weights[h][0]-l*h > 12*G
        loss = F(0)
        for i in range(1,d+1):
            lower,upper = W[i]
            assert lower >= F(i,2) and upper <= weights[i][1]
            if i < d:
                assert 2*lower >= W[i-1][1]+W[i+1][1]
            loss += weights[d+1-i][1]-W[d+1-i][0]
            assert loss <= 16000*G*i
            cases += 1
    # Weight loss from a related group, via the exact lower endpoint for
    # original child weights minus the upper endpoint for their shrunk copies.
    d,a = 8000,F(1,500)
    weights = profile(d)
    for g in (2,4):
        for size in (16,17,130,480,d-g+1):
            saving = sum(weights[d-i][0]-weights[d-k-i][1]
                         for k in range(1,g) for i in range(size))
            assert saving >= a*a*g*g*d/24
    print(f"{cases} rigorous modified-weight positions and 10 complete-group saving bounds.")


def plus(point,i):
    return point[:i]+(point[i]+1,)+point[i+1:]


def finite_game(d,K,horizon):
    """Find exact ordinary width at the stated finite horizon for small cases."""
    def normalize(points):
        minima = [min(v[i] for v in points) for i in range(d)]
        return tuple(sorted(tuple(x-y for x,y in zip(v,minima)) for v in points))

    for cap in range(1,12):
        @cache
        def win(F, depth):
            if not depth:
                return len(F) <= cap
            E = tuple(sorted({plus(v,i) for v in F for i in range(d)}))
            if len(E) > K*cap:
                return False
            if depth == 1:
                return True
            @cache
            def cover(indices, left):
                if not indices:
                    return True
                if len(indices) > left*cap:
                    return False
                for size in range(min(cap,len(indices)),max(1,len(indices)-(left-1)*cap)-1,-1):
                    for rest in combinations(indices[1:],size-1):
                        block = (indices[0],)+rest
                        if win(normalize([E[i] for i in block]),depth-1):
                            pending = tuple(i for i in indices if i not in block)
                            if cover(pending,left-1):
                                return True
                return False
            return cover(tuple(range(len(E))),K)
        if win(((0,)*d,),horizon):
            return cap
    raise RuntimeError("width search exceeded test limit")


def check_finite():
    for d,K,n,expected in ((3,2,4,4),(4,3,4,3),(5,3,3,5),(6,4,3,4)):
        cap = finite_game(d,K,n)
        assert cap == expected,(d,K,n,cap)
        print(f"d={d}, K={K}, horizon={n}: exact finite width {cap}.")


def check_message_schedules():
    # For rates whose exponential p/q is rational, the bit count and
    # the varying weight allowance can be computed with integers alone.
    cases = 0
    for numerator, denominator in ((1,1), (8,7), (7,4), (3,1), (128,1),
                                   (1000,3), (997,101), (129,128)):
        base = F(numerator,denominator)
        for d in (255,997,5000):
            K = (F(637*d,1000) * base).__ceil__()
            q = K / base
            bits, old = 0, F(1)
            product_labels = 1
            for i in range(1,101):
                power = base**i
                next_bits = (power.numerator // power.denominator).bit_length()-1
                assert 2**next_bits <= power < 2**(next_bits+1)
                u = 2**next_bits / power
                batch = next_bits - bits
                labels = K // 2**batch
                assert F(1,2) < u <= 1
                assert d <= 4*labels <= 8*d
                assert labels * u >= (q - 2)*old
                assert labels * 2**batch <= K
                product_labels *= labels
                assert product_labels <= 2*q**i
                bits, old = next_bits, u
                cases += 1
    print(f"{cases} exact bit allocations, capacity checks and variable price bounds.")


if __name__ == "__main__":
    check_packing()
    check_groups()
    check_weights()
    check_finite()
    check_message_schedules()
