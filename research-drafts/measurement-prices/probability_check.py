"""Experiments on the two alternations in probability-futures.tex."""
from itertools import combinations
from random import Random

from mpmath import mp

mp.dps = 80


def dot(a, b):
    return mp.fdot(a,b)


def polynomial(d, q, future):
    # Solve for the free contacts. Start q=1 with a Chebyshev polynomial.
    D, r = d-1, d-q
    b = mp.cospi(mp.mpf(1)/(2*D))
    nodes = [(b-mp.cospi(mp.mpf(j)/D))/(1+b) for j in range(q, D)] + [mp.one]
    signs = [(-1)**j for j in range(r-1,-1,-1)]

    def coeffs(t):
        return mp.lu_solve([[x**k for k in range(q, d)] for x in t], signs)

    def grad(*x):
        c = coeffs(list(x)+[mp.one])
        return [mp.fsum(k*ck*s**(k-1) for k, ck in enumerate(c,q)) for s in x]

    if r > 1:
        pts = list(mp.findroot(grad,nodes[:-1],tol=mp.mpf('1e-62')))
        nodes = pts + [mp.one]
    assert 0 < nodes[0] and nodes == sorted(nodes)
    c = coeffs(nodes)
    M = mp.fsum(w*u**q*mp.polyval(list(reversed(c)),u) for w,u in future)
    L = mp.fsum(w*u**q*mp.fprod(u-x for x in nodes) for w,u in future)
    A = c[r-1]
    R = 2*mp.root(mp.factorial(D)*A, D)
    scaled = [R*(1-mp.cospi(mp.mpf(j)/d)) for j in range(1,d)]
    K = D*R/d*L*A
    return M, K, scaled + [K/D] + nodes[:-1]



def challenge(d, q, E, nodes, rates, c, apply, mat, b, dual):
    # Fix a new spectrum. On each choice of signs for weights and time
    # values, a nonzero vertex of the unit variation ball uses k-q-1
    # sample zeros if k rates remain. Exercise all choices of these zeros.
    rng = Random(5040 + 100*d + q)
    trials = 0
    for k in range(q+1, d+1):
        for n in range(12):
            scale = [rates[-1]*mp.mpf("1.03"), 5*rates[-1], 3, 32][n % 4]
            z = sorted([mp.zero] + [scale*j/1000 for j in rng.sample(range(1, 1001), k-1)])
            powers = [[(-v)**i for v in z] for i in range(q)]
            values = [[mp.exp(-v*t) for v in z] for t in nodes]
            for omit in combinations(range(len(nodes)), k-q-1):
                rows = powers + [values[i] for i in omit] + [[1] + [0]*(k-1)]
                mass = mp.lu_solve(rows, [0]*(k-1)+[1])
                target = abs(dot(mass, [apply(v, 0) for v in z]))
                bound = E*mp.fsum(map(abs, mass)) + mp.fsum(
                    abs(c[q+i]*dot(mass, row)) for i, row in enumerate(values))
                assert target <= bound*(1 + mp.mpf("1e-40"))
                trials += 1

    # A single extra atom can destroy the same inequality. Retain all
    # sample values and the moment equalities by altering the old weights.
    extra = 3*rates[-1]
    assert dual(extra) > E
    rhs = [(-extra)**j for j in range(q)] + [mp.exp(-extra*t) for t in nodes]
    corr = mp.lu_solve(mat, rhs)
    size = min(abs(x)/(1+abs(y)) for x, y in zip(b, corr))/2
    changed = b - size*corr
    assert max(map(abs, mat*(changed-b) + size*mp.matrix(rhs))) < mp.mpf("1e-60")
    gain = (dot(changed-b, [apply(v, 0) for v in rates]) + size*apply(extra, 0)
            - E*(mp.fsum(map(abs, changed)) - mp.fsum(map(abs, b)) + size))
    assert gain > 0 and abs(gain/size - dual(extra) + E) < E*mp.mpf("1e-36")
    print("  signed competitors", trials, "extra-atom excess / E", mp.nstr(gain/E, 6))



def equations(d, q, h, future, parameters, show=False):
    D, r = d-1, d-q
    signs = [(-1)**j for j in range(r-1,-1,-1)]
    alpha = [mp.zero]+list(parameters[:D])
    rho = parameters[D]
    nodes = list(parameters[d:])+[mp.one]
    rates = [h*x for x in alpha]
    eps, E = h**D, h**d*rho
    mat = mp.matrix([[(-x)**k for x in rates] for k in range(q)]
                    + [[mp.exp(-x*t) for x in rates] for t in nodes])
    b = mp.lu_solve(mat, [0]*q+[eps*s for s in signs])

    def apply(x, n):
        return mp.fsum(w*(-u)**n*mp.exp(-u*x) for w,u in future)

    y = [apply(x,0) for x in rates]
    c = mp.lu_solve(mat.T,[z-E*(-1)**j for j,z in enumerate(y)])

    def response(t, n=0):
        return dot(b, [(-x)**n*mp.exp(-x*t) for x in rates])

    def dual(x, n=0):
        return apply(x,n) - dot(c, [(-1)**n*mp.ff(k,n)*(-x)**(k-n) if k >= n else 0
                                     for k in range(q)]
                                    + [(-t)**n*mp.exp(-t*x) for t in nodes])

    if show:
        assert all((-1)**j*x > 0 for j,x in enumerate(b))
        assert all(s*c[q+i] > 0 for i,s in enumerate(signs))
        assert 0 < nodes[0] and nodes == sorted(nodes) and alpha == sorted(alpha)
        risk = dot(b, y)
        assert abs(risk - eps*mp.fsum(abs(c[k]) for k in range(q,d))-E) < mp.mpf("1e-55")
        print('  alpha', mp.nstr(alpha, 8),'b',mp.nstr(list(b),7))
        print('  times',mp.nstr(nodes,8),'sample dual',mp.nstr(list(c)[q:],8))
        print('  rho',mp.nstr(rho,8),'risk/eps',mp.nstr(risk/eps,14),
              'far dual ratio',mp.nstr(dual(2*rates[-1])/E,8))
        for j in range(301):
            t = mp.mpf(j)/300
            assert abs(response(t)) <= eps*(1+mp.mpf('1e-42'))
            assert abs(dual(t*rates[-1])) <= E*(1+mp.mpf('1e-42'))
        for j,x in enumerate(rates):
            assert abs(dual(x)-(-1)**j*E) < E*mp.mpf('1e-40')
        if d == 2:
            assert abs(2*risk - mp.fsum(w*(1-(1-2*eps)**u) for w,u in future)) < mp.mpf("1e-47")
        challenge(d, q, E, nodes, rates, c, apply, mat, b, dual)
        return risk/eps
    return [dot(b,[(-1)**j for j in range(d)])-1]+[
        dual(x,1)/eps for x in rates[1:]]+[response(t,1)/eps for t in nodes[:-1]]


def run(d, q, dates, hs):
    future = [(mp.mpf(w),mp.mpf(u)) for w,u in dates]
    M, K, start = polynomial(d,q,future)
    print('d',d,'q',q,'dates',dates,'M',mp.nstr(M,10),'K',mp.nstr(K,10))
    last = mp.inf
    for value in hs:
        h = mp.mpf(value)
        def eq(*a):
            return equations(d,q,h,future,a)
        z = list(mp.findroot(eq,start,tol=mp.mpf('1e-53'),maxsteps=24))
        assert max(map(abs,eq(*z))) < mp.mpf('1e-47')
        val = equations(d,q,h,future,z,True)
        error = abs(1-(M-val)/(h*K))
        assert error < last or error < mp.mpf('1e-40')
        last = error
        print('  h',value,'correction ratio',mp.nstr((M-val)/(h*K),11),
              'scaled second term',mp.nstr((val-M+h*K)/h**2,10))



def exploration():
    """Optional numerical search in gap coordinates, with no fitted angles."""
    import numpy as np
    from scipy.optimize import minimize

    for d in range(2, 13):
        r = np.arange(d-1, 0, -1)

        def data(y):
            raw = np.exp(np.r_[y, 0])
            a = np.r_[0, np.cumsum(raw/(r@raw))]
            gaps = abs(a[:, None]-a)+np.eye(d)
            return a, 1/np.prod(gaps, axis=1), gaps

        def objective(y):
            a, weights, gaps = data(y)
            grad = np.sum(-(weights[:, None]+weights)/gaps*np.sign(a[:, None]-a), axis=1)
            h = np.cumsum(grad[::-1])[::-1][1:]
            return np.log(weights.sum()), (np.diff(a)*(h/weights.sum()+(d-1)*r))[:-1]

        y = [] if d == 2 else minimize(
            objective, np.zeros(d-2), jac=True, method='BFGS', options={'gtol': 1.e-11}
        ).x
        found = data(y)[0]
        exact = (1-np.cos(np.pi*np.arange(d)/d))/(d-1)
        gap = max(abs(found-exact))
        assert gap < 1.e-7
        print("d", d, "maximum deviation", format(gap, ".3g"))



if __name__ == '__main__':
    import sys
    if '--search' in sys.argv:
        exploration()
    for d,q in [(2,1),(4,1),(4,2),(4,3),(6,1),(6,3),(6,5)]:
        run(d,q,[(1,2)] if q==1 else [('0.75','1.5'),('0.25','2.5')],
            ('0.005','0.001','0.0002'))
