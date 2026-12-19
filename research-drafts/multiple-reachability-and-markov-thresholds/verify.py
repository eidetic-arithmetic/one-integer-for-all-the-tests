"""Replay the matrix, schedule realization and polytope certificates exactly."""
from itertools import combinations
from math import comb
import json
import re
from pathlib import Path
import sys

from sympy import Matrix, Poly, Rational, binomial, ceiling, eye, ilcm, prod, symbols
from threshold_solver import solve, maximum_schedule

T=symbols("t")
HERE=Path(__file__).parent


def translation(k):
    return Matrix(k+1,k+1,lambda i,j:comb(j,i) if i<=j else 0)


def chain(k):
    s=k+2
    E=eye(s-1).col_join(Matrix([[-1]*(s-1)]))
    J=Matrix.ones(s)/s
    D=eye(s)[:-1,:]*(eye(s)-J)
    U=translation(k)
    B=E*U*D
    norm=max(sum(abs(x) for x in B.col(j)) for j in range(s))
    rho=1/(4*s*(1+ceiling(norm)))
    M=J+rho*B
    assert D*E==eye(s-1) and E*D==eye(s)-J
    assert Matrix.ones(1,s)*M==Matrix.ones(1,s) and M*Matrix.ones(s,1)==Matrix.ones(s,1)
    assert min(M)>Rational(3,4*s) and rho*norm<Rational(1,4)
    assert M*E==rho*E*U
    return M,E,U,rho,norm


def coeffs(poly,k):
    return Matrix([poly.nth(i) for i in range(k+1)])


def probability(E,c):
    size=E.rows
    scale=1/(4*size*(1+sum(abs(v) for v in c)))
    mu=Matrix.ones(size,1)/size+scale*E*c
    assert min(mu)>0 and sum(mu)==1
    return mu,scale


def matrix_and_nine():
    times=[2,4,7,11,16,22,29,37,46]
    q=Poly(-prod((4*(T-n))**2-1 for n in times),T)
    M,E,U,rho,norm=chain(18)
    v=coeffs(q,18)
    mu,scale=probability(E,v)
    N=ilcm(*[x.q for x in M]); A=(N*M).applyfunc(int)
    den=ilcm(*[x.q for x in mu]); numerator=(den*mu).applyfunc(int)
    positive=[]
    for n in range(48):
        residual=(20*numerator[0]-den)
        assert Rational(residual,20*den)==scale*rho**n*q.eval(n)
        if residual>0:
            positive.append(n)
        numerator=A*numerator
        den*=N
    assert positive==times
    assert (U-eye(19))**19==Matrix.zeros(19) and (U-eye(19))**18!=Matrix.zeros(19)
    return {"states":20,"rho":str(rho),"B_one_norm":str(norm),
            "deviation_contraction_bound":str(rho*norm),"common_denominator":int(N),
            "matrix_numerators":[[int(v) for v in A.row(i)] for i in range(20)],
            "initial_distribution":[str(x) for x in mu],"strict_threshold":"1/20","all_visit_times":times}


def continuous_clock():
    _, E, U, _, _ = chain(18)
    s = 20
    J = Matrix.ones(s) / s
    D = eye(s)[:-1,:] * (eye(s) - J)
    N = Matrix(19,19,lambda i,j: j if j == i+1 else 0)
    C = E*N*D
    assert min(C[i,j] for i in range(s) for j in range(s) if i!=j)==-Rational(189,20)
    assert C*Matrix.ones(s,1)==Matrix.zeros(s,1) and Matrix.ones(1,s)*C==Matrix.zeros(1,s)
    # Finite Taylor series for the nilpotent exponential.
    term = eye(19)
    exponential = term
    for i in range(1,19):
        term = term*N/i
        exponential += term
    assert term*N == Matrix.zeros(19) and exponential==U
    day = J+Rational(1,2**400)*E*exponential*D
    assert min(day)>0 and day*E==Rational(1,2**400)*E*U
    assert min((200*(J-eye(s))+C)[i,j] for i in range(s) for j in range(s) if i!=j)==Rational(11,20)
    return {"minimum_C_off_diagonal":"-189/20","day_decay":"2^-400",
            "alternative_rational_generator_minimum_off_diagonal":"11/20"}


def finite_labels(u):
    """Choose distinct positive times by assigning the smaller times distinct residues."""
    d = len(u)
    B = 4*d
    C = B*(2*d+2)
    a = max(range(d), key=u.__getitem__)
    times, slopes = [], []
    for i, x in enumerate(u):
        if i == a:
            times.append(4*d*d if x <= C else x)
            slopes.append(0 if x <= C else 1)
        elif x <= C:
            times.append(i+1)
            slopes.append(0)
        else:
            times.append(d*(x//(B*d)-1) + i+1)
            slopes.append(B)
    offsets = [x-b*n for x, b, n in zip(u, slopes, times)]
    return times, slopes, offsets


def check_realization():
    for d in range(2,11):
        B=4*d; C=B*(2*d+2)
        for u in ([0]*d, [C]*d, [C+1]*d, list(range(d)), [0,C+1]+[10**12]*(d-2),
                  [3*B*d-1]*d, [3*B*d]*d, [3*B*d+1]*d, [10**60+i for i in range(d)]):
            r,b,c=finite_labels(u)
            assert len(set(r))==d and min(r)>=1 and [i*j+k for i,j,k in zip(r,b,c)]==u
            assert min(c)>=0 and max(c)<=C
            mean=Rational(sum(r),d)
            assert prod(mean-i for i in r)<0
    roots=[2,5,26]; s=Rational(sum(roots),len(roots))
    p=Poly(prod(T-v for v in roots),T,domain="QQ")
    q=Poly((p.as_expr()-p.eval(s)),T,domain="QQ").exquo(Poly(T-s,T,domain="QQ")).mul_ground(1/p.eval(s))
    a=q.LC(); L=q.diff().mul_ground(Rational(1,2))
    assert q*L+Poly(a,T)==p.mul_ground(a*a)
    # Check the constant-one hyperbola without a square-root approximation.
    g=Poly(p.as_expr()-p.eval(s),T,domain="QQ").exquo(Poly(T-s,T,domain="QQ"))
    assert g*g.diff().mul_ground(Rational(1,2))+Poly(p.eval(s),T)==p
    # Descent of a nonsymmetric input into a monic quadratic's coefficients.
    x,y,A,B=symbols("x y A B")
    f=(x+2*y-7)*(y+2*x-7)
    symmetric=2*A**2+B-21*A+49
    assert (f-symmetric.subs({A:x+y,B:x*y})).expand()==0
    return {"times":roots,"monic_coefficients":[str(v) for v in p.all_coeffs()],
            "rational_state_ascending":[str(v) for v in reversed(q.all_coeffs())],"mean":str(s)}


def example_polytope(polys):
    M,E,_,_,_=chain(2)
    vectors=[coeffs(Poly(f,T),2) for f in polys]
    scale=1/(16*(1+max(sum(abs(x) for x in c) for c in vectors)))
    vertices=[Matrix.ones(4,1)/4+scale*E*c for c in vectors]
    return {"matrix":[[str(x) for x in M.row(i)] for i in range(4)],
            "observation":[1,0,0,0],"threshold":"1/4",
            "vertices":[[str(x) for x in v] for v in vertices],"visits":2}


def check_convex_losses():
    # Rational centers of two incompatible generators. For a mixed schedule
    # with one requested time from each, the sum is negative on both generators.
    centers = [(7,14), (9,17)]
    amplitude = 4 * 1024**4
    signals = [Poly(1-amplitude*prod((T-y)**2 for y in pair), T) for pair in centers]
    for schedule in combinations(range(21),2):
        scores = [sum(f.eval(n) for n in schedule) for f in signals]
        assert all(score<=0 or schedule==pair for score,pair in zip(scores,centers))
        if schedule not in centers:
            assert max(scores)<0
    # Independently solve a one-dimensional polytope by enumerating its
    # exact breakpoints and intervening open intervals. Test redundant vertices.
    rows = {i:[Rational(x),Rational(2*x+y,3),Rational(y)]
            for i,(x,y) in enumerate([(2,-4),(-3,1),(1,1),(-2,3),(5,-1),(-2,-1)])}
    vertices = [Matrix([1,0]),Matrix([Rational(2,3),Rational(1,3)]),Matrix([0,1])]
    times, weights = maximum_schedule(rows,vertices)
    breaks = {Rational(0),Rational(1)}
    for a,_,b in rows.values():
        if a!=b and 0<-b/(a-b)<1:
            breaks.add(-b/(a-b))
    pts = sorted(breaks)
    samples = pts + [(a+b)/2 for a,b in zip(pts,pts[1:])]
    optimum = max(sum(1 for a,_,b in rows.values() if a*w+b*(1-w)>0) for w in samples)
    assert len(times)==optimum
    assert all(sum(x*w for x,w in zip(rows[n],weights))>0 for n in times)
    return {"centers":centers,"amplitude":amplitude,"breakpoint_optimum":optimum}


def run(generate):
    if not __debug__:
        raise RuntimeError("Run verification without Python's -O flag")
    matrix=matrix_and_nine()
    lean=(HERE/"Lean"/"Thresholds"/"Markov20.lean").read_text()
    literal_rows=[json.loads(x) for x in re.findall(r"^  #([\[0-9,\-]+\])",lean,re.M)]
    assert literal_rows==matrix["matrix_numerators"]
    fixture=example_polytope([3-4*(T-1)**2,3-4*(T-2)**2])
    both=solve(fixture)
    separate=solve(example_polytope([1-(T-1)**2,1-(T-5)**2]))
    assert (both["maximum"],both["last_possible"],both["witness_times"])==(2,2,[1,2])
    assert separate["maximum"]==1 and separate["last_possible"]==5
    # Irrational conjugate eigenvalues, a periodic two-state chain, and nilpotent tails.
    irr={"matrix":[["3/4","1/4",0],["1/4","1/4","1/2"],[0,"1/2","1/2"]],
         "observation":[1,0,0],"threshold":"1/3","vertices":[[1,0,0]],"visits":9}
    irr_result=solve(irr)
    assert irr_result["maximum"]=="unbounded"
    periodic=solve({"matrix":[[0,1],[1,0]],"observation":[1,0],"threshold":"1/2","vertices":[[1,0]],"visits":90})
    assert periodic["step"]==2 and periodic["first"]%2==0
    nil=solve({"matrix":[["1/2","1/2"],["1/2","1/2"]],"observation":[1,0],"threshold":"1/2","vertices":[[1,0]],"visits":2})
    assert nil["maximum"]==1 and nil["last_possible"]==0
    data={"continuous_clock":continuous_clock(),"convex_checks":check_convex_losses(),"realization":check_realization(),"overlap":both,"separated":separate,"irrational_spectrum":irr_result}
    for name,doc in (("chain20.json",matrix),("polytope-example.json",fixture),("certificates.json",data)):
        encoded=json.dumps(doc,indent=2)+"\n"
        if generate:
            (HERE/name).write_text(encoded)
        else:
            assert (HERE/name).read_text()==encoded
    print("Verified the 20-state chain, its nine strict visits, inverse quadrics, and polytope schedules.")
    print("rho",matrix["rho"],"contraction",matrix["deviation_contraction_bound"],"matrix denominator",matrix["common_denominator"])
    print("joint witness weights",both["witness_weights"])


if __name__=="__main__":
    run(generate=sys.argv[1:]==["--generate"])
