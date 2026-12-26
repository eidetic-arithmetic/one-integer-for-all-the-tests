"""Exact comparison at the first scalar zero. Run with python3 and SymPy."""
import sympy as s
from sympy.polys.matrices import DomainMatrix

u,c,x,z,a,b=s.symbols('u c x z a b')
f=z*(1+b*z+s.Rational(3,4)*u**4*z**2+u**6*z**3)

def integral(p):
    # Integrate against (1-z)^(2a-2), times (2a-1)...(2a+9).
    assert s.degree(p,z)<=10
    return sum(co*s.factorial(j)*s.prod(2*a+i for i in range(j,10))
               for (j,),co in s.Poly(p,z).terms())

A=4*integral(((1-z)*s.diff(f,z)-a*f)**2)+c*(c+2)*integral(f**2)
B=integral((1-z)**2*f**2)
sub={a:1+s.Rational(7,4)*u**2,b:s.Rational(41,20)*u**2,c:u**3}
N,D=map(lambda p:s.Poly(p,u),s.cancel((A/(c*c*B)-1).subs(sub)).as_numer_denom())
assert min(N.coeffs()+D.coeffs())>0

R=s.ZZ.poly_ring(x,c)
X,C=R.gens
h=[R.zero,R.one]
for j in range(1,16):
    h.append((C-j+1)*X*h[j]-h[j-1]-(j-1)*X*h[j-2])

for k,shift in [(9,2)]:
    assert shift**3<=k-1
    d=DomainMatrix([[h[i+j] for j in range(k)] for i in range(k)],(k,k),R).det()
    e=min(i for i,j in d)
    p=d.exquo((C-k+1)*X**e)*(-1)**(k//2+1)
    assert all(i%2==0 for i,j in p)
    m=max(i for i,j in p)//2
    # Multiply by c^(2m)(1+w)^m, put x=2/(c sqrt(1+w)).
    L=[]
    for j in range(m+1):
        terms={}
        for (i,l),val in p.items():
            if j<=m-i//2:
                r=3*(2*m-i+l)
                terms[r]=terms.get(r,0)+val*2**i*s.binomial(m-i//2,j)
        L.append(s.Poly.from_dict(terms,u))

    lo=s.Poly(5*u+2,u)
    den=s.Poly(u**3,u)
    for i in range(m+1):
        r=sum(L[j]*s.binomial(j,h)*s.binomial(m-j,i-h)*lo**(j-h)*den**(m-i-j+h)*N**h*D**(i-h) for j in range(m+1) for h in range(max(0,i+j-m),min(j,i)+1))
        q=r.shift(shift)
        assert not q.is_zero and min(q.coeffs())>0
        print(i,q.degree(),"positive")
