import sympy as s
x=s.symbols('x')
u=[s.Rational(j,16) for j in (0,1,4,8,12,15,16)]
B=s.Matrix([[s.binomial(6,j)*t**j*(1-t)**(6-j) for j in range(7)] for t in u]).inv()
d=s.ilcm(*(a.q for a in B))
print(d,B*d, max(sum(abs(a) for a in B.row(j)) for j in range(7)))
l=[s.prod((x-a)/(b-a) for a in u if a!=b) for b in u]
def bern(p):
 a=s.Poly(p,x)
 return [sum(a.nth(i)*s.binomial(j,i)/s.binomial(7,i) for i in range(j+1)) for j in range(8)]
L=0;R=0
for k in range(32):
 t=(k+x)/32
 p=sum(f*s.sign(f.subs(x,t.subs(x,s.Rational(1,2)))) for f in l)
 L=max(L,*bern(p.subs(x,t)))
 a=bern(s.prod(t-b for b in u));b=bern(1-t**6-(1-t)**6)
 R=max(R,*[abs(i)/j for i,j in zip(a,b) if j])
print(float(L),float(R))
for k in (1,2,3):
 print([float(sum(s.binomial(d,j)*s.Rational(-k,6)**(d-j)*s.rf(k,j)/s.rf(6,j) for j in range(d+1))) for d in [6,8]])
assert L<s.Rational(2104,1000) and R==s.Rational(15,16384)
assert d==727650 and max(sum(abs(a) for a in B.row(j)) for j in range(7))<47
import re
from pathlib import Path
source=Path(__file__).with_name("six.cpp").read_text()
block=source.split("B[7][7]={")[1].split("};")[0]
assert list(map(int,re.findall(r'-?\d+',block)))==list(B*d)
end=int(re.search(r'end\("(\d+)',source)[1])
for k in [1,2,3]:
 for n,bound in [(6,357),(8,73)]:
  assert sum(s.binomial(n,j)*s.Rational(-k,6)**(n-j)*s.rf(k,j)/s.rf(6,j)
             for j in range(n+1)) < s.Rational(bound,10**6)
for j in [0,1]:
 z=s.Rational(end+j,2*10**79)
 # Positive multiple of the numerator divided by z^5, using H_3.
 val=sum((-z*z/4)**k/(s.factorial(k)*s.rf(s.Rational(7,2),k)) for k in range(65))
 assert (-1)**j*val > (z*z/4)**65/(s.factorial(65)*s.rf(s.Rational(7,2),65))
print("All rational checks passed")
