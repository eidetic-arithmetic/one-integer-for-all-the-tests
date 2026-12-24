"""Independent examples for The fifth singular sample. Requires mpmath.
No finite sign assertion in the proof depends on this script.
"""
from math import factorial
from mpmath import mp

mp.dps = 130
P = 4*mp.pi


def normalized(h, q):
    # Direct determinant with 10 small differences possible. No derivatives.
    x = [0, h, 2*h, 3*h, 1]
    y = [0, h, mp.mpf('0.5'), 1-h, 1]
    delta = lambda v: mp.fprod(b-a for i, b in enumerate(v) for a in v[:i])
    mat = mp.matrix([[mp.exp(1j*q*s*(t-mp.mpf('0.5'))) for t in y] for s in x])
    f = mp.fprod(factorial(i) for i in range(5))*mp.det(mat)
    f /= (1j*q)**10 * delta(x) * delta(y)
    assert abs(f.imag) < mp.mpf('1e-65')
    return f.real


def confluent(q):
    return 24*(16-16*mp.cos(q/2)-4*q*mp.sin(q/2))/q**4


for q in [5, 9, 12, P, 13]:
    # Independently integrate the two grouped simplex weights.
    z = q/2
    avg = mp.quad(lambda r: 12*(mp.sin(r*z)-r*z*mp.cos(r*z))/z**3, [0, 1])
    assert abs(avg-confluent(q)) < mp.mpf('1e-110')
    assert abs(normalized(mp.mpf('1e-8'), q)-avg) < mp.mpf('1e-6')

print('h, (q(h)-4pi)/h, error from 10pi')
for k in [2, 4, 6, 8, 10]:
    h = mp.mpf(10)**(-k)
    # With h tiny, a prescribed tolerance avoids unnecessary extrapolation.
    q = mp.findroot(lambda t: normalized(h, t), (P, P+40*h), tol=mp.mpf('1e-56'))
    s = (q-P)/h
    print(mp.nstr(h, 2), mp.nstr(s, 15), mp.nstr(s-10*mp.pi, 6))
    assert abs(s-10*mp.pi) < 500*h

print('m, 2a_m, 2b_m, 2a_(m+1)')
for m in range(2, 7):
    u = mp.mpf(m)-mp.mpf('0.5')
    a, c = mp.besseljzero(u, 1), mp.besseljzero(u+1, 1)
    odd = lambda t: mp.hyper([m], [u+1, m+1], -t*t/4)
    b = mp.findroot(odd, (c, c+mp.mpf('0.5')))
    assert c < b < a+mp.pi
    assert abs(mp.quad(lambda r: 2*m*r**(2*m-1)*mp.hyp0f1(u+1, -(b*r)**2/4),
                       [0, 1])) < mp.mpf('1e-105')
    print(m, *(mp.nstr(2*z, 12) for z in (a, b, c)))
