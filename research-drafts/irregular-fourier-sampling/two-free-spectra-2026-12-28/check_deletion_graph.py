"""Exact checks for the negative-real-part example of deletion-kernel.md."""
from sympy import I, Rational as Q, cancel, diff, symbols


def norm2(z):
    x, y = z.expand().as_real_imag()
    return x*x + y*y


def check():
    u, w = symbols("u w")
    omega = 1 - (9 - u**2)/(8*u)
    gamma = (u-1)*(u+9)**2/(10*u*(9-u))
    A, B = 9/(9+u), (9-u**2)/(8*(9+u))
    J = A*w + B*w/(1-omega*w)
    assert cancel(J.subs(w, 1)-1) == 0
    # Verify (9) in both charts and the knot kernel from inverse derivatives.
    a2, b2 = 80/(81-u**2), 10*(9-u**2)/(81-u**2)
    g2 = 10/(9+u)
    assert cancel(J - g2*w*(9+(b2/a2)/(1-omega*w))/10) == 0
    assert cancel(J.subs(w, 1/(omega*w)) -
                  (9*a2/w+b2/(w-1))/(10*g2*gamma)) == 0
    for i, j, entry in [(0, 0, a2), (0, 1, b2), (1, 1, u*u*a2)]:
        prod = diff(J, w).subs(w, i)*diff(J, w).subs(w, j)
        assert cancel(omega/(gamma*prod*(1-omega*i*j)**2)-entry) == 0
    tau = Q(243, 13)
    assert (63-tau)**2 > 100*tau
    f = (u-1)*(u+9)**2-Q('9.9')*I*u*(9-u)
    z = Q('.556') + I*Q('.608')
    eps = Q('.001')
    assert norm2(f.subs(u,z)) < Q('.034')**2
    assert norm2(diff(f,u).subs(u,z)) > 89**2
    assert norm2(3*z+17+Q('9.9')*I) < 23**2
    assert Q('.034')+eps**2*(23+eps) < 89*eps
    assert Q('.556')+eps < Q('.608')-eps
    assert Q('.82')**2 < norm2(z) < Q('.83')**2
    om = omega.subs(u,z)
    om0, inv0 = Q('.148')+I*Q('1.084'), Q('.124')-I*Q('.906')
    err = eps*(1+9/(Q('.82')*Q('.819')))/8
    assert norm2(om-om0) < (Q('.004')-err)**2 and err < Q('.004')
    assert Q('1.09')**2 < norm2(om0) < Q('1.095')**2
    assert norm2(1/om0-inv0) < Q('.001')**2
    assert Q('.004')/(Q('1.09')*Q('1.086')) + Q('.001') < Q('.005')
    assert norm2(9-z*z) < (72*Q('.128') - 2*eps)**2
    assert Q('.831')*Q('1.1')/Q('9.55') < Q('.10')
    c, r, h = Q('.8')+I*Q('.22'), Q('.9'), Q('.36')
    assert norm2(c-inv0) > (r+Q('.005')+h/Q('1.086'))**2
    assert norm2(c-1/(1-h*h)) < (r-h/(1-h*h))**2
    assert h*h > Q('.128')
    assert max(norm2(c),norm2(c-1)) < Q('.83')**2
    assert 1-Q('.152')-Q('1.1')*Q('.05') > Q('.78')
    assert Q('.1')*Q('.55')**2/Q('.78') < Q('.05')
    assert Q('.90')+Q('.22')-Q('.83')*Q('.05') > r*Q('1.05')
    print("Cubic, graph, negative kernel entry, and domain margins verified.")


if __name__ == "__main__":
    check()
