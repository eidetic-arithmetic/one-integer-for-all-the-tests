"""Rational enclosure of the endpoint inequalities in two-prices.tex.

All interval endpoints are integers in units of 10^-24. No floats,
transcendental library or nonlinear optimization is used for the proof.
"""
from dataclasses import dataclass
from math import factorial

Q = 10**24


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    def __post_init__(self):
        assert isinstance(self.lo, int) and isinstance(self.hi, int) and self.lo <= self.hi

    def __add__(x, y):
        y = scalar(y)
        return I(x.lo + y.lo, x.hi + y.hi)

    __radd__ = __add__

    def __neg__(x):
        return I(-x.hi, -x.lo)

    def __sub__(x, y):
        return x + -y

    def __rsub__(x, y):
        return -x + y

    def __mul__(x, y):
        y = scalar(y)
        a = x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi
        return I(min(a)//Q, -((-max(a))//Q))

    __rmul__ = __mul__

    def __truediv__(x, y):
        y = scalar(y)
        assert y.lo > 0
        return x * I(Q*Q//y.hi, -((-Q*Q)//y.lo))

    def __rtruediv__(x, y):
        return scalar(y)/x


def scalar(x):
    if isinstance(x, I):
        return x
    assert isinstance(x, int)
    return I(x*Q, x*Q)


ONE = scalar(1)


def series(y, coeffs, radius):
    value = scalar(0)
    for c in reversed(coeffs):
        value = c + value*y
    return value+I(-radius, radius)


# Terms through degree 26 for (exp(x)-1)/x, |x|<=1.
# The omitted tail is at most 2/28!. For log(1+x)/x on
# |x|<=1/3 keep through 48 and use 2/3^49 as tail bound.
E = [ONE/factorial(i+1) for i in range(27)]
G = [(-1)**i*ONE/(i+1) for i in range(49)]


def exprel(y):
    assert -Q <= y.lo <= y.hi <= Q
    return series(y, E, 1+2*Q//factorial(28))


def logrel(y):
    assert 3*y.lo >= -Q and 3*y.hi <= Q
    return series(y, G, 1+2*Q//3**49)


def exp(y):
    return 1+y*exprel(y)


def log(y):
    x = y-1
    return x*logrel(x)


def bound(t):
    # Remove all singular quotients at t=0 before doing any interval work.
    l = (7*ONE/5)*(1-t/8)
    m = -l*(ONE/2+t/8)
    h = 2*(1-t)*l/3
    a = exp(t*h)/3
    k = (h*exprel(t*h)/3 - 2*a*l*exprel(-t*l)
         - (1-a)*m*exprel(-t*m))*3/4
    # W = 1+t*k. Thus 4*nu = (1+4*t*k)/(1+t*k).
    if (4*t*k).lo <= -Q//4 or (4*t*k).hi >= Q//4 or k.hi >= 0:
        return None
    d = 1-t
    return exp(d*k*logrel(t*k))*(exp(-4*d*k*logrel(4*t*k))
                                  + 6*a*exp(d*l/3)+9*(1-a)*exp(d*m/3))


def compact():
    stack = [(0, 1)]
    leaves = 0
    upper = 0
    while stack:
        i, n = stack.pop()
        assert n < 2**21
        t = I(i*Q//(3*n), -((-(i+1)*Q)//(3*n)))
        value = bound(t)
        if value is None or value.hi*1000 >= 8513*Q:
            stack.extend(((2*i, 2*n), (2*i+1, 2*n)))
        else:
            leaves += 1
            upper = max(upper, value.hi)
    print("Certified subintervals", leaves, "upper numerator over 10^24", upper)


def small():
    h = log(5*ONE/4)+log(6*ONE/5)
    two = 2*log(5*ONE/4)+log(32*ONE/25)
    d = h/two

    def costs(v, beta):
        k = log(4*(1-v)/3)
        return exp(-3*beta*log(4*v)), exp(beta*(h-2*k)), exp(beta*(h-two-2*k))

    v = I(2143336616328*10**11, 2143336616329*10**11)
    for point, sign in [(I(v.lo, v.lo), 1), (I(v.hi, v.hi), -1)]:
        A, B, _ = costs(point, d)
        assert (sign*(3*(1-point)*A-12*point*B)).lo > 0
    A, B, _ = costs(v, d)
    limit = A+6*B
    assert limit.lo > 851377736*10**16 and limit.hi < 851377737*10**16
    k = log(4*(1-v)/3)
    L, M = h+k, h+k-two
    assert (M/L+535*ONE/1000).lo > 0 and (M/L+533*ONE/1000).hi < 0
    assert (41*exp(-4*L/9)/100-ONE/3).lo > 0
    assert (665*ONE/1000-3*exp(2*L/9)/5).lo > 0
    assert (46*ONE/100-41*exp(2*L/9)/100).lo > 0
    assert (1/(1+3*d)-36*ONE/100).lo > 0
    for t, xmax in [(36*ONE/100, 665*ONE/1000), (ONE/3, 46*ONE/100)]:
        for x in [ONE/3, xmax]:
            for slope in [-535*ONE/1000, -533*ONE/1000]:
                y = x+slope*(1-x)
                assert (t*x-y*y).lo > 0
    A, B, C = costs(v, 2*ONE/3)
    assert (A+6*41*B/100+9*59*C/100).hi < 8513*10**21
    print("Endpoint base strictly between 8.51377736 and 8.51377737")


if __name__ == "__main__":
    small()
    compact()
