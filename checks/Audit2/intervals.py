"""Tiny outward-rounded real intervals. Uses integers and exact decimal input only."""
from fractions import Fraction
from math import factorial, isqrt

S = 10**45


def up(a, b):
    return -(-a // b)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, a, b):
        if not (type(a) is type(b) is int and a <= b):
            raise ValueError((a, b))
        self.lo, self.hi = a, b

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        b = Q(b)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-Q(b))

    def __rsub__(self, b):
        return Q(b) + (-self)

    def __mul__(self, b):
        b = Q(b)
        z = (self.lo*b.lo, self.hi*b.lo, self.lo*b.hi, self.hi*b.hi)
        return I(min(z) // S, up(max(z), S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = Q(b)
        if b.lo <= 0 <= b.hi:
            raise ZeroDivisionError(b)
        z = [(i*S, j) for i in (self.lo, self.hi) for j in (b.lo, b.hi)]
        return I(min(a//d for a, d in z), max(up(a, d) for a, d in z))

    def __rtruediv__(self, b):
        return Q(b) / self

    def __pow__(self, n):
        if type(n) is not int:
            return exp(Q(n)*log(self))
        if n < 0:
            return 1/(self**(-n))
        if n == 0:
            return Q(1)
        L, H, d = self.lo**n, self.hi**n, S**(n-1)
        m = 0 if n % 2 == 0 and self.lo <= 0 <= self.hi else min(L, H)
        return I(m // d, up(max(L, H), d))

    def __repr__(self):
        return self.show(15)

    def show(self, places=10):
        """Both displayed endpoints are rounded away from the interior."""
        k = 10**places
        def fmt(i):
            sign = "-" if i < 0 else ""
            return f"{sign}{abs(i)//k}.{abs(i)%k:0{places}d}"
        return f"[{fmt(self.lo*k//S)},{fmt(up(self.hi*k,S))}]"


def Q(x):
    if type(x) is I:
        return x
    if type(x) is int:
        return I(x*S, x*S)
    if type(x) not in (str, Fraction):
        raise TypeError("No float input", x)
    r = Fraction(x)
    return I(r.numerator*S // r.denominator, up(r.numerator*S, r.denominator))


def smaller(*args):
    z = [Q(v) for v in args]
    return I(min(v.lo for v in z), min(v.hi for v in z))


def larger(*args):
    return -smaller(*(-Q(v) for v in args))


def root(x):
    x = Q(x)
    a, b = isqrt(x.lo*S), isqrt(x.hi*S)
    return I(a, b + int(b*b < x.hi*S))


def radius(x):
    return max(abs(x.lo), abs(x.hi))


def error(x):
    e = radius(Q(x))
    return I(-e, e)


def exp(x):
    x, s = Q(x), 0
    while 2*radius(x) > S:
        x, s = x/2, s+1
    # Degree 42, remainder <= 2 * (1/2)^43 / 43!.
    t = Q(1)
    for j in range(42, 0, -1):
        t = 1+x*t/j
    t += error(Q(2)/(2**43*factorial(43)))
    for _ in range(s):
        t = t**2
    return t


def odd_series(x, sign):
    # atan or atanh, first 80 terms. Both tails bounded absolutely.
    if 2*radius(x) > S:
        raise ValueError("odd series argument", x)
    u, t = sign*x**2, Q(0)
    for j in range(79, -1, -1):
        t = Q(1)/(2*j+1) + u*t
    return x*t + error(Q(4)/(3*161*2**161))


LOG2 = 2*odd_series(Q(1)/3, 1)


def log(x):
    x, k = Q(x), 0
    if x.lo <= 0:
        raise ValueError("log", x)
    while x.hi > 2*S:
        x, k = x/2, k+1
    while x.hi < S:
        x, k = 2*x, k-1
    return k*LOG2 + 2*odd_series((x-1)/(x+1), 1)


PI = 16*odd_series(Q(1)/5, -1)-4*odd_series(Q(1)/239, -1)


def atan(x):
    x = Q(x)
    if 2*radius(x) <= S:
        return odd_series(x, -1)
    if x.lo < 0:
        raise ValueError("atan expects nonnegative argument", x)
    flip = x.hi > S
    if flip:
        x = 1/x
    a = PI/4+odd_series((x-1)/(x+1), -1) if 2*x.hi > S else odd_series(x, -1)
    return PI/2-a if flip else a


def trig(x, parity):
    x = Q(x)
    if radius(x) > 2*S:
        raise ValueError("trig", x)
    # Degree 51 Taylor polynomial, uniform absolute remainder <= 2^52 / 52!.
    t, u = Q(1), -(x**2)
    for j in range(50+parity, parity, -2):
        t = 1 + u*t/(j*(j-1))
    return t*(x if parity else 1) + error(Q(2**52)/factorial(52))


def cos(x):
    return trig(x, 0)


def tan(x):
    return trig(x, 1)/trig(x, 0)
