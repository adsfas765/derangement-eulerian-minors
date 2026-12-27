"""Rational double-check of Appendix D.3-D.4. Stdlib only, Python 3.10+.

Run from the checks directory with python -I -B -S GammaD/check_gamma.py
Each result printed with an inequality sign is rounded in that direction.
These calculations check the displayed elementary comparisons, not geometry
or analytic hypotheses. The analytic argument is in the manuscript.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import cache
from math import factorial, isqrt

SCALE = 10**14


class I:
    """Closed rational intervals. No binary float accepted."""

    def __init__(self, lo, hi=None):
        if isinstance(lo, I):
            assert hi is None
            self.l, self.h = lo.l, lo.h
            return
        if hi is None:
            hi = lo
        assert isinstance(lo, (F, str, int)) and isinstance(hi, (F, str, int))
        lo, hi = F(lo), F(hi)
        assert lo <= hi
        self.l = F((lo*SCALE)//1, SCALE)
        self.h = F(-((-hi*SCALE)//1), SCALE)

    def __add__(self, y):
        y = I(y)
        return I(self.l+y.l, self.h+y.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, y):
        return self + (-I(y))

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = I(y)
        p = [x*v for x in (self.l, self.h) for v in (y.l, y.h)]
        return I(min(p), max(p))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.l*self.h > 0
        return I(1/self.h, 1/self.l)

    def __truediv__(self, y):
        return self * I(y).reciprocal()

    def __rtruediv__(self, y):
        return self.reciprocal() * y

    def __pow__(self, n):
        assert isinstance(n, int)
        if n < 0:
            return self.reciprocal()**(-n)
        a, b = self.l**n, self.h**n
        c = 0 if n and not n % 2 and self.l <= 0 <= self.h else min(a, b)
        return I(c, max(a, b))

    def __lt__(self, y):
        return self.h < I(y).l

    def __gt__(self, y):
        return self.l > I(y).h


def lower(x, d=5):
    """Decimal rounded down, for nonnegative quantities."""
    n = (I(x).l*10**d)//1
    assert n >= 0
    return f'{n//10**d}.{n%10**d:0{d}d}'


def upper(x, d=5):
    n = -((-I(x).h*10**d)//1)
    assert n >= 0
    return f'{n//10**d}.{n%10**d:0{d}d}'


def mn(*xs):
    return I(min(I(x).l for x in xs), min(I(x).h for x in xs))


def mx(*xs):
    return -mn(*(-I(x) for x in xs))


def sqrt(x):
    x = I(x)
    assert x.l >= 0
    return I(F(isqrt((x.l*SCALE**2)//1), SCALE),
             F(1+isqrt((x.h*SCALE**2)//1), SCALE))


def lift(f, x):
    x = I(x)
    return I(f(x.l).l, f(x.h).h)


@cache
def point_exp(x):
    assert abs(x) <= 16
    if x < 0:
        return point_exp(-x).reciprocal()
    v = x/32
    a = sum(v**k/factorial(k) for k in range(17))
    r = 2*v**17/factorial(17)
    return I(a, a+r)**32


def exp(x):
    return lift(point_exp, x)


@cache
def small_ln(x):
    assert 1 <= x <= 2
    v = (x-1)/(x+1)
    a = sum(2*v**j/j for j in range(1, 38, 2))
    return I(a, a+2*v**39/(39*(1-v*v)))


@cache
def point_ln(x):
    assert x > 0
    if x < 1:
        return -point_ln(1/x)
    k = 0
    while x > 2:
        x /= 2
        k += 1
    return small_ln(x) + k*small_ln(F(2))


def ln(x):
    return lift(point_ln, x)


def small_atan(x):
    assert abs(x) <= F(1, 2)
    a = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(23))
    r = abs(x)**47/47
    return I(a-r, a+r)


pi = 16*small_atan(F(1, 5)) - 4*small_atan(F(1, 239))


def point_atan(x):
    assert x >= 0
    if x > 1:
        return pi/2-point_atan(1/x)
    if x > F(1, 2):
        return pi/4+small_atan((x-1)/(x+1))
    return small_atan(x)


def atan(x):
    return lift(point_atan, x)


def tan(x):
    x = I(x)
    assert x.l >= 0 and x.h <= 1
    pos = sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(8))
    neg = sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(8))
    return (pos+I(0, F(1, factorial(17))))/(neg+I(0, F(1, factorial(16))))


def U(r):
    return I('1.553') + ln(1+r)


def P(x):
    return 1/(1+exp(-x))


def C(u):
    return -ln(u-1)+ln(1+u+u*u)/2-sqrt(3)*(atan((2*u+1)/sqrt(3))-pi/6)


table = """
3   3.5   1.09   3.94   4.53  .43   .8    .0116
3.5 4     1.40   4.40   5.07  .45   .8    .0103
4   5     1.71   4.80   5.47  .39   .9    .0228
5   6     2.35   5.45   6.10  .37   .9    .0122
6   8     3.03   5.95   6.42  .26   1     .0120
8   10    4.56   6.75   6.71  .19   1     .0038
10  12    6.26   7.58   6.73  .14   1     .0009
"""


def single(row, bounds):
    A, B, x, r0, Y, d, Q, cap = map(I, row.split())
    assert A < B and 0 < Q and Q.h <= 1
    u = 1+1/(A-I('1.5'))
    P0 = P(x)
    b0 = P0*sqrt(x*x+9*pi*pi)
    R, z = r0/B, Y/B
    H = pi*(3*P0-1)
    h = 2*pi*(1-P0)
    assert H > I('3.8') and Y > H and Y > 4 and Y < 5*pi/2
    margin_x = A-u*(P0*(x+C(u))+I('.91'))
    margin_r = b0-r0-U(r0)
    assert margin_x > 0 and margin_r > 0
    l = I('1.5') if A < 4 else I(2) if A < 6 else I(3)
    alpha = (pi/A+atan(pi/(x+1+exp(x))))/2
    assert 0 < alpha < 1 and l < H

    def L(v):
        return l*tan(alpha)+ln(v/l)+I('.28')/(l*l)

    S = L(Y)/Y
    assert L(Y) > 1 and S < I('.63')
    margin_y = H+atan(Y/(B+L(Y)))-Y
    assert margin_y > 0
    p1 = P(A+2-U(A+2))
    assert A+2-U(A+2) > 0 and A+Y-U(A+Y) > 0
    eps = exp(U(A+Y)-A-Y)
    v0, v1 = d/B, L(5*pi/2)/A
    D0 = ln((1+v0)**2+z*z)/2
    margin_d = p1*mn(ln(2), D0)-eps-d
    assert margin_d > 0 and 0 < v0 < v1
    beta = mn(*((1+v)/((1+v)**2+z*z) for v in (v0, v1)))
    f = Q*(1/(1+R)+S/(4*z*(1-S*S)))
    g = D0-f*v0-mx(0, f-beta)*(v1-v0)
    assert 4*f < A
    k = sqrt((1/(2*Y)+S/(A+r0))**2+1/(A+r0)**2)
    H4 = sqrt(1+2/(sqrt(1+Y*Y)-1))+2/Y+4*k*Q
    slope = (1/Y+k*Q)/H4
    assert g > slope and g > I('.13')
    gamma = 1 if A < 8 else 0
    elasticity = 3*(Y**2+d*(A+d))/((B+d)**2+Y**2)-4*f*d/A
    assert elasticity > gamma
    derivative = A.l >= 4
    c = I('.48') if A < 6 else I('.66')
    if derivative:
        x1 = mx(x, 2-C(u))
        assert x+C(u) > 1
        slope_c = P0/(u*(1+exp(-x1)*(x1+C(u)-1)))
        assert slope_c > c
        avg = (1-exp(-c*(B-A)))/(c*(B-A))
    else:
        avg = I(1)
    qc = Q+ln(R)
    assert qc > I('.5')
    dc = 6*pi*pi/(x*x+9*pi*pi)
    assert dc > I('.46')
    pref_C = I('1.024')*B*exp(-d-3*D0+4*f*v0)/pi
    Cauchy = pref_C*(h*H4/(Y-I('.5')) if derivative else 2/Y)
    m = 4*(1+Q)
    pref_R = I('1.16')*mx(1, 1/R)*exp(-4*qc)/sqrt(2*pi)
    radial = pref_R*(h*(sqrt(m+1)+(m+1)*sqrt(m+2)/r0) if derivative else 2*sqrt(m+1))
    factor = (1-(A/B)**(gamma+1))/(gamma+1)*avg
    ca, ra = factor*Cauchy, factor*radial
    val = mx(ca, ra)
    assert val < cap
    # Compare the printed intermediate table, including direction of rounding.
    assert A.l == A.h == bounds[0]
    for a,b in zip([margin_x,margin_r,margin_y,margin_d],bounds[1:5]):
        assert a*10000 > b
    assert g > bounds[5] and slope < bounds[6] and elasticity > bounds[7]
    assert ca < bounds[8] and ra < bounds[9]
    print(upper(A,1), *(lower(q,6) for q in (margin_x,margin_r,margin_y,margin_d)),
          lower(g,5), upper(slope,5), lower(elasticity,4), upper(ca,6),
          upper(ra,6), upper(cap,4))
    return val, cap


def middle():
    assert I('3.14159') < pi < I('3.14160')
    assert tan(1) < I('1.56')
    # t0 upper bound from the angle path.  Use the alternating series
    # up to and including the negative term -x**6/6!.
    x = I('.37')*pi/2
    coslo = 1-x*x/2+x**4/24-x**6/720
    assert coslo > 0 and ln(pi/(4*I('1.28'))) < ln(coslo)/I('.37')
    assert 1+I('.1')*(1/(1-(I('1.28')/3)**2)-1) < I('1.024')
    assert 1+(1+I('.46')/2)**(-5)/(5*I('.46')) < I('1.16')
    print('A   dx>=     dr>=     dY>=     dd>=     g>=     slope<= elas>= C<=      R<=      cap')
    source = Path(__file__).with_name('tables.txt').read_text(encoding='utf-8-sig')
    entries = [[F(v.strip()) for v in line.strip('|').split('|')]
               for line in source.splitlines() if len(line)>1 and line[0]=='|' and line[1].isdigit()]
    inputs = table.strip().splitlines()
    assert len(entries) == 14
    assert entries[:7] == [[F(v) for v in row.split()] for row in inputs]
    assert all(len(row)==10 for row in entries[7:])
    rows = [single(row, b) for row, b in zip(inputs, entries[7:])]
    actual = sum(r[0] for r in rows)
    certified = sum(r[1] for r in rows)
    assert certified < I('.075')
    print('middle <=', upper(actual,7), 'sum of table caps =', upper(certified,4))


def far():
    a = I(12)
    assert a-U(a) > I('7.8') and P(I('7.8')) > I('.999')
    assert a-U(a) > I('.92')*a-I('3.2')
    assert 1-1/(a+1) > I('.92')
    assert I('.6')*a+U(I('.6')*a) < I('.674')*a+I('2.78')
    assert I('.6')*(1+1/(1+I('.6')*a)) < I('.674')
    aa = I('.92')**2-I('.674')**2
    bb = I('.92')*I('3.2')+I('.674')*I('2.78')
    cc = I('3.2')**2+I('9.4')**2-I('2.78')**2
    assert aa > 0 and aa*cc > bb**2 and 3*pi*I('.999') > I('9.4')
    assert pi*(3*I('.999')-1) > 6 and a*tan(pi/a) < I('3.25')
    assert U(I('7.2')) < I('.52')*I('7.2')
    assert (1/I(15)+I('1.52')/9)/sqrt(2*pi) < I('.095')
    assert sqrt(5) < I('2.24') and I('.8')**2*6 < 5
    for m in (4, 5):
        assert (m+1)*sqrt(m+2)*I('.8')**(m-4) < 13
    assert I('.8')**2*7**2*8 < 6**2*7
    assert I('.095')*(I('2.24')+I(13)/15) < I('.30')
    assert (1/I('7.2')+I('1.52')/9)*I('1.25')/sqrt(2*pi) < I('.2')
    assert I('.4')-ln(I('.6')) < 1
    assert 2*exp(I('-1.6')) < I('.53') and 8*exp(I('-1.6')) < I('1.63')
    assert I('1.5')*I('.53')+I('2.25')*sqrt(I('2.5'))*I('1.63')/I('7.2') < 2
    assert I('.4') < a**2/250
    assert I('1.25')+U(I(15))/a < I('1.8')
    assert I('1.8')*I('3.25')/a < I('.5')
    assert 1/I('1.6')+I('3.25')/(24*(1-(I('3.25')/a)**2)) < I('.8')
    assert ln(1+I('1.8')**2/I('2.25'))/2 > I('1.8')**2/8
    assert (I('.5')+I('.5')/I('1.6'))**2+(I('1.8')/I('1.6'))**2 < I('1.5')**2
    assert I('1.5')**2+I('1.8')**2 < I('2.4')**2
    assert (1/I(6)+I('3.25')/a**2)**2+1/a**2 < I('.22')**2
    assert I('1.024')/(I('5.5')*pi)*(I('2.4')/a**2+I('.22')*I('2.5')*8/(36*exp(1))) < I(1)/250
    assert 9*pi*I('.999') > 20+U(20)
    assert 2*pi*I('.999') > 5*(1+I(1)/21)
    assert F('.30')*18/125 == F('.0432')
    assert exp(I('1.553'))*(1+1/a) < I('5.2')
    tail = I('10.4')*pi*exp(-a)*(I(29688)/1000+I('.0432')*170)
    assert tail < I('.008')
    print('far <=', upper(tail,7))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Python assertions are required')
    middle()
    far()
    print('PASS')
