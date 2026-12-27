"""Optional exact arithmetic check of the few endpoints in the middle and far estimates.

Run from the checks directory with python -B -S GammaC/audit_d.py.
Only the integer arithmetic and math.isqrt in the Python standard library are used.
"""
if not __debug__:
    raise RuntimeError('Run with assertions enabled.')
from fractions import Fraction
from math import isqrt

S = 10**20


class I:
    """Closed intervals in units of 1/S, rounded out at each operation."""
    def __init__(self, x, upper=None):
        if upper is not None:
            self.lo, self.hi = x, upper
        elif isinstance(x, I):
            self.lo, self.hi = x.lo, x.hi
        else:
            y = Fraction(x) * S
            self.lo, self.hi = y // 1, -(-y // 1)
        assert self.lo <= self.hi

    def __add__(x, y):
        y = I(y)
        return I(x.lo + y.lo, x.hi + y.hi)

    __radd__ = __add__

    def __neg__(x):
        return I(-x.hi, -x.lo)

    def __sub__(x, y):
        return x + (-I(y))

    def __rsub__(x, y):
        return -x + y

    def __mul__(x, y):
        y = I(y)
        p = (x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi)
        return I(min(p) // S, -(-max(p) // S))

    __rmul__ = __mul__

    def __truediv__(x, y):
        y = I(y)
        assert y.lo > 0
        return x * I(S*S // y.hi, -(-S*S // y.lo))

    def __rtruediv__(x, y):
        return I(y) / x

    def __pow__(x, n):
        if not isinstance(n, int):
            return ex(n * ln(x))
        if n < 0:
            return 1/(x ** (-n))
        ans = I(1)
        for _ in range(n):
            ans = ans*x
        return ans

    def __lt__(x, y):
        return x.hi < I(y).lo

    def __gt__(x, y):
        return x.lo > I(y).hi

    def __str__(x):
        # All printed values are positive. Round out to eight decimal places.
        def fmt(a):
            return f"{a//10**8}.{a%10**8:08d}"
        assert x.lo >= 0
        return "[" + fmt(x.lo//10**12) + ", " + fmt(-(-x.hi//10**12)) + "]"


def mx(x, y):
    return I(max(x.lo, y.lo), max(x.hi, y.hi))


def sq(x):
    x = I(x)
    return I(isqrt(x.lo*S), isqrt(x.hi*S)+1)


EPS = I(-1, 1)


def ex(x):
    z = I(x)/32
    assert I("-.5") < z < I(".5")
    # Taylor remainder <= 2*(1/2)^27/27! < 1/S.
    s = I(1)
    for j in range(26, 0, -1):
        s = 1+s*z/j
    return (s+EPS)**32


def odd(z, sign):
    # 2*sum_{j=0}^33 sign^j z^(2j+1)/(2j+1)
    # The omitted tail is bounded by 2*.42^69/(69*(1-.42^2)) < 1/S.
    assert I("-.42") < z < I(".42")
    u = I(0)
    for j in range(33, -1, -1):
        u = I(1)/(2*j+1) + sign*z*z*u
    return 2*z*u + EPS


LOG2 = odd(I(1)/3, 1)


def ln(x):
    x = I(x)
    assert x > 0
    k = 0
    while x > I("1.5"):
        x, k = x/2, k+1
    while x < I(".75"):
        x, k = x*2, k-1
    return k*LOG2 + odd((x-1)/(x+1), 1)


def atan(x):
    x = I(x)
    for _ in range(2):
        x = x/(1+sq(1+x*x))
    return 2*odd(x, -1)


def cos(x):
    assert I("-1.3") < x < I("1.3")
    # 1.3^34/34! < 1/S.
    s = I(1)
    for j in range(16, 0, -1):
        s = 1-s*x*x/(2*j*(2*j-1))
    return s+EPS


pi = 4*atan(1)


def P(x):
    return 1/(1+ex(-x))


def L(x, u):
    if u == 0:
        a = I(".37")
        return (x + sq(x*x+pi*pi)*cos(a*(pi/2+atan(x/pi)))**(-1/a))/2
    c0 = -ln(u-1)+ln(1+u+u*u)/2-sq(3)*(atan((2*u+1)/sq(3))-pi/6)
    return u*(x+I(".91")/P(x)+c0)


def C(d, e):
    return sq((1-e/(1+e/d))/(2*pi))

def tangent(x):
    sin = I(1)
    # sin x / x through degree 32, x in [0,1]
    assert 0 < x < 1
    for j in range(16, 0, -1):
        sin = 1-x*x*sin/(2*j*(2*j+1))
    return x*(sin+EPS)/cos(x)


def hypot(x, y):
    return sq(x*x+y*y)


def mn(x, y):
    return -mx(-I(x), -I(y))


def U(x):
    return ln(1+x) + I("1.553")


data = """
3 3.5 1.09 3.94 4.53 .43 .8 .0116
3.5 4 1.40 4.40 5.07 .45 .8 .0103
4 5 1.71 4.80 5.47 .39 .9 .0228
5 6 2.35 5.45 6.10 .37 .9 .0122
6 8 3.03 5.95 6.42 .26 1 .0120
8 10 4.56 6.75 6.71 .19 1 .0038
10 12 6.26 7.58 6.73 .14 1 .0009
"""



caps = """
20 99 67 5 .292 .169 1.53 .01121 .00893
97 39 79 57 .379 .160 1.56 .00998 .00865
116 6 80 27 .293 .156 1.38 .02232 .01811
75 5 85 15 .311 .147 1.34 .01182 .01062
101 18 86 42 .210 .144 1.05 .01169 .01020
97 108 44 84 .176 .138 .87 .00347 .00316
90 103 29 55 .137 .135 .68 .00076 .00064
"""


def section(fields, extras):
    x0, r0, y0, d0, g0, slope0, elast0, cap_c, cap_r = map(I,extras)
    a,b,x,r,y,d,q,claimed = map(I, fields)
    v = 1 + 1/(a-I("1.5"))
    constant = -ln(v-1)+ln(1+v+v*v)/2 - sq(3)*(atan((2*v+1)/sq(3))-pi/6)
    p = P(x)
    h = 2*pi*(1-p)
    H = pi*(3*p-1)
    mod = p*hypot(x,3*pi)
    assert v*(p*(x+constant)+I(".91")) < a and r+U(r) < mod
    assert x+constant > 1
    assert H > "3.8" and y>4
    angle = (pi/a + atan(pi/(1+x+ex(x))))/2
    cutoff = I("1.5") if a<4 else I(2) if a<6 else I(3)
    def height(u):
        return cutoff*tangent(angle)+ln(u/cutoff)+I(".28")/cutoff**2
    s = height(y)/y
    assert H > cutoff and s < ".63" and height(y)>1
    assert H+atan(y/(b+height(y)))>y
    p1 = P(a+2-U(a+2))
    eps = ex(U(a+y)-a-y)
    v0 = d/b
    v1 = height(5*pi/2)/a
    z = y/b
    R = r/b
    D0 = ln(hypot(1+v0,z))
    assert p1*mn(ln(2), D0)-eps > d and v1 > v0
    f = q*(1/(1+R)+s/(4*z*(1-s*s)))
    beta = mn(*[(1+u)/((1+u)**2+z*z) for u in (v0,v1)])
    g = D0-v0*f-mx(I(0),f-beta)*(v1-v0)
    k = hypot(1/(2*y)+s/(a+r),1/(a+r))
    base = sq(1+2/(hypot(I(1),y)-1))
    affine = base+2/y+4*k*q
    assert 4*f<a and g>"0.13" and g*affine>1/y+k*q
    gamma = int(a<8)
    elastic = 3*(y*y+d*(a+d))/((b+d)**2+y*y)-4*f*d/a
    assert elastic>gamma and q+ln(R)>".5"
    assert 6*pi*pi/(x*x+9*pi*pi)>".46"
    eps_C = I("1.024")*b/pi*ex(-d+4*f*v0-3*D0)
    m = 4+4*q
    eps_R = I("1.16")*mx(I(1), b/r)/sq(2*pi)*ex(-4*q)*(b/r)**4
    if a> "3.9":
        c = I(".48") if a<6 else I(".66")
        x1 = mx(x, 2-constant)
        assert p>c*v*(1+ex(-x1)*(x1+constant-1))
        eps_C *= h*affine/(y-I(".5"))
        eps_R *= h*(sq(m+1)+(m+1)*sq(m+2)/r)
        avg = (1-ex(-c*(b-a)))/(c*(b-a))
    else:
        eps_C *= 2/y
        eps_R *= 2*sq(m+1)
        avg = I(1)
    area = avg*(1-(a/b)**(1+gamma))/(1+gamma)
    result = area*mx(eps_C, eps_R)
    assert result < claimed
    assert 10000*(a-v*(p*(x+constant)+I(".91"))) > x0
    assert 10000*(mod-r-U(r)) > r0
    assert 10000*(H+atan(y/(b+height(y)))-y) > y0
    assert 10000*(p1*mn(ln(2), D0)-eps-d) > d0
    assert g > g0 and (1/y+k*q)/affine < slope0 and elastic>elast0
    assert eps_C*area < cap_c and eps_R*area < cap_r
    print("A =", fields[0], "cauchy", eps_C*area, "beta", eps_R*area)
    return result


blocks = [line.split() for line in data.strip().splitlines()]
limits = [line.split() for line in caps.strip().splitlines()]
edges = [3,Fraction(7,2),4,5,6,8,10,12]
assert len(blocks)==len(limits)==7, "coverage: seven data and cap rows"
assert [(Fraction(v[0]),Fraction(v[1])) for v in blocks]==list(zip(edges[:-1],edges[1:])), "coverage: [3,12]"
result = sum(section(v,w) for v,w in zip(blocks,limits,strict=True))
assert result < ".075"
print("middle sum of maxima",result)
assert I(".1")*((1-(I("1.28")/3)**2)**(-1)-1)<".024"
assert (1+I(".46")/2)**(-5)/(5*I(".46"))<".16"

# Independent far-tail scalar checks
a = I(12)
assert a-U(a)>I("7.8") and P(I("7.8"))>I(".999")
assert I(".92")*a-I("3.2") < a-U(a)
assert I(".6")*a+U(I(".6")*a)<I(".674")*a+I("2.78")
assert I(".92")<1-1/(1+a)
assert I(".674")>I(".6")*(1+1/(1+I(".6")*a))
assert (I(".92")**2-I(".674")**2)*(I("3.2")**2+I("9.4")**2-I("2.78")**2) > (I(".92")*I("3.2")+I(".674")*I("2.78"))**2
assert pi*I(".999")*3 > "9.4"
assert pi*(3*I(".999")-1)>6
assert U(I("7.2"))<I(".52")*I("7.2")
assert a*tangent(pi/a)<"3.25"
assert (I(1)/15+I("1.52")/9)/sq(2*pi)<".095"
assert sq(5)<"2.24" and sq(6)*I(".8")<sq(5)
assert 5*sq(6)<13 and I(".8")*6*sq(7)<13 and I(".8")*7*sq(8)<6*sq(7)
assert I(".095")*(I("2.24")+I(13)/15)<".3"
assert I(".4")-ln(I(".6"))<1
assert (1/I("7.2")+I("1.52")/9)*I("1.25")/sq(2*pi)<".2"
assert 2*ex(I("-1.6"))<".53" and 8*ex(I("-1.6"))<"1.63"
assert I("1.5")*I(".53") + I("2.25")*sq(I("2.5"))*I("1.63")/I("7.2")<2
assert I(".4")<a*a/250
assert I("1.25")+U(I(15))/12<"1.8"
assert I("1.8")*I("3.25")/12<".5"
assert 1/I("1.6")+I("3.25")/(24*(1-(I("3.25")/12)**2))<".8"
assert ln(1+I("1.8")**2/I("2.25"))/2>I("1.8")**2/8
assert hypot(I(".5")+I(".5")/I("1.6"), I("1.8")/I("1.6"))<"1.5"
assert hypot(I("1.5"),I("1.8"))<"2.4"
assert hypot(I(1)/6+I("3.25")/144,I(1)/12)<".22"
assert I("1.024")/(I("5.5")*pi)*(I("2.4")/144+I(".22")*I("2.5")*8/(36*ex(1))) < I(1)/250
assert pi*I(".999")*9>20+U(I(20))
assert pi*I(".999")*2>5*(1+I(1)/21)
assert ex(I("1.553"))*(1+1/a)<"5.2"
def incomplete(n):
    return I(1) if n==0 else a**n+n*incomplete(n-1)
coeff = I(".30")*18/125
bound = I("10.4")*pi*ex(-a)*(incomplete(4)/1000+coeff*incomplete(2))
assert bound<".008"
print("far integral bound",bound)
print("All endpoint and auxiliary comparisons pass.")
