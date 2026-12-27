"""Optional exact arithmetic check of the few endpoints in the manuscript.

Run from the checks directory with python -B -S GammaC/check_outer.py.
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
    z = I(x)/16
    assert I("-.5") < z < I(".5")
    # Taylor remainder <= 2*(1/2)^27/27! < 1/S.
    s = I(1)
    for j in range(26, 0, -1):
        s = 1+s*z/j
    return (s+EPS)**16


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

# First pair and its chords.
assert I("1.553")+ln(3)-I(2)/3 < "1.985"
assert I("1.553")+ln(9)-I(8)/9 < "2.87"
for p, bound in [(".5", "1.276"), (".62", "1.935"), (".75", "3.022")]:
    p = I(p)
    val = p * L(ln(p/(1-p)), 0)
    print("P L_0 =", val)
    assert val < bound
    if p < ".7":
        assert I("1.7")*I(bound) + I("2.54") < I("9.42")*p
    if p > ".6":
        assert I("1.12")*I(bound) + I("3.67") < I("9.42")*p


def first(a, b, u, v):
    alpha, delta = I(4)/3, I("1.985")
    d0, d1 = u*a+v, u*b+v
    q = d1/(3*pi)
    k = alpha*b/(d1-delta)
    assert k < ".793" and ln(k) + I(1)/9 < 0
    d = I("4.5")
    T = 1 + (3*q/(q+2))**6 + 3*q/10*((3*q/(3*q+1))**5+(3*q/(q+3))**5)
    if u > 0:
        def F(t):
            z = u*t/(u*t+v-delta)
            return -ln(1-z)-z-z**2/2-z**3/3
        area = sq(k)*(alpha/u)**4*(F(b)-F(a))
    else:
        area = k**d/d
    return T*sq(d)*C(d, 1-delta/d0)*area


b1, b2 = I(217)/170, I(113)/58
pairs = [(I(0), b1, I(0), I("4.71")), (b1, b2, I("1.7"), I("2.54")),
         (b2, I(3), I("1.12"), I("3.67"))]
total = I(0)
for args, bound in zip(pairs, [".0168", ".0423", ".0836"]):
    val = first(*args)
    print("first integral <=", val)
    assert val < bound
    total += val
assert total < ".144"
print("first sum <=", total)

# Interpolation nodes for higher pairs.
X = list(map(I, ["0", "1", "2.5", "4.5", "7.5"]))
T = list(map(I, ["1.348", "3.053", "5.773", "8.282", "12"]))
R = list(map(I, ["4.481", "7.760", "10.620", "11.907", "13.022"]))
alpha, delta = I(10)/9, I("2.87")
for i, u in enumerate([0, I("1.65"), I("1.30"), I("1.15")]):
    a, b = X[i:i+2]
    q = (a+b)/2
    la, lb = L(a, u), L(b, u)
    mid = P(q)*(la+lb)/2
    z = (b-a)/2*(1-P(q))+(lb-la)/(lb+la)
    for j, sign in [(i, -1), (i+1, 1)]:
        x = X[j]
        t = mid*ex(sign*z)
        r = (P(x)*(25*pi*pi+q*x)/sq(25*pi*pi+q*q)-delta)/alpha
        print("node", j, "T required >=", t, "R required <=", r)
        assert t < T[j] < R[j] < r


def higher(i, j):
    a, b = X[i], X[j]
    d = 4+P(a)
    e0 = 1-delta/(delta+alpha*R[i])
    eta = I(".4")*ex(-b)/(1+(b/(5*pi))**2)
    h = sq(25*pi*pi+b*b)
    c = 10*pi*pi/(h*(h-delta/P(b)))
    assert c > ".38"
    A = (1-(1+eta)**(-5))/(5*eta)

    def Q(D):
        v = 1+c/2
        return 1+(v**(2-D)/(D-2)-(1-c)*v**(1-D)/(D-1))/c**2

    def J(x, k):
        def V(nu):
            u = mx(d, nu/(-ln(k)))
            return u**nu*k**u
        f = 2*pi*P(b)*Q(d)*V(I(".5"))
        g = I(".4")*sq(1+1/d)/e0*Q(d+1)*V(I("1.5"))
        return ex(-x)*A*C(d, e0)*(f+g)

    if i == j:
        assert d*(-ln(T[0]/R[0])) > "1.5"
        return J(a, T[i]/R[i])/d
    return (J(a, T[i]/R[i])+J(b, T[j]/R[j]))/2*ln(T[j]/T[i])


total = I(0)
for j, bound in enumerate([".0020", ".0179", ".0177", ".0073", ".0033"]):
    val = higher(max(0, j-1), j)
    print("higher integral <=", val)
    assert val < bound
    total += val
assert total < ".049"
print("higher sum <=", total)
print("All endpoint checks passed.")
