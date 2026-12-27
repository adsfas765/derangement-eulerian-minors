"""Deliberately weaker independent middle bound. Uses none of c, gamma, d,
Y_* or the final anti-monotone integral estimate of the middle table."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

spec = spec_from_file_location("audit2_verify", Path(__file__).resolve().with_name("verify.py"))
audit = module_from_spec(spec)
spec.loader.exec_module(audit)
Q,pi,S,exp,root,log = audit.Q,audit.pi,audit.S,audit.exp,audit.root,audit.log
atan,tan,larger,smaller = audit.atan,audit.tan,audit.larger,audit.smaller
P,C0,U,positive,show,row = audit.P,audit.C0,audit.U,audit.positive,audit.show,audit.row

data = [
    "3 3.5 1.09 3.94 .8 1.5",
    "3.5 4 1.40 4.40 .8 1.5",
    "4 5 1.71 4.80 .9 2",
    "5 6 2.35 5.45 .9 2",
    "6 8 3.03 5.95 1 3",
    "8 10 4.56 6.75 1 3",
    "10 12 6.26 7.58 1 3",
]


def stress():
    print("Rows display Ylo, S, f, g, T'/T, multiplier, interior and negative charges")
    from fractions import Fraction
    edges = [3,Fraction(7,2),4,5,6,8,10,12]
    assert [(Fraction(s.split()[0]),Fraction(s.split()[1])) for s in data]==list(zip(edges[:-1],edges[1:])), "coverage: stress [3,12]"
    charges = []
    for i,vals in enumerate(data):
        a,b,x,r,Qa,ell = row(vals)
        p = P(x)
        rho = 1+1/(a-Q("1.5"))
        H,h = pi*(3*p-1),2*pi*(1-p)
        alpha = (pi/a+atan(pi/(x+1+exp(x))))/2
        def L(v):
            return ell*tan(alpha)+log(v/ell)+Q(".28")/ell**2
        limit = L(5*pi/2)
        y = H+atan(H/(b+limit))
        z,v,s,R = y/b,limit/a,L(y)/y,r/b
        f = Qa*(1/(1+R)+s/(4*z*(1-s**2)))
        # For a>=6, we certify z<1, so D0(v)-fv is concave.
        # For a<6, we certify f>1/(2z), so it decreases on [0,v].
        g = smaller(log(1+z**2)/2,log((1+v)**2+z**2)/2-f*v)
        kap = root((1/(2*y)+s/(a+r))**2+1/(a+r)**2)
        T4 = root(1+2/(root(1+y*y)-1))+2/y+4*kap*Qa
        slope = (1/y+kap*Qa)/T4
        q = Qa+log(R)
        positive(f"row {i+1}", a-rho*(p*(x+C0(rho))+Q(".91")),
                 p*root(x*x+9*pi**2)-r-U(r), H-ell, 1-alpha, L(y)-1, 1-s,
                 a-4*f,g, q-Q(".5"),1-z if a.lo>=6*S else f-1/(2*z))
        if a.lo>=4*S:
            factor = larger(1,slope/g)
            multiplier = h*T4*factor/(y-Q(".5"))
        else:
            factor = Q(1)
            multiplier = 2/y
        interior = Q("1.024")*(b-a)*multiplier/(pi*root(1+z*z)**3)
        m = 4*(1+Qa)
        ar = root(m+1)+(m+1)*root(m+2)/r
        neg = ((1-a/b)*Q("1.16")*larger(1,1/R)/root(2*pi)*exp(-4*q)
               *(h*ar if a.lo>=4*S else 2*root(m+1)))
        show(f"row {i+1}", y,s,f,g,slope,factor,interior,neg,places=7)
        charges.append(larger(interior,neg))
    total = sum(charges)
    full = total+Q(".145")+Q(".193")+Q(".008")
    show("middle, overall, twice overall",total,full,2*full,places=12)
    positive("strict budget",1-2*full)
    print("Strict comparisons:",audit.checks,"failures:",len(audit.failures))
    if audit.failures:
        raise SystemExit(1)
    print("PASS")


if __name__ == "__main__":
    stress()
