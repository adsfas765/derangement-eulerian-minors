"""Finite outward checks for the centered Cauchy argument. No floating inputs."""
from pathlib import Path
from runpy import run_path

if not __debug__: raise RuntimeError("Do not turn off assertions.")
scope=run_path(str(Path(__file__).resolve().parents[1]/"Audit2"/"intervals.py"))
Q,pi,sqrt,log,exp,atan,tan,low,high=(scope[s] for s in
    ("Q","PI","root","log","exp","atan","tan","smaller","larger"))
def data(s): return tuple(Q(z) for z in s.split())
count=0
def check(*xs):
    global count
    for x in xs:
        assert Q(x).lo>0, (count,x)
        count+=1
def P(x): return 1/(1+exp(-x))
def C(u): return -log(u-1)+log(1+u+u*u)/2-sqrt(3)*(atan((2*u+1)/sqrt(3))-pi/6)
def show(*xs): print(*[Q(x).show(6) for x in xs])
L=1-(Q("1.28")/3)**2
a0=Q(".145")/2
r0=Q(".5")
r1=3*sqrt(3)/8
c0=(1-a0)*r0+a0*sqrt(Q(".25")+Q("1.28")/(Q("3.8")*L))
c1=(1-a0)*r1+a0*(1/L+Q(3)/8)
print("Cauchy constants")
show(c0,c1)
check(Q(".53")-c0,Q(".72")-c1,Q("1.56")-tan(1))
rows=[
    "3 4 1.09 3.94 .8 .08 .030",
    "4 5 1.71 4.80 .9 .20 .035",
    "5 6 2.35 5.45 .9 .20 .019",
    "6 8 3.03 5.95 1 .17 .025",
    "8 12 4.56 6.75 1.05 .11 .022",
]
total=Q(0)
charge=Q(0)
print("A, Y0, S, g, T'/T, q, interior, radial")
for i,line in enumerate(rows):
    A,B,x,r,q,gmin,allow=data(line)
    p=P(x)
    u=1+1/(A-Q("1.5"))
    b0=p*sqrt(x*x+9*pi*pi)
    H=pi*(3*p-1)
    alpha=(pi/A+atan(pi/(x+1+exp(x))))/2
    Y=H+Q(".4")
    lim=1+alpha**2+log(8*alpha)
    J=(1+alpha**2+log(Y*alpha))/Y
    check(A-u*(p*(x+C(u))+Q(".91")),b0-r-Q("1.553")-log(1+r),
          H-Q("3.8"),1-alpha,H*alpha-1,atan(H/(B+lim))-Q(".4"),1-J)
    R,z,h=r/B,Y/B,2*pi*(1-p)
    v=lim/A
    f=q*(1/(1+R)+J/(4*z*(1-J*J)))
    beta=low(1/(1+z*z),(1+v)/((1+v)**2+z*z))
    g=log(1+z*z)/2-high(0,f-beta)*v
    q1=q+log(R)
    check(A-4*f,g-gmin,q1-Q(".4"))
    C4=1+Q("1.5")*q
    T4=1+(1+4*C4)/Y
    ratio=C4/(Y*T4)
    fac=Q("1.5") if i==4 else Q(1)
    if i:
        check(Q("1.5")**2-((Q(".5")+J*8/(A+r))**2+(8/(A+r))**2),
              Q(".16")-ratio,fac*gmin-ratio)
    pos=Q(".53")*(B-A)/(pi*sqrt(1+z*z)**3)*(2/Y if i==0 else h*fac*T4/(Y-Q(".5")))
    m=4*(1+q)
    rad=Q("1.16")*(1-A/B)*high(1,1/R)/sqrt(2*pi)*exp(-4*q1)*(
        2*sqrt(m+1) if i==0 else h*(sqrt(m+1)+(m+1)*sqrt(m+2)/r))
    check(pos*-1+allow,allow-rad)
    show(A,Y,J,g,ratio,q1,pos,rad)
    total+=high(pos,rad)
    charge+=allow
E=charge+sum(data(".145 .144 .049 .008"))
check(Q(".132")-total,Q(".478")-E,1-2*E-Q(".045"))
print("middle bound, allocated, total budget, remaining fraction")
show(total,charge,E,1-2*E)
print("PASS",count,"strict comparisons")
