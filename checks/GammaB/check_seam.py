"""Optional rational enclosure of the Gamma seam scalar comparisons.
All quantities are real intervals, rounded out to a fixed grid after each step.
No sampled interior points enter any proof.
"""
from fractions import Fraction as Q
from math import isqrt, factorial
SCALE=10**18

def require(ok,*context):
    if not ok: raise ArithmeticError(context)

class I:
    def __init__(self,a,b=None):
        if b is None: b=a
        x,y=Q(a),Q(b)
        require(x<=y,'order')
        self.l=Q((x*SCALE)//1,SCALE)
        self.u=Q(-((-y*SCALE)//1),SCALE)
    def __neg__(self): return I(-self.u,-self.l)
    def __add__(self,o):
        o=box(o)
        return I(self.l+o.l,self.u+o.u)
    __radd__=__add__
    def __sub__(self,o): return self+(-box(o))
    def __rsub__(self,o): return box(o)+(-self)
    def __mul__(self,o):
        o=box(o)
        h=[x*y for x in (self.l,self.u) for y in (o.l,o.u)]
        return I(min(h),max(h))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=box(o)
        require(o.l>0,'positive divisor')
        return self*I(1/o.u,1/o.l)
    def __rtruediv__(self,o): return box(o)/self
    def __pow__(self,k):
        require(type(k)is int and k>=0,'power')
        y=I(1)
        for _ in range(k): y=y*self
        return y
    def above(self,x): return self.l>Q(x)
    def below(self,x): return self.u<Q(x)
    def upper6(self):
        a=-((-self.u*10**6)//1)
        return str(a//10**6)+'.'+str(a%10**6).zfill(6)

def box(x): return x if isinstance(x,I) else I(x)
def imax(*values):
    v=list(map(box,values))
    return I(max(x.l for x in v),max(x.u for x in v))
def imin(*values): return -imax(*(-box(x) for x in values))
def root(x):
    x=box(x)
    require(x.l>=0,'sqrt')
    return I(Q(isqrt(x.l*SCALE**2//1),SCALE),Q(isqrt(x.u*SCALE**2//1)+1,SCALE))

def trig(x,parity):
    # Degree 16 Taylor polynomial with a uniform Lagrange remainder.
    x=box(x)
    require(x.l>=0 and x.u<2,'trig')
    v=sum((-1)**(k//2)*x**k/factorial(k) for k in range(parity,17,2))
    r=x.u**17/factorial(17)
    return v+I(-r,r)
def cos(x): return trig(x,0)
def sin(x): return trig(x,1)
def log(x):
    x=box(x)
    require(x.l>=1 and x.u<=4,'log',x.l,x.u)
    y=(x-1)/(x+1)
    z=I(0)
    for i in range(21,0,-2):
        z=I(Q(2,i))+z*y*y
    return y*z+I(0,2*y.u**23/(23*(1-y.u*y.u)))
def exp(x):
    x=box(x)
    require(x.l>=0 and x.u<=6,'exp')
    y=I(1)
    for i in range(30,0,-1): y=1+x*y/i
    return y+I(0,x.u**31/(factorial(31)*(1-x.u/32)))

def conv(p,q):
    r=[I(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            r[i+j]=r[i+j]+x*y
    return r
pi=I('3.14159','3.14160')
a=pi/2
tau=I('.37')

def bound_v():
    poly=conv(conv([a,1/pi],[a,1/pi]),conv([pi*pi,0,1],[pi,1,1/(2*pi)]))
    ratios=[x*4*factorial(i)/(pi**3)/(2 if i==0 else 1) for i,x in enumerate(poly)]
    limits=('5','7.2','6.4','6.4','5.8','4.1','1.6')
    require(all(x.below(y) for x,y in zip(ratios,limits)),'harmonic coefficients')
    print('v polynomial ratios <=',*[x.upper6() for x in ratios])
    require(pi.u<Q('3.2'),'negative side')
    require((a**4/6-a**6/120).above(Q(2,3)), 'C1 cubic')
    require((I('.23')*a).above('.361') and (a*a-1-I('.23')*a).below('1.107'),
            'C1 quadratic')
    require(Q('1.107')**2<4*Q('.361')*Q('.861') and (I('.23')/a).below('.147'),'C1')
    require((cos(a*I('.3'))-I('.38')*sin(a*I('.3'))).above(0),'monotone numerator')

def data(i):
    alpha,beta=I(Q(i,10)),I(Q(i+1,10))
    s0,c0=sin(a*alpha),cos(a*alpha)
    s1,c1=(I(1),I(0)) if i==9 else (sin(a*beta),cos(a*beta))
    ll,lu=3-beta,I('3.147')-alpha
    cm=log(3-beta-s1)/(a*lu)
    cp=imin(a*c0,log((I('3.147')-alpha-s0)/cos(I('.23'))))/(a*ll)
    require(cm.l>=0 and cm.u<cp.l,'ordering',i,cm.l)
    B=2*pi*(c0-cm*s0)/(ll*(1+cm*cm))
    phi=2*pi*(s0+cm*c1)/(lu*(1+cp*cp))
    require(B.l>=0 and phi.l>0,'phase sign',i)
    if i<3:
        h=I('.38')
        delta=(h-cm)/(1+h*cm)
        theta=2*pi*(s0+h*c0)/(lu*(1+h*cp))
        theta_u=2*pi*(s1+h*c0)/(ll*(1+h*cm))
        require(cp.below('.26') and delta.below(('.164','.177','.193')[i])
                and phi.above(('.377','.656','.939')[i])
                and (phi-2*delta).above(0) and theta_u.below('1.8'),'early',i)
        D=imin(*((1+4*(1+h*c)/(lu*(1+c*c)))/root(1+h*h) for c in (cm,cp)))
        C=imax(1/sin(imin(theta,a)),1/(1-1/exp(5)))
    else:
        D=(1+4/lu)/root(1+cp*cp)
        C=1/sin(imin(phi,a))
    S=1/cos(tau*a*beta)
    F=exp(log(S)/tau)
    left=F/D
    right=F/(4+s0)
    require(left.below('.60') and right.below('.41'),'decay',i)
    value=S*root(6/(8*pi))*(C*exp(B)*left**6+right**6*(1+(4+s0)/20))
    limit=('.063','.046','.040','.035','.033','.033','.033','.035','.037','.040')[i]
    require(value.below(limit),'seam',i,value.upper6())
    print(i, 'F/D <=',left.upper6(),'F/(4+s0) <=',right.upper6(),'I6 <=',value.upper6())

def run():
    bound_v()
    for i in range(10): data(i)
    upper=pi*(I('.041')+I('.13')*I('.017')+I('.26')*I('.007'))
    require(upper.below('.142'),'total')
    print('total <=',upper.upper6())
    tighter=pi*(I('.040')+I('.13')*I('.017')+I('.26')*I('.006'))
    require(tighter.below('.138'),'unrelaxed total')
    print('unrelaxed total <=',tighter.upper6())

if __name__=='__main__': run()
