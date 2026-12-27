"""Independent middle-interval proof for the manuscript.
All arithmetic is rational. This file imports no code from other groups."""
from fractions import Fraction as Q
from math import factorial,isqrt
from functools import cache

S=10**13
PLO=Q("3.14159")
PHI=Q("3.14160")
M=Q(".133")
P=10

def lo(v):
    assert isinstance(v,(Q,int))
    return Q((v*S)//1,S)
def hi(v):
    return -lo(-v)
def sq(v):
    return Q(isqrt((v*S*S)//1),S)

@cache
def small_log(z):
    assert isinstance(z,Q)
    assert 1<=z<=2
    w=(z-1)/(z+1)
    v=0
    for j in range(19,0,-1):
        v=Q(2,2*j-1)+w*w*v
    return w*v,w*v+2*w**39/(39*(1-w*w))

@cache
def logarithm(z):
    z=Q(z)
    if z<1:
        p,q=logarithm(1/z)
        return -q,-p
    n=0
    while z>2:
        z/=2
        n+=1
    p,q=small_log(z)
    p2,q2=small_log(Q(2))
    return lo(p+n*p2),hi(q+n*q2)

@cache
def positive_exp_lo(v):
    v=Q(v)
    assert v>=0
    if v>1:
        return lo(positive_exp_lo(v/2)**2)
    y=Q(1)
    for j in range(23,0,-1):
        y=1+v*y/j
    return lo(y)

def atan_hi(v):
    assert 0<=v<Q(".63")
    return hi(sum((-1)**i*v**(2*i+1)/(2*i+1) for i in range(27)))

def tan_hi(v):
    assert 0<=v<=1
    sn=sum((-1)**i*v**(2*i+1)/factorial(2*i+1) for i in range(5))
    cs=sum((-1)**i*v**(2*i)/factorial(2*i) for i in range(6))
    return hi(sn/cs)

def U(v):
    return Q("1.98")+logarithm(hi(v+2))[1]

def upper(a,b,x,j,ns):
    c,d=((Q(2),Q(".56")) if j==1 else (Q("2.5"),Q(".85")))
    x0=max(x,a-U(a))
    ex0=positive_exp_lo(x0)
    p0=lo(ex0/(1+ex0))
    A=max(x*p0,a-U(a))
    V=lo((2*j+1)*PLO*p0)
    W=sq(A*A+V*V)
    r1=W-U(W)
    assert r1>0
    r2=r1+(W-r1-U(r1))*(r1+2)/(r1+3)
    R=max(lo(r2/b),Q(int(x<Q("1.9"))))
    assert R>Q(".6")
    C=M*P*(1+(c*b+U(c*b))/15)
    far=C/c**P
    if R>=c: return hi(far)
    z0=lo((V-PHI)/b)
    z1=hi(c+U(c*a)/a)
    assert z0>0
    if z0>=z1: return hi(far)
    theta=atan_hi(PHI/(x0+1+ex0))
    s1=min(1,tan_hi(min(PHI/a,(PHI/a+theta)/2)))
    s1=Q(s1)
    q=max(Q(0),d-logarithm(R)[0])
    assert q<2 and q/(1+R)<=Q(9,10)
    C1=Q(10**9)
    for z in (z0,z1):
        for i in range(ns+1):
            s=s1*i/ns
            D=logarithm(lo((1+s*z)**2+z*z))[0]/2
            penalty=q*(s*z/(1+R)+s*s/(1+s*s))
            loss=s1**2/(4*ns*ns)
            assert D-penalty>loss
            c1=(P-1)*D-P*penalty+a*s*z-P*loss
            C1=min(C1,c1)
    assert C1>0
    direct=1/(PLO*z0*positive_exp_lo(lo(C1)))
    radial=C*(1+q/2)*max(1,1/R)/positive_exp_lo(d*P)
    return hi(max(direct,radial,far))

def assess(nt,ns):
    total=Q(0)
    cases=0
    visits=[]
    def term(a,b,x,j,ns):
        value=upper(a,b,x,j,ns)
        visits.append((a,b,x,j,ns))
        return value
    for i in range(9*nt//4,12*nt):
        a,b=Q(i,nt),Q(i+1,nt)
        local=0
        for x in (Q("1.1"),Q("1.9")):
            if x<Q("1.9") and a>=6: continue
            local=max(local,2*term(a,b,x,1,ns)+6*term(a,b,x,2,ns))
            cases+=2
        total+=hi(local*logarithm(b/a)[1])
    assert (nt,ns) in ((4,4),(8,6))
    expected={(Q(i,nt),Q(i+1,nt),x,j,ns) for x,last in ((Q("1.1"),6),(Q("1.9"),12)) for i in range(9*nt//4,last*nt) for j in (1,2)}
    assert len(visits)==cases==len(expected) and set(visits)==expected, "coverage: middle grid"
    assert total<(Q(".187088") if nt==4 else Q(".177289"))
    return cases,total

if __name__=="__main__":
    if not __debug__: raise RuntimeError("need assertions")
    assert positive_exp_lo(Q("1.1"))>3
    assert atan_hi(PHI/(Q("2.1")+positive_exp_lo(Q("1.1"))))<Q(".56")
    assert PHI/Q("2.25")+Q(".56")<2
    assert tan_hi(Q(1))<Q("1.56")
    assert Q("1.56")*(1+logarithm(Q("3.92"))[1])<Q("3.92")
    plans=[]
    for nt,ns in ((4,4),(8,6)):
        cases,total=assess(nt,ns)
        print("t subdivisions per unit",nt,"s subdivisions",ns,"cases",cases)
        print("sum of upper bounds",total,"< 0.188")
        assert total<Q(".188")
        plans.append((nt,ns,cases))
    assert plans==[(4,4,108),(8,6,216)], "coverage: both medium plans"

# Independent checks of both side regions and the large disks.
@cache
def exp_small_hi(x):
    x=Q(x)
    assert 0<=x<=2
    t=u=Q(1)
    for i in range(1,25):
        t*=x/i
        u+=t
    return hi(u+2*t*x/25)

@cache
def sigma(x):
    if x<0:
        a,b=sigma(-x)
        return 1-b,1-a
    return lo(1-1/(1+positive_exp_lo(x))),hi(1-1/(1+exp_small_hi(x)))

def atan_lo(v):
    assert 0<=v<Q(".63")
    return lo(sum((-1)**i*v**(2*i+1)/(2*i+1) for i in range(28)))

@cache
def alpha(x):
    if x<0: return PLO/2-atan_hi(-x/PLO),PHI/2-atan_lo(-x/PHI)
    return PLO/2+atan_lo(x/PHI),PHI/2+atan_hi(x/PLO)

@cache
def cpower(x):
    v=Q(".37")*alpha(x)[1]
    assert v<1
    c=lo(sum((-1)**j*v**(2*j)/factorial(2*j) for j in range(6)))
    rhs=c**100
    a,b=0,S
    while a+1<b:
        z=(a+b)//2
        if Q(z,S)**37<=rhs: a=z
        else: b=z
    return Q(a,S)

def sides(steps):
    # Endpoint and beta constants.
    assert 2*PLO*P**2*M**2>P+1
    assert 8*PLO*P>15**2
    assert Q("1.98")>Q("1.28")+logarithm(2)[1]
    assert logar(Q(1)/Q(".28"))<Q("1.28")
    x=Q("-1.2")
    assert sigma(x)[1]**2*(x*x+PHI**2)<Q("1.1")**2*cpower(x)**2
    assert 2+U(Q(2))<2*PLO
    assert Q(".28")**2+((2+sigma(x)[1])*PHI)**2<64
    endpoint=M*(1+Q(8,15))*Q(".55")**P
    assert endpoint<Q(".000517")
    # The left intervals.
    finite=Q(0)
    seen_left=[]
    for i in range(-12*steps//10,11*steps//10):
        a,b=Q(i,steps),Q(i+1,steps)
        x2min=min(a*a,b*b) if a*b>0 else Q(0)
        x2max=max(a*a,b*b)
        dm=x2min+PLO**2
        dp=x2max+PHI**2
        Tm=dm*sigma(-b)[0]+a
        Tp=dp*sigma(-a)[1]+b
        assert Tm>0
        B=(PHI/alpha(a)[0]+Q(".006")*alpha(b)[1]**2)*(Tp+PHI**2/Tm)/dm
        u=PLO**2/(x2max+PLO**2)
        first=cpower(b)*sq(1+8*u)
        second=cpower(b)*sq(1+((1+2/sigma(b)[1])**2-1)*u)
        assert second>=first>Q("1.35")
        assert x2max+9*PHI**2<Q("3.03")**2*PLO**2
        tails=2*Q(".606")**P*(1+Q(5,2*(P-1)))
        finite+=hi(B*M*P*(b-a)*((1+tails)/first**P+1/second**P))
        seen_left.append((a,b))
    assert seen_left==[(Q(k-96,80),Q(k-95,80)) for k in range(184)], "coverage: 184 left cells"
    assert finite<Q(".027")
    # Middle prerequisites and both radial estimates.
    x=Q("1.9")
    assert cpower(x)**2*(1+8*PLO**2/(PLO**2+x**2))>1
    assert x*sigma(x)[1]<6-U(Q(6))
    for j,r in ((1,Q("3.4")),(2,Q(7)),(5,Q("20.5"))):
        assert r+U(r)<(2*j+1)*PLO*Q(".75")
    assert Q("4.1")*(1+1/Q("22.5"))<2*PLO*Q(".75")
    assert U(Q("3.4"))<Q("1.25")*Q("3.4")
    def paired(r,t):
        assert t/r<Q(".9")
        return 2*M*(1+r/6)*(t/r)**P
    low=paired(Q("3.4"),Q("2.25"))+3*paired(Q(7),Q("2.25"))
    low+=paired(Q("20.5"),Q(12))*(1+Q(5,P-2))
    assert low<Q(".016")
    return hi(endpoint),finite,hi(low)

def logar(x):
    return logarithm(x)[1]

def disks():
    a=Q(12)
    r=Q(".55")
    Y=Q("5.9")
    J=Q("2.55")
    assert a-U(a)>Q("7.3")
    assert positive_exp_lo(Q("7.3"))>999
    assert PHI*exp_small_hi(Q("1.98"))*a*(a+2)<Q(".03")*positive_exp_lo(a)
    assert PHI+Q(".03")<2*Q("1.59")
    assert a*tan_hi(Q("1.59")/a)<Q("1.65")
    assert 3*PLO*Q(".999")-4/a>Q("9.08")>Y+PHI
    assert 1/(1-1/(2*Y))<Q("1.1")
    assert Q("1.65")*(1+Q("4.4")/(a*Y))+Q("4.4")/Y<J
    assert Y**2>Q("8.8")
    assert (1+a/Y+J/a)/PLO<Q(".11")*a
    assert Q(".11")*exp_small_hi(Q("4.4")/a)<Q(".16")
    assert 1-Q(1,14)>Q(".928")
    assert U(a)-a/14+4/a<Q("4.1")
    assert r+r/(r*a+2)<Q(".614")
    assert U(r*a)-r*a/(r*a+2)<Q("3.37")
    A=Q(".928")**2-Q(".614")**2
    B=Q(".928")*Q("4.1")+Q(".614")*Q("3.37")
    C=Q("4.1")**2+Q("9.08")**2-Q("3.37")**2
    assert A>0 and C-B**2/A>0
    assert Q("1.5")+U(Q("1.5")*a)/a<Q("1.92")
    h=Q("1.15")
    z=Q(".41")
    assert J*Q("1.92")/a<z
    assert Y/(2*J)>h
    assert h*logarithm(1+(1+r)/h)[0]*logarithm(1+2*z+2*z*z)[0]/(2*z)>Q(".91")
    assert logar(1/r)+Q(".29")<Q(".89")
    c=exp_small_hi(4/a)*M*P*(1+Q("1.92")*a/15)
    assert c/Q("1.5")**P<Q(".16")*a
    assert c*(1+Q(".89")/2)/r<Q(".16")*a*positive_exp_lo(Q(".29")*P)
    assert Q(".6")*a*2*PLO*Q(".999")>45
    assert 36+U(Q(36))<45
    assert Q(".8")*2*PLO*Q(".999")>4
    assert U(Q(28))<Q(".5")*28
    assert exp_small_hi(4/a)*M<1
    assert 1/(Q(".6")*a)+Q(".5")<Q(".64")
    assert P*Q(".64")/(4**5*Q("2.4")**(P-5))<Q(".001")
    assert 1/(3*(Q(".6")-1/a)**3)<Q("2.5")
    assert Q(".16")*Q(".6")+Q(".001")*Q("2.5")<Q(".099")
    assert exp_small_hi(Q("1.98"))*(1+2/a)<Q("8.5")
    v=PHI/2*Q(".099")*Q("8.5")*(a**3+3*a*a+6*a+6)/positive_exp_lo(a)
    assert v<Q(".019")
    return hi(v)

if __name__=="__main__":
    side=sides(80)
    big=disks()
    print("endpoint, 184 left intervals, radial pairs:",*side)
    print("large disk bound:",big)
    full=sum(side)+big+total
    print("independent near total:",full)
    assert full<Q(".239")
    print("near total < .239 < 1/4")
