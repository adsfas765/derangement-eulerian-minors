"""Derangement-kernel near aliases: complete exact bound for p >= 10.

Self-contained rational arithmetic, Python 3.10+.  See the manuscript.
The interval decomposition follows Appendix C of the certificate manuscript.
The leading exponent, point bound, middle certificates and disk factors differ.
"""
from fractions import Fraction as F
from functools import cache
from math import isqrt

SCALE = 10**10
p0 = 10
M = F(133,1000)


def floorq(x, n=SCALE):
    assert isinstance(x,(F,int))
    return F((x*n)//1, n)


def ceilq(x, n=SCALE):
    return -floorq(-x, n)


def sqrtlo(x):
    assert x >= 0
    return F(isqrt((x*SCALE*SCALE)//1), SCALE)


@cache
def elh(x):
    x = F(x)
    assert -16 <= x <= 16
    if x < 0:
        a,b = elh(-x)
        return floorq(1/b),ceilq(1/a)
    u = x/16
    v = y = F(1)
    for n in range(1,21):
        v = v*u/n
        y += v
    return floorq(y**16),ceilq((y+2*v*u/21)**16)


def elog(x):
    return elh(x)[0]


def ehig(x):
    return elh(x)[1]


@cache
def logsmall(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    v = sum(2*z**j/j for j in range(1,30,2))
    return v, v+2*z**31/(31*(1-z*z))


@cache
def loglh(x):
    x = F(x)
    assert x > 0
    if x < 1:
        l,h = loglh(1/x)
        return -h,-l
    i = 0
    while x>2:
        i += 1
        x /= 2
    l,h = logsmall(x)
    ll,hh = logsmall(F(2))
    return floorq(l+i*ll),ceilq(h+i*hh)


def ln(x):
    return loglh(x)[0]


def lnup(x):
    return loglh(x)[1]


def U(x):
    return F('1.98')+lnup(x+2)


def short_atan(x):
    assert -F(1,2) <= x <= F(1,2)
    v = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(17))
    e = abs(x)**35/35
    return floorq(v-e),ceilq(v+e)


i1,j1 = short_atan(F(1,5))
i2,j2 = short_atan(F(1,239))
pi0,pi1 = 16*i1-4*j2,16*j1-4*i2
assert F('3.14159') < pi0 < pi1 < F('3.14160')


@cache
def atan(x):
    x=F(x)
    if x<0:
        a,b=atan(-x)
        return -b,-a
    if x>1:
        a,b=atan(1/x)
        return pi0/2-b, pi1/2-a
    if x>F(1,2):
        a,b=short_atan((x-1)/(x+1))
        return pi0/4+a,pi1/4+b
    return short_atan(x)


@cache
def alpha(x):
    a,b=sorted((x/pi0,x/pi1))
    return pi0/2+atan(a)[0], pi1/2+atan(b)[1]


def cosine(x):
    assert 0 <= x <= 1
    return 1-x*x/2+x**4/24-x**6/720


def tanhi(x):
    return ceilq((x-x**3/6+x**5/120)/cosine(x))


@cache
def power_low(x):
    c = floorq(cosine(F('.37')*alpha(x)[1]))**100
    l,h=0,10**8
    while h>l+1:
        m=(l+h)//2
        if F(m,10**8)**37 < c:
            l=m
        else:
            h=m
    return F(l,10**8)


def initial_checks():
    assert __debug__
    assert F('1.98') > 1+F('.28')+lnup(2)
    assert lnup(1/F('.28')) < F('1.28')
    assert 2*pi0*p0*p0*M*M > p0+1
    assert 15**2 < 8*pi0*p0
    c=F('1.05')
    assert 1+ehig(-3) < c
    assert c*c*(9+pi1**2) < F('.37')**2*((3-c)**2+pi0**2)**2
    assert -27+3*(c*c-pi0**2)+2*c*pi1**2 < 0
    assert F('1.37')*alpha(F(3))[0] > pi1
    angle_seen=[]
    for i in range(-300,300):
        x,y=F(i,100),F(i+1,100)
        assert F('1.37')*alpha(x)[0] > alpha(y+1+ehig(y))[1]
        angle_seen.append((x,y))
    assert angle_seen==[(F(k-300,100),F(k-299,100)) for k in range(600)], "coverage: angles"
    x=F('-1.2')
    assert (x*x+pi1**2) < (F('1.1')*power_low(x)*(1+elog(-x)))**2
    assert 2+U(2)<2*pi0
    assert -x+(2+1/(1+elog(-x)))*pi1 < 8 or (x*x+((2+1/(1+elog(-x)))*pi1)**2 < 64)
    print('angle intervals = 600; beta and elementary constants PASS')


def ratios(y,z):
    # |X|<=z, X<=y. Lower bounds on real and constant first radial ratios.
    a=power_low(y)
    c=F(1)/(1+elog(-y))
    u=pi0**2/(z*z+pi0**2)
    return floorq(a*sqrtlo(1+8*u)), floorq(a*sqrtlo(1+((1+2/c)**2-1)*u))


def left():
    p=p0
    end=M*(1+F(8,15))*F('.55')**p
    assert end<F('.0006')
    total=0
    t=2*F('.606')**p*(1+F(5,2*(p-1)))
    left_seen=[]
    for i in range(-60,55):
        x,y=F(i,50),F(i+1,50)
        z=max(abs(x),abs(y))
        k,h=ratios(y,z)
        assert h>=k>F('1.35')
        assert 1-1/k>F(1,p)
        assert 9+(z/pi0)**2<F('3.03')**2
        d0=pi0**2+(0 if x*y<=0 else min(x*x,y*y))
        d1=pi1**2+z*z
        t0=d0/(1+ehig(y))+x
        t1=d1/(1+elog(x))+y
        assert t0>0
        B=(pi1/alpha(x)[0]+F('.006')*alpha(y)[1]**2)*(t1+pi1**2/t0)/d0
        total += ceilq((y-x)*B*M*p*((1+t)*k**(-p)+h**(-p)))
        left_seen.append((x,y))
    assert left_seen==[(F(k-60,50),F(k-59,50)) for k in range(115)], "coverage: left"
    assert total<F('.027')
    print('X < -1.2                         <=',ceilq(end,10**6))
    print('-1.2 <= X <= 1.1 (115 intervals) <=',ceilq(total,10**6))
    return ceilq(end+total,10**6)


def radial():
    p=p0
    assert elog(F('1.1'))>3
    for j,a in [(1,F('3.4')),(2,F(7)),(5,F('20.5'))]:
        assert (2*j+1)*pi0*F('.75')>a+U(a)
    assert F('4.1')*(1+1/F('22.5'))<2*pi0*F('.75')
    assert U(F('3.4'))<F('1.25')*F('3.4')
    def pair(r,t):
        assert t <= (1-F(1,p))*r
        return 2*M*(1+r/6)*(t/r)**p
    total=pair(F('3.4'),F('2.25'))+3*pair(F(7),F('2.25'))
    total+=pair(F('20.5'),F(12))*(1+F(5,p-2))
    assert total<F('.016')
    print('radial tails                     <=',ceilq(total,10**6))
    return ceilq(total,10**6)


def medium_box(a,b,x,k):
    p=p0
    c,d=(F(2),F('.56')) if k==1 else (F('2.5'),F('.85'))
    X=max(x,a-U(a))
    P=floorq(1/(1+ehig(-X)))
    A=max(x*P,a-U(a))
    V=(2*k+1)*pi0*P
    W=sqrtlo(A*A+V*V)
    r1=W-U(W)
    assert r1>0
    r0=floorq(r1+(W-r1-U(r1))*(r1+2)/(r1+3))
    R=floorq(r0/b)
    if x<F('1.9'):
        R=max(R,F(1))
    assert R>F('.6')
    C=M*p*(1+(c*b+U(c*b))/15)
    far=ceilq(C/c**p)
    if R>=c:
        return far
    Y=V-pi1
    z0,z1=floorq(Y/b),ceilq(c+U(c*a)/a)
    if z0>=z1:
        return far
    ang=min(pi1/a,(pi1/a+atan(pi1/(X+1+elog(X)))[1])/2)
    assert 0 < ang < 1
    s1=min(F(1),tanhi(ang))
    Q=max(F(0),d-ln(R))
    assert Q<2 and Q/(1+R)<=F(9,10)
    H0,H1=F(100),F(100)
    for z in (z0,z1):
        for j in range(5):
            s=s1*j/4
            D=ln(floorq((1+s*z)**2+z*z))/2
            B=Q*(s*z/(1+R)+s*s/(1+s*s))
            H0=min(H0,D-B)
            H1=min(H1,F(p-1,p)*D-B+a*s*z/p)
    H0=floorq(H0-s1*s1/64)
    H1=floorq(H1-s1*s1/64)
    assert min(H0,H1)>0,(a,x,k,H0,H1)
    direct=1/(pi0*z0*elog(min(F(16),p*H1)))
    radial=C*(1+Q/2)*max(1,1/R)/elog(d*p)
    return ceilq(max(far,direct,radial))


def medium():
    assert atan(pi1/(F('2.1')+elog(F('1.1'))))[1]<F('.56')
    assert pi1/F('2.25')+F('.56')<2
    assert tanhi(F(1))<F('1.56')
    assert pi0*F('1.25')>F('3.92')
    assert F('1.56')*(1+lnup(F('3.92')))<F('3.92')
    x=F('1.9')
    assert ratios(x,x)[0]>1
    assert x/(1+elog(-x))<6-U(6)
    total=0
    count=0
    visits=[]
    def term(a,b,x,k):
        result=medium_box(a,b,x,k)
        visits.append((a,b,x,k))
        return result
    for i in range(9,48):
        a,b=F(i,4),F(i+1,4)
        cases=[F('1.9')]
        if a<6:
            cases.append(F('1.1'))
        score=max(2*term(a,b,x,1)+6*term(a,b,x,2) for x in cases)
        count+=2*len(cases)
        total+=ceilq(score*lnup(b/a))
    expected={(F(i,4),F(i+1,4),x,k) for x,last in ((F('1.1'),24),(F('1.9'),48)) for i in range(9,last) for k in (1,2)}
    assert len(visits)==count==len(expected)==108 and set(visits)==expected, "coverage: 108 boxes"
    assert total<=F('.187086')
    print('middle (108 regions)             <=',ceilq(total,10**6))
    return ceilq(total,10**6)


def disks():
    p=p0
    a=F(12)
    r=F('.55')
    Y=F('5.9')
    J=F('2.55')
    assert a-U(a)>F('7.3')
    assert elog(F('7.3'))>999
    assert pi1*ehig(F('1.98'))*a*(a+2)<F('.03')*elog(a)
    assert pi1+F('.03')<F('3.18')
    assert F('1.59')/(1-(F('1.59')/a)**2/2)<F('1.65')
    assert 3*pi0*F('.999')-4/a>F('9.08')>Y+pi1
    assert 1/(1-1/(2*Y))<F('1.1')
    assert F('1.65')*(1+F('4.4')/(a*Y))+F('4.4')/Y<J
    assert Y*Y>F('8.8')
    assert (1+a/Y+J/a)/pi0<F('.11')*a
    assert F('.11')*ehig(F('4.4')/a) < F('.16')
    assert 1-F(1,14)>=F('.928')
    assert U(a)-a/14+4/a<F('4.1')
    assert r+r/(r*a+2)<F('.614')
    assert U(r*a)-r*a/(r*a+2)<F('3.37')
    A=F('.928')**2-F('.614')**2
    B=F('.928')*F('4.1')+F('.614')*F('3.37')
    C=F('4.1')**2+F('9.08')**2-F('3.37')**2
    assert A>0 and A*C>B*B
    assert F('1.5')+U(F('1.5')*a)/a<F('1.92')
    assert J*F('1.92')/a<F('.41')
    assert Y/(2*J)>F('1.15')
    h=F('1.15')
    z=F('.41')
    assert h*ln(1+(1+r)/h)*ln(1+2*z+2*z*z)/(2*z)>F('.91')
    assert lnup(1/r)+F('.29')<F('.89')
    c=ehig(4/a)*M*p*(1+F('1.92')*a/15)
    assert c/(F('1.5')**p) < F('.16')*a
    assert c*(1+F('.89')/2)/r < F('.16')*a*elog(F('.29')*p)
    assert F('.6')*a*2*pi0*F('.999')>45
    assert 36+U(36)<45
    assert F('.8')*2*pi0*F('.999')>4
    assert U(28)<F('.5')*28
    assert ehig(4/a)*M<1
    assert 1/(F('.6')*a)+F('.5')<F('.64')
    assert p*F('.64')/(4**5*F('2.4')**(p-5))<F('.001')
    assert 1/(3*(F('.6')-1/a)**3)<F('2.5')
    assert F('.16')*F('.6')+F('.001')*F('2.5')<F('.099')
    assert ehig(F('1.98'))*(1+2/a)<F('8.5')
    total=pi1/2*F('.099')*F('8.5')*(a**3+3*a*a+6*a+6)/elog(a)
    assert total<F('.019')
    print('large disks                      <=',ceilq(total,10**6))
    return ceilq(total,10**6)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable Python assertions')
    initial_checks()
    result=left()+radial()+medium()+disks()
    assert result<F('.25')
    print('p >= 10, total <=',result,'< 1/4; PASS')
