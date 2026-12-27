"""Independent rational interval audit of the two geometric inputs.
No imports from other files. Produces an integer subdivision certificate."""
from fractions import Fraction as R
from functools import cache

def rounded(lo,hi):
    scale=10**16
    return R((lo*scale)//1,scale),-R((-hi*scale)//1,scale)

def sub(a,b):
    return a[0]-b[1],a[1]-b[0]

def add(*terms):
    return tuple(map(sum, zip(*terms)))

def mul(*terms):
    lo=hi=R(1)
    for a,b in terms:
        vals=(lo*a,lo*b,hi*a,hi*b)
        lo,hi=min(vals),max(vals)
    return lo,hi

def singleton(x):
    return x,x

def scale(a,q):
    return mul(a,singleton(q))

def inverse(a):
    assert a[0]>0
    return 1/a[1],1/a[0]

def square(a):
    lo,hi=a
    return 0 if lo<=0<=hi else min(lo*lo,hi*hi),max(lo*lo,hi*hi)

def less(a,b):
    return a[1]<b[0]

@cache
def exp_bounds(x):
    x=R(x)
    if x<0:
        return inverse(exp_bounds(-x))
    assert x<=32
    z=x/32
    a=term=R(1)
    for i in range(1,21):
        term*=z/i
        a+=term
    b=a+2*term*z/21
    for _ in range(5):
        a,b=rounded(a*a,b*b)
    return a,b

def atan_half(x):
    assert 0<=x<=R(1,2)
    x=R(x)
    term=x
    t=0
    for j in range(24):
        t+=term/(2*j+1)
        term*=-x*x
    return rounded(t,t+term/49)

PI=scale(add(atan_half(R(1,2)),atan_half(R(1,3))),4)
PI2=square(PI)
assert R("3.14159")<PI[0]<PI[1]<R("3.14160")

def arctan(x):
    if x<0:
        return scale(arctan(-x),-1)
    if x>2:
        return sub(scale(PI,R(1,2)),atan_half(1/x))
    if x>R(1,2):
        return add(scale(PI,R(1,4)),arctan((x-1)/(x+1)))
    return atan_half(x)

@cache
def angle(x):
    z=scale(inverse(PI),x)
    return add(scale(PI,R(1,2)),(arctan(z[0])[0],arctan(z[1])[1]))

@cache
def logistic(x):
    return inverse(add(singleton(1),exp_bounds(-x)))

@cache
def qval(x):
    return mul(inverse(angle(-x)),PI)

def check_q(a,b):
    # Clear every denominator beforehand.
    x=(a,b)
    sigma=logistic(a)[0],logistic(b)[1]
    q=qval(a)[0],qval(b)[1]
    d=add(square(x),PI2)
    t=sub(mul(d,sigma),x)
    if t[0]<=R('3.4'): return False
    dt=add(scale(mul(x,sigma),2),mul(d,sigma,sub(singleton(1),sigma)),singleton(-1))
    qt=mul(q,t)
    ddt=mul(d,dt)
    c=sub(scale(qt,2),ddt)
    qt3=mul(qt,t,t)
    u=sub(scale(qt3,6),scale(mul(PI2,add(qt,ddt)),2))
    v=mul(q,q,q,c)
    return (less(square(q),scale(t,R('1.2'))) and u[0]>0 and
            max(abs(v[0]),abs(v[1]))<R('.8')*qt3[0] and
            less(scale(u,-R('.003')),v) and less(scale(v,8),u) and
            less(mul(c,PI2),scale(mul(t,t,t),6)) and add(qt,c)[0]>0)

def check_angle(a,b):
    return angle(b+1+exp_bounds(b)[1])[1]<R('1.37')*angle(a)[0]

def cover(f,a,b,depth=0):
    if f(a,b): return 1,depth
    assert depth<12,(a,b)
    x=(2*a+b)/3
    y=(a+2*b)/3
    results=[cover(f,u,v,depth+1) for u,v in ((a,x),(x,y),(y,b))]
    return sum(z[0] for z in results),max(z[1] for z in results)

def outside():
    # Angle at X <= -3 or X >= 3.
    C=R('1.05')
    assert 1+exp_bounds(-3)[1]<C
    assert C*C*(9+PI2[1])<R('.37')**2*((3-C)**2+PI2[0])**2
    assert -27+3*(C*C-PI2[0])+2*C*PI2[1]<0
    assert R('1.37')*angle(R(3))[0]>PI[1]
    # x <= -16.  T >= |x|, -1<T_x<0, q<=1/(1-1/16).
    assert (16**2+PI2[1])*exp_bounds(-16)[1]<1
    assert (1-exp_bounds(-16)[1])*16>2
    assert R(16,15)<R('1.07')
    assert R('1.07')**2/R(16)<R('1.2')
    assert R('1.07')**2*(R('2.14')/16**2+(1+PI2[1]/16**2)/16)<R('.09')
    assert 6-2*PI2[1]/16**2>5
    assert R('.09')*PI2[1]<6
    # x >= 32.  theta=atan(pi/x), q <= x + 4/x.
    assert PI2[1]/(3-PI2[1]/32**2)<4
    assert 1-R(1,32)-exp_bounds(-32)[1]>R('.968')
    assert (32**2+PI2[1])*exp_bounds(-32)[1]<R('.01')
    assert R(8,32)+(PI2[1]-32**2)/(PI2[1]+32**2)<0
    assert R(1)/(1+PI2[1]/32**2)>R('.98')
    assert (1+R(4,32**2))**2/R('.968')<R('1.05')
    assert (1+R(4,32**2))**2*R('1.01')/R('.968')**3<R('1.2')
    assert 6-2*PI2[1]/(R('.968')*32**2)**2*(1+R('2.01')/R('.968'))>R('5.9')
    assert R('1.2')/32**2<R('.003')*R('5.9')
    assert R('.98')**2>R('1.2')*(1+R(4,32**2))/32
    assert 32/PI[0]*(R(1,24)+PI[1]/128+R('.525')/30)<R('.9')

if __name__=='__main__':
    if not __debug__: raise RuntimeError("need assertions")
    outside()
    print("analytic endpoint constants and harmonic mixed derivative passed")
    print("q and U on [-16,32], ternary leaves and depth:",cover(check_q,R(-16),R(32)))
    print("angle on [-3,3], ternary leaves and depth:",cover(check_angle,R(-3),R(3)))
