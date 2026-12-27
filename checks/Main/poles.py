"""Directed integer enclosures for the signed pole identity, via algebraic
roots of unity. Compares an independently counted derangement polynomial.
Run with python -I -B -S Main/poles.py. These checks are not a proof premise.
"""
from fractions import Fraction as F
from math import factorial,comb
assert __debug__
S=10**72
def ceil(n,d):
    return -((-n)//d)
class R:
    def __init__(self,a,b=None):
        if b is None:
            v=F(a)*S
            a,b=v.numerator//v.denominator,ceil(v.numerator,v.denominator)
        self.lo,self.hi=a,b
        assert a<=b
    def __add__(self,y):
        y=asR(y)
        return R(self.lo+y.lo,self.hi+y.hi)
    __radd__=__add__
    def __neg__(self): return R(-self.hi,-self.lo)
    def __sub__(self,y): return self+(-asR(y))
    def __rsub__(self,y): return asR(y)+(-self)
    def __mul__(self,y):
        y=asR(y)
        p=[a*b for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return R(min(p)//S,ceil(max(p),S))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=asR(y)
        assert y.lo>0
        return self*R(S*S//y.hi,ceil(S*S,y.lo))
    def __pow__(self,k):
        assert type(k) is int and k>=0
        if k==0:return R(1)
        half=self**(k//2)
        return half*half*(self if k%2 else R(1))
    def radius(self): return max(abs(self.lo),abs(self.hi))
def asR(x):
    return x if type(x)==R else R(x)
def root(v,k):
    v=F(v)
    lo,hi=0,6*S
    while hi>lo+1:
        m=(hi+lo)//2
        if m**k*v.denominator>v.numerator*S**k: hi=m
        else: lo=m
    assert lo**k<=v*S**k<=hi**k
    return R(lo,hi)
def atan(t):
    t=F(t)
    s=sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(66))
    return R(s)+R(0,1) # next exponent 133
def log(u):
    z=(u-1)/(u+1)
    assert abs(z)<=F(1,2)
    s=2*sum(z**(2*j+1)/(2*j+1) for j in range(128))
    return R(s)+R(-1,1)
pi=16*atan(F(1,5))-4*atan(F(1,239))
assert 5**133>S and 2**256>S and 3*S<pi.lo<pi.hi<4*S
def mul(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c
def exp_phase(P):
    a,b=P.numerator,P.denominator
    sign=1 if a*2<b else -1
    if b==2: return R(0),R(-1)
    if b==3: return R(F(sign,2)),-root(3,2)/2
    assert b==4
    return sign*root(2,2)/2,-root(2,2)/2
def count(n,v):
    # Inclusion-exclusion on fixed positions, using the Eulerian recurrence.
    A=[1];row=[1]
    for k in range(1,n+1):
        prev=row+[0]
        row=[(i+1)*prev[i]+((k-i)*prev[i-1] if i else 0) for i in range(k)]
        A.append(sum(a*v**j for j,a in enumerate(row)))
    return sum((-1)**(n-j)*comb(n,j)*A[j] for j in range(n+1))
def verify(u,L=96,nmax=32):
    v=-u
    P=1/(1+u)
    amp=root(u**P.numerator,P.denominator)
    real=-log(u)
    powers=[R(0) for _ in range(nmax+1)]
    bare=[R(0) for _ in range(nmax+1)]
    count_wrong=0
    for l in range(L):
        b=(2*l+1)*pi
        div=(real*real+b*b)*P
        inv=real/div,-b/div
        q=exp_phase(P); phase=q
        for j in range(2*l%(2*P.denominator)):
            phase=mul(phase,q)
        w=inv
        for n in range(1,nmax+1):
            w=mul(w,inv)
            powers[n]+=mul(phase,w)[0]
            bare[n]+=w[0]
    widths=[]
    for n in range(2,nmax+1):
        denom=n*(2*L)**n*(pi*P)**(n+1)
        rem=amp*factorial(n)/denom
        partial=2*factorial(n)*amp*powers[n]
        true_value=v*count(n,v)
        assert partial.lo-rem.hi<=S*true_value<=partial.hi+rem.hi
        # v*D_n(v) has denominator dividing u.denominator**n for n>=2.
        D=u.denominator**n
        length=(partial.hi-partial.lo+2*rem.hi)*D
        assert length*10**6<150*S
        widths.append(length)
        wrong=2*factorial(n)*bare[n]-v*count(n,v)
        bound=(R(factorial(n))/denom).hi
        if wrong.lo>bound or wrong.hi<-bound: count_wrong+=1
        else:
            print('Phase-free coincidence not excluded at',v,'n',n)
            assert v==F(-1,3) and n==3 and 1+3*v==0
    print('v',v,'verified',len(widths),'max grid width in millionths (up)',
          ceil(max(widths)*10**6,S),'phase-free formula excluded',count_wrong)
    return len(widths),count_wrong
if __name__=='__main__':
    assert count(6,F(-1))==-61
    runs=[verify(u) for u in (F(1,3),F(1,2),F(1),F(2),F(3))]
    print('n=2..32, ell=0..95 plus conjugates and both infinite tails')
    print('total and phase-free exclusions',tuple(map(sum,zip(*runs))))
    print('PASS')
