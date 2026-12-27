"""Optional independent rational audit of the manuscript and the upper barrier.
Uses explicit directed scalar bounds. No variable number of layers or start points.
Run: python -I -B -S Gamma/check_seam.py
"""
from fractions import Fraction as Q
from math import factorial as fac,isqrt
if not __debug__:
    raise RuntimeError('enable assertions')

S=10**15
def down(x):
    return Q((x*S)//1,S)
def up(x):
    return -down(-x)
def sqlo(x):
    assert x>=0
    return Q(isqrt((x*S*S)//1),S)
def sqhi(x):
    return sqlo(x)+Q(1,S)
def exlo(x):
    x=Q(x)
    assert 0<=x<=5
    return down(sum(x**i/fac(i) for i in range(33)))
def exhi(x):
    x=Q(x)
    assert 0<=x<=5
    return up(exlo(x)+Q(1,S)+2*x**33/fac(33))
def loglo(x):
    x=Q(x)
    assert 1<=x<=4
    z=(x-1)/(x+1)
    return down(2*sum(z**j/j for j in range(1,60,2)))
def loghi(x):
    x=Q(x)
    z=(x-1)/(x+1)
    return up(loglo(x)+Q(1,S)+2*z**61/(61*(1-z*z)))
def trig(x,k,l):
    x=Q(x)
    assert 0<=x<=2 and k in (0,1) and l in (7,8)
    return sum((-1)**j*x**(2*j+k)/fac(2*j+k) for j in range(l+1))
def sl(x):
    return down(trig(x,1,7))
def sh(x):
    return up(trig(x,1,8))
def cl(x):
    return down(trig(x,0,7))
def ch(x):
    return up(trig(x,0,8))
def atan_bounds(x):
    assert 0<x<=Q(1,2)
    y=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(16))
    return y,y+x**33/33

# tangent addition, pi/4=atan(1/2)+atan(1/3)
p0,p1=Q('3.14159'),Q('3.14160')
q0,q1=atan_bounds(Q(1,2))
w0,w1=atan_bounds(Q(1,3))
assert p0<4*(q0+w0)<4*(q1+w1)<p1
a0,a1=p0/2,p1/2

def barriers():
    def mul(f,g):
        ans=[0]*(len(f)+len(g)-1)
        for i,s in enumerate(f):
            for j,t in enumerate(g):ans[i+j]+=s*t
        return ans
    f=[p1/2,1/p0]
    poly=mul(mul(f,f),mul([p1*p1,0,1],[p1,1,1/(2*p0)]))
    for i,(x,y) in enumerate(zip(poly,'5 7.2 6.4 6.4 5.8 4.1 1.6'.split())):
        assert x*4*fac(i) < Q(y)*p0**3*(1+(i==0))
    assert p1<Q('3.2')
    assert a0**4/6-a1**6/120>Q(2,3)
    assert Q('.23')*a0>Q('.361') and a1*a1-1-Q('.361')<Q('1.107')
    assert 4*Q('.361')*Q('.861')>Q('1.107')**2
    assert Q('.147')*a0>Q('.23')
    print('upper harmonic barrier and inverse-angle bounds PASS')

def sin_at_most_halfpi_lower(x):
    # Lower bound for sin(min(x,pi/2)).
    return sl(min(x,a0))

def check():
    beta=Q('.37')
    print('i b0_lower(1e-3) D_lower(1e-3) C_upper(1e-3) I6_upper(1e-6)')
    for i in range(10):
        x,y=Q(i,10),Q(i+1,10)
        s0=sl(a0*x)
        s1=sh(a1*y) if i<9 else Q(1)
        u0=ch(a0*x)
        u1=cl(a1*y) if i<9 else Q(0)
        l0,l1=3-y,Q('3.147')-x
        c0=down(loglo(3-y-s1)/(a1*l1))
        c1=up(min(a1*u0,loghi((Q('3.147')-x-s0)/cl(Q('.23'))))/(a0*l0))
        assert 0<=c0<=c1<Q('.26')
        B=up(2*p1*(u0-c0*s0)/(l0*(1+c0*c0)))
        b=down(2*p0*(s0+c0*u1)/(l1*(1+c1*c1)))
        assert B>0 and b>0
        if i<3:
            h=Q('.38')
            assert c1<h and u1>h*s1
            delta=(h-c0)/(1+h*c0)
            assert 1000*delta<[164,177,193][i]
            assert 1000*b>[377,656,939][i] and 2*delta<b
            assert 2*p1*(s1+h*u0)/(l0*(1+h*c0))<Q('1.8')
            assert Q('1.8')+5*Q('.2')<p0
            # Positive h. Use a cosine lower bound here, keep u0 for upper bounds.
            T=down(2*p0*(s0+h*cl(a1*x))/(l1*(1+h*c1)))
            D=down(min((1+4*(1+h*c)/(l1*(1+c*c)))/sqhi(1+h*h) for c in (c0,c1)))
            C=up(max(1/sin_at_most_halfpi_lower(T),1/(1-1/exlo(5))))
        else:
            D=down((1+4/l1)/sqhi(1+c1*c1))
            C=up(1/sin_at_most_halfpi_lower(b))
        sec=up(1/cl(beta*a1*y))
        F=exhi(loghi(sec)/beta)
        assert F/D<Q('.60') and F/(4+s0)<Q('.41')
        inner=C*exhi(B)*(F/D)**6
        outer=(F/(4+s0))**6*(1+(4+s0)/20)
        ans=sec*sqhi(6/(8*p0))*(inner+outer)
        print(i,b*1000//1,D*1000//1,-(-C*1000//1),-(-ans*10**6//1))
        assert ans*1000<[63,46,40,35,33,33,33,35,37,40][i]
    final=p1*(41+Q('.13')*(65-48)+Q('.26')*(48-41))/1000
    assert final<Q('.145')
    print('jump upper millionths',-(-final*10**6//1),'PASS')

if __name__=='__main__':
    barriers()
    check()
