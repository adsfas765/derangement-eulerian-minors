"""Direct integer audit of ../Main/eight.py. Uses only its candidate builder."""
from math import comb, factorial
from pathlib import Path
from runpy import run_path
from fractions import Fraction as Q
from hashlib import sha256

def require(ok, *issue):
    if not ok:
        raise ValueError(issue)

def shifted_rows(nmax):
    # A_0=A_1=1. Ordinary Eulerian recurrence in the original variable.
    Euler=[[1],[1]]
    F=[]
    for n in range(2,nmax+3):
        old=Euler[-1]
        row=[1]+[(j+1)*old[j]+(n-j)*old[j-1] for j in range(1,n-1)]+[1]
        require(row==row[::-1] and sum(row)==factorial(n),'Euler',n)
        Euler.append(row)
        z=[0]*n
        for h,coeff in enumerate(Euler):
            mult=(-1 if (n-h)%2 else 1)*comb(n,h)
            for j,x in enumerate(coeff):
                z[j]+=mult*x
        require(z[0]==0 and z[1]==z[-1]==1 and min(z)>=0 and z[1:]==z[:0:-1],'D',n)
        # D_n(v)/v at v=1+z by ordinary binomial translation.
        f=[0]*(n-1)
        for j,x in enumerate(z[1:]):
            w=1
            for k in range(j+1):
                f[k]+=x*w
                w=w*(j-k)//(k+1)
        require(f[0]==sum(z) and f[-1]==1,'translate',n)
        F.append(f)
    return F

def tail(a,N,D,v):
    # Integer comparisons for the entire infinite tail.
    d=a-1
    r=Q(2*a*a+2*a+1,2*a*a)
    require(1+Q(1,a)<r<Q(2*a+1,2*a-1)<Q(a,a-1),'ratio',d)
    # r^i-1 has positive linear term and (1-1/a)^i >= 1-i/a.
    def major(m,e):
        return Q(a-e,a)**(m+2)*r**(e*m+e*(e+1)//2)
    # L_{h+1}/L_h = (1+1/n)^(n+1)(n+1)/(a*r^n), n=a+h.
    # For n>=1 the first factor is <=4. The second decreases for n>=a.
    h=D+1
    n=a+h
    require(8*(n+1)*r.denominator**n < a*r.numerator**n,'geometric',d)
    # C_i / r^{i(i+1)/2} is increasing and at most 2^16+a.
    Cplus=Q(65536+a,65536)
    require(Cplus < Q(1025,1024),'ceiling',d)
    pos=sum(major(N,e) for e in range(1,d+1))
    neg=sum(major(N,-e) for e in range(1,D+1))
    require(N-D>=d and N+2>a,'domain',d)
    n=N+2
    bad=Q((n+1)*(a-1)**n+n*(a-1)**(n-1),a**n)
    far=2*v*major(d+h,-h)
    # Check both a sharper independent bound and the rounded constant.
    sharp=1-bad-Cplus*pos-2*neg-far
    original=1-bad-Q(1025,1024)*(pos+2*neg+far)
    require(3*original.numerator>original.denominator and sharp>=original,'tail',d)
    return (100*original.numerator)//original.denominator

def audit(d,F,build):
    a=d+1
    N=3*a*a+14*a
    D=7*a
    u=1<<176
    v=1<<(14*d)
    A=[[] for _ in range(N)]
    raw=[[] for _ in range(N)]
    cp=[1<<16]
    for i in range(1,N+d):
        num=(2*a*a+2*a+1)**i*cp[-1]
        den=(2*a*a)**i
        cp.append((num+den-1)//den)
        require((cp[i]-1)*den < num <= cp[i]*den,'scale',d,i)
    scale=[a**(i+2)*cp[i] for i in range(N)]
    for m in range(d,N):
        for n,f in enumerate(F[m],d):
            w=f*cp[n]
            raw[m].append(-w if (n-m)%2 else w)
        # Only used to ask for the same candidates as the short proof.
        A[m]=[0]*d+[(1 if w>=0 else -1)*(abs(w)*u//scale[m]) for w in raw[m]]
    xs=build(A,d,N,u)
    count=starts=0
    digest=sha256()
    for t,x in enumerate(xs,d):
        starts+=1
        require(t<N and len(x)==N+d and all(type(q) is int for q in x),'vector',d,t)
        require(not any(x[:t]) and x[t]>0 and x[N:]==[u]*d,'suffix',d,t)
        require(all(-u*v<=q<=u*v for q in x),'global size',d,t)
        require(all(-2*u<=q<=2*u for q in x[N-D:N]),'local size',d,t)
        for q in x: digest.update(q.to_bytes(40,'big',signed=True))
        for m in range(t,N):
            # Test the exact rational row by clearing ONE common denominator.
            # Neither rounded entries of A nor residual estimates enter this test.
            total=sum(w*q for w,q in zip(raw[m][t-d:],x[t:m+d+1],strict=True))
            require(2*total>u*scale[m],'row',d,t,m)
            count+=1
    require(starts==N-d and 2*count==(N-d)*(N-d+1),'complete',d)
    lim=tail(a,N,D,v)
    print('layer',d,'N',N,'starts',starts,'rows',count,'tail floor/100',lim,
          'vectors',digest.hexdigest(),flush=True)
    return starts,count

if __name__=='__main__':
    source=Path(__file__).resolve().parent.parent/'Main'/'eight.py'
    build=run_path(str(source))['solvecert']
    F=shifted_rows(3*9**2+14*9-1)
    tests=[audit(d,F,build) for d in range(1,9)]
    print('TOTAL starts',sum(t[0] for t in tests),'rows',sum(t[1] for t in tests))
