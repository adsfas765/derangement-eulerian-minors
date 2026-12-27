"""Recreate each certificate in memory and test both raw and grid inequalities."""
from fractions import Fraction as F
from pathlib import Path
from math import comb
from itertools import permutations
from collections import Counter
import runpy
if not __debug__: raise SystemExit("Assertions must be enabled")

def build(limit):
    # Derangement excedances, in the original variable. Verify low rows by literal enumeration.
    X=[[1],[1,1]]
    for m in range(2,limit):
        p,q=X[-1]+[0],X[-2]+[0,0]
        row=[(k+1)*p[k]+(m+1-k)*p[k-1]+(m+1)*q[k-1] for k in range(m+1)]
        assert row==row[::-1] and row[0]==1
        X.append(row)
    for n in range(2,9):
        vals=Counter(sum(i<b for i,b in enumerate(p)) for p in permutations(range(n)) if all(i!=b for i,b in enumerate(p)))
        assert vals==Counter({k+1:v for k,v in enumerate(X[n-2])})
    print('direct permutation enumeration n=2..8 OK')
    Z=[]
    for m,row in enumerate(X):
        y=[0]*(m+1)
        for j,v in enumerate(row):
            weight=1
            for k in range(j+1):
                y[k]+=weight*v
                weight=weight*(j-k)//(k+1)
        assert y[0]==sum(row) and y[-1]==1
        if m>=2:
            b,e=[0]+Z[-1]+[0],[0]+Z[-2]+[0,0]
            assert all(y[k]==(m+1-k)*(b[k]+b[k+1])+(m+1)*(e[k]+e[k+1]) for k in range(m+1))
        Z.append(y)
    print('X binomial shift vs translated recurrence',len(Z),'rows OK')
    return Z
def lower_tail(d,N,D,V,r):
    a=d+1
    def U(m,e):
        # l_(m+e)/l_m. Signed offset e, absolute majorant.
        return F(a-e,a)**(m+2)*r**(comb(m+e+1,2)-comb(m+1,2))
    out=U(d+D+1,-D-1)
    assert 2*U(d+D+2,-D-2)<out
    diag=1-F((N+3)*d+N+2,d)*F(d,a)**(N+2)
    val=diag-F(1025,1024)*(sum(U(N,i) for i in range(1,d+1))+2*sum(U(N,-i) for i in range(1,D+1))+2*V*out)
    assert val>F(60890676,10**8)
    return (10**15*val)//1
def check(vectors):
    u=1<<176
    def cutoff(d):return 3*(d+1)**2+14*(d+1)
    expected={(d,t) for d in range(1,9) for t in range(d,cutoff(d))}
    assert all(type(x)==list and len(x)==3 and all(type(i) is int for i in x[:2]) for x in vectors)
    assert len(vectors)==len(expected)==1432 and {(d,t) for d,t,_ in vectors}==expected
    data={(d,t):q for d,t,q in vectors}
    Z=build(cutoff(8))
    cnt=0
    report={}
    print('d N starts rows tail_floor_1e15 raw_min_floor_1e20 (t,m) fixed_min_floor_1e20 (t,m)')
    for d in range(1,9):
        a=d+1
        N,D,V=cutoff(d),7*a,1<<(14*d)
        r=F(2*a*a+2*a+1,2*a*a)
        assert 1+F(1,a)<r<F(2*a+1,2*a-1)
        c=[65536]
        for n in range(1,N+d):
            x,y=divmod(c[-1]*r.numerator**n,r.denominator**n)
            c.append(x+int(y!=0))
        margin=lower_tail(d,N,D,V,r)
        for t in range(d,N):
            q=data[d,t]
            assert type(q) is list and len(q)==N+d and all(type(v) is int and abs(v)<=V*u for v in q)
            assert q[:t]==[0]*t and q[t]>0 and q[N:]==[u]*d and all(abs(q[n])<=2*u for n in range(N-D,N))
        raw=(2,1,0,0)
        fixed=(2*u*u,0,0)
        rows=0
        for m in range(d,N):
            den=c[m]*a**(m+2)
            # literal indices, no implicit shortening via zip
            exact=[0]*d
            grid=[0]*d
            for n in range(d,m+d+1):
                top=Z[m][n-d]*c[n]
                sgn=1 if (m-n)%2==0 else -1
                exact.append(sgn*top)
                grid.append(sgn*((top<<176)//den))
            for t in range(d,m+1):
                q=data[d,t]
                v=sum(q[n]*exact[n] for n in range(t,m+d+1))
                w=sum(q[n]*grid[n] for n in range(t,m+d+1))-(N+d)*V*u
                assert v*100000000>99999999*u*den,(d,t,m)
                assert 2*w>u*u,(d,t,m)
                if v*raw[1]<raw[0]*den*u:raw=(v,den*u,t,m)
                if w<fixed[0]:fixed=(w,t,m)
                rows+=1
        assert rows==(N-d)*(N-d+1)//2
        print(d,N,N-d,rows,margin,(10**20*raw[0])//raw[1],raw[2:],(10**20*fixed[0])//(u*u),fixed[1:],flush=True)
        scale=10**60
        rmin=(2*raw[0]*scale)//raw[1]-scale
        fmin=(2*fixed[0]*scale)//(u*u)-scale
        assert min(rmin,fmin)>99999999*10**52
        report[d]=(N-d,rows,rmin,*raw[2:],fmin,*fixed[1:])
        cnt+=rows
    assert cnt==174072
    print('PASS',len(data),'integer vectors,',cnt,'rows in each of the two checks, 8 tail constants.')
    return report

def generate():
    p=Path(__file__).resolve().parent/'Main'/'eight.py'
    orig=runpy.run_path(str(p))
    saved=orig['solvecert']
    witnesses=[]
    def collect(A,d,N,u):
        for t,v in enumerate(saved(A,d,N,u),start=d):
            witnesses.append([d,t,list(v)])
            yield v
    orig['check'].__globals__['solvecert']=collect
    for d in range(1,9):orig['check'](d)
    assert len(witnesses)==1432 and sum(len(q) for d,t,q in witnesses)==363464
    print('Reconstructed 1432 vectors with 363464 integers from source. Original checker passed.',flush=True)
    return witnesses

if __name__=="__main__":
    check(generate())
