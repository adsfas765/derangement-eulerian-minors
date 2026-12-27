"""Finite tests of simultaneous and mixed gap differences. Not a proof premise."""
from itertools import combinations,permutations,product
from math import comb,prod
from functools import cache
from collections import defaultdict
from hashlib import sha256
assert __debug__
M=14
A=[[0]*(M+1) for i in range(M+1)]
A[0][0]=1
for m in range(1,M+1):
    for j in range(m+1):
        A[m][j]=(j+1)*A[m-1][j]+(m+1-j)*(A[m-1][j-1] if j else 0)
def entry(n,j):
    if n==0: return int(j==0)
    return sum((-1)**h*comb(n+1,h)*(j-h+1)**n for h in range(j+1))
T=[[sum((-1)**(i-b)*comb(i,b)*entry(b,j) for b in range(i+1)) for j in range(M+1)] for i in range(M+1)]
@cache
def minorT(H,J):
    U=[[T[i][j] for j in J] for i in H]
    d,sgn=1,1
    for a in range(len(U)-1):
        r=next((r for r in range(a,len(U)) if U[r][a]),None)
        if r is None: return 0
        if r!=a: U[r],U[a]=U[a],U[r]; sgn=-sgn
        for r in range(a+1,len(U)):
            for j in range(a+1,len(U)):
                v=U[r][j]*U[a][a]-U[r][a]*U[a][j]
                U[r][j],rem=divmod(v,d)
                assert not rem
        d=U[a][a]
    return U[-1][-1]*sgn
@cache
def leibniz_terms(J):
    return [(P,(-1)**sum(a>b for j,a in enumerate(P) for b in P[j+1:])) for P in permutations(J)]
@cache
def detA(I,J):
    s=0
    for P,sign in leibniz_terms(J):
        b=sign
        for i,j in zip(I,P):
            b*=A[i][j]
            if b==0: break
        s+=b
    return s
def moved(I,Z):
    return tuple(i+sum(Z[:a+1]) for a,i in enumerate(I))
@cache
def stencil(Q):
    return [(z,(-1)**(sum(Q)-sum(z))*prod(comb(b,a) for b,a in zip(Q,z))) for z in product(*(range(a+1) for a in Q))]
def direct(I,J,Q):
    return sum(coeff*detA(moved(I,z),J) for z,coeff in stencil(Q))
def rolling(I,Q):
    a0={():1}
    for a in reversed(range(len(I))):
        gap=I[a]+1 if a==0 else I[a]-I[a-1]
        a0={(0,)+H:c for H,c in a0.items() if not H or H[0]>0}
        for j in range(gap+Q[a]):
            a1=defaultdict(int)
            for H,c in a0.items():
                for u in product((0,1),repeat=len(H)):
                    if j>=gap and not any(u): continue
                    K=tuple(i+b for i,b in zip(H,u))
                    if len(set(K))==len(K): a1[K]+=c
            a0=a1
    return a0
def verify(himax,hjmax,qmax,hmax,with_rolling):
    counts=[0]*5
    digest=sha256()
    for h in range(1,hmax+1):
        qs=[q for q in product(range(qmax+1),repeat=h) if sum(q)<=qmax]
        for I in combinations(range(himax+1),h):
            for Q in qs:
                if with_rolling: Hs=rolling(I,Q)
                Moved=moved(I,Q)
                for J in combinations(range(hjmax+1),h):
                    val=direct(I,J,Q)
                    expected=(not any(Q) if J==(0,) else all(k>=j for k,j in zip(Moved,J)))
                    assert val>=0 and (val>0)==expected,(I,J,Q,val)
                    counts[0]+=1;counts[1+(val==0)]+=1
                    if not any(Q[1:]): counts[3]+=1
                    if with_rolling:
                        total=0
                        for K,c in Hs.items():
                            x=minorT(K,J)
                            assert x>=0
                            total+=x*c
                        assert total==val,(I,J,Q,val,total)
                        counts[4]+=1
                    digest.update(f"{I}/{J}/{Q}={val}\n".encode())
        detA.cache_clear()
    print('limits',himax,hjmax,qmax,hmax,'total,positive,zero,simultaneous,rolling',counts,'sha256',digest.hexdigest(),flush=True)
if __name__=='__main__':
    verify(4,5,2,3,True)
    verify(6,7,4,4,False)
    assert detA((0,2),(0,1))==4 and detA((1,2),(0,1))==3
    print("Individually shifting the first row only: 4 -> 3. All covered tests passed.")
