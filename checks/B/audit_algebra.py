"""Independent small exact check of the Pascal compound transition."""
from itertools import combinations, product, permutations
from math import comb, factorial

def demand(ok,*where):
    if not ok: raise ArithmeticError(where)

def minor(A,I,J):
    # Direct fraction-free elimination with row exchange.
    if not J: return 1
    a=[[A[i][j] for j in J] for i in I]
    h=len(I)
    p=sg=1
    for k in range(h-1):
        if a[k][k]==0:
            for l in range(k+1,h):
                if a[l][k]:
                    a[k],a[l]=a[l],a[k]
                    sg=-sg
                    break
            else: return 0
        for i in range(k+1,h):
            for j in range(k+1,h):
                a[i][j],r=divmod(a[i][j]*a[k][k]-a[i][k]*a[k][j],p)
                demand(r==0,'exact elimination')
        p=a[k][k]
    return sg*a[-1][-1]

def test(maxn=8):
    # Independent descent and derangement-excedance counts by enumeration.
    E=[[0]*maxn for _ in range(maxn)]
    T=[[0]*maxn for _ in range(maxn+1)]
    T[0][0]=1
    for n in range(1,maxn+1):
        for w in permutations(range(n)):
            E[n-1][sum(x>y for x,y in zip(w,w[1:]))]+=1
            if all(i!=x for i,x in enumerate(w)):
                T[n][sum(x>i for i,x in enumerate(w))]+=1
        demand(sum(E[n-1])==factorial(n),'Euler',n)
    P=[[comb(i,j) for j in range(maxn+1)] for i in range(maxn+1)]
    X=[row[1:] for row in T[2:]]
    nX=nQ=plus=nz=0
    for h in range(1,maxn+1):
        ids=list(combinations(range(maxn),h))
        mids=list(combinations(range(maxn+1),h))
        if h<maxn:
            short=list(combinations(range(maxn-1),h))
            for I in short:
                for J in short:
                    z=minor(X,I,J)
                    demand(z>=0 and (z>0)==all(i>=j for i,j in zip(I,J)),'X',I,J,z)
                    nX+=1
        C=[[minor(T,I,J) for J in ids] for I in mids]
        demand(all(min(row)>=0 for row in C),'T',h)
        Ecomp={I:[minor(E,I,J) for J in ids] for I in ids}
        # Enumerate simultaneous increments by a bit vector, no matrix powers.
        seq={K:i for i,K in enumerate(mids)}
        steps=[]
        for K in mids:
            dest=[]
            for mask in range(1,1<<h):
                U=tuple(k+((mask>>i)&1) for i,k in enumerate(K))
                if U in seq: dest.append(seq[U])
            steps.append(dest)
        for I in ids:
            A=tuple(i+1 for i in I)
            weights=[minor(P,A,K) for K in mids]
            demand(min(weights)>=0,'P',I)
            for q in range(maxn-I[-1]):
                val=[0]*len(ids)
                for w,row in zip(weights,C):
                    if w:
                        for j,v in enumerate(row): val[j]+=w*v
                for j,J in enumerate(ids):
                    observed=sum((-1)**(q-b)*comb(q,b)*Ecomp[tuple(i+b for i in I)][j]
                                 for b in range(q+1))
                    prediction=(q==0 if J==(0,) else all(i+q>=k for i,k in zip(I,J)))
                    demand(observed==val[j] and observed>=0 and (observed>0)==prediction,
                           'shift',I,J,q,observed,val[j],prediction)
                    nQ+=1
                    plus+=(q>0)
                    nz+=(observed>0)
                after=[0]*len(mids)
                for w,targets in zip(weights,steps):
                    if w:
                        for j in targets: after[j]+=w
                weights=after
    print('permutations',sum(factorial(n) for n in range(1,maxn+1)))
    print('X minors',nX,'all feasible strictly positive')
    print('compound comparisons',nQ,'q>0',plus,'strict',nz,'zero',nQ-nz)
if __name__=='__main__': test()
