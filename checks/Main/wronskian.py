"""Exact tests of the Schur expansion, shifted minors, mixed differences and Stirling specialization."""
from itertools import product, permutations, combinations, accumulate
from math import comb, prod, factorial
from functools import lru_cache

if not __debug__: raise RuntimeError('Assertions required')
memo=lru_cache(maxsize=None)

@memo
def signs(h):
    return [(p,(-1)**sum(a>b for i,b in enumerate(p) for a in p[:i])) for p in permutations(range(h))]

def det(m):
    return sum(e*prod(r[b] for r,b in zip(m,p)) for p,e in signs(len(m)))

def mul(f,g):
    h=[0]*(len(f)+len(g)-1)
    for j,b in enumerate(g):
        if b:
            for i,a in enumerate(f):
                h[i+j]+=a*b
    return h

def trim(arr):
    while arr and arr[-1]==0: arr.pop()
    return tuple(arr)

def add_to(arr,b,sgn):
    if len(arr)<len(b):arr.extend([0]*(len(b)-len(arr)))
    for i,x in enumerate(b):arr[i]+=sgn*x

@memo
def A(m):
    if not m:return (1,)
    f=(0,)+A(m-1)+(0,)
    return tuple((j+1)*f[j+1]+(m+1-j)*f[j] for j in range(m+1))

@memo
def norm_deriv(m,b):
    p=A(m)
    for j in range(b):
        p=tuple(i*p[i] for i in range(1,len(p)))
    assert all(v%factorial(b)==0 for v in p)
    return tuple(v//factorial(b) for v in p)

@memo
def W(I,B):
    out=[]
    for p,e in signs(len(I)):
        f=[1]
        for a,b in zip(I,p):
            g=norm_deriv(a,B[b])
            if not g:break
            f=mul(f,g)
        else:
            add_to(out,f,e)
    return trim(out)

@memo
def explicit(m,j):
    return sum((-1)**k*comb(m+2,k)*(j+1-k)**(m+1) for k in range(j+1))

@memo
def minor(I,J):
    if any(a<b for a,b in zip(I,J)):return 0
    return det([[explicit(a,b) for b in J] for a in I])

@memo
def pascal(J,B):
    return det([[comb(j,b) for b in B]for j in J])

def diff(I,q):
    for a in product(*(range(j+1) for j in q)):
        yield tuple(i+c for i,c in zip(I,accumulate(a))),(-1)**(sum(q)-sum(a))*prod(comb(n,t) for n,t in zip(q,a))

@memo
def stir(n,r):
    if r<0 or r>n:return 0
    if not n:return int(not r)
    return r*stir(n-1,r)+stir(n-1,r-1)

@memo
def onto(m,b):
    r=m+1-b
    return factorial(r)*stir(m+1,r) if r>=0 else 0

@memo
def schur(J,y):
    if len(J)==1:return y[0]**J[0]
    return sum(y[-1]**(sum(J)-sum(L)-len(L))*schur(L,y[:-1])
               for L in product(*(range(a,b)for a,b in zip(J,J[1:]))))

@memo
def alternant(I,y):
    return det([[sum(c*u**j for j,c in enumerate(A(i))) for u in y]for i in I])

def run():
    cnt1=cnt2=positive=zero=0
    for h in range(1,5):
        for I in combinations(range(6),h):
            for q in product(range(3),repeat=h):
                if sum(q)>2:continue
                T=tuple(i+v for i,v in zip(I,accumulate(q)))
                shifted=list(diff(I,q))
                cs={}
                for J in combinations(range(T[-1]+1),h):
                    c=sum(e*minor(R,J) for R,e in shifted)
                    assert c>=0 and (c>0)==(all(i>=j for i,j in zip(T,J)) and (J!=(0,) or not sum(q)))
                    if c: cs[J]=c
                for y in (tuple(range(h)),tuple(2*k+1 for k in range(h))):
                    v=prod(b-a for a,b in combinations(y,2))
                    assert v*sum(c*schur(J,y) for J,c in cs.items())==sum(e*alternant(R,y) for R,e in shifted)
                    cnt1+=1
                for B in combinations(range(7),h):
                    raw=[]
                    for R,e in shifted:add_to(raw,W(R,B),e)
                    raw=trim(raw)
                    rhs=[0]*(sum(T)+1)
                    for J,c in cs.items():
                        if all(j>=b for j,b in zip(J,B)):
                            k=pascal(J,B)
                            assert k>0
                            rhs[sum(J)-sum(B)]+=k*c
                    assert raw==trim(rhs)
                    upp=sum(T)-sum(B)
                    allowed=all(t>=b for t,b in zip(T,B))
                    if allowed:
                        positive+=1
                        assert len(raw)==upp+1
                        assert all(x>0 for x in raw[1:])
                        assert (raw[0]==0)==(h==1 and B==(0,) and sum(q)>0)
                    else:
                        zero+=1
                        assert not raw
                    st=sum(e*det([[onto(m,b)for b in B] for m in R]) for R,e in shifted)
                    assert sum(raw)==st and (st>0)==allowed
                    cnt2+=1
    assert W((1,2),(0,1))==(3,2,1)
    assert W((2,3),(0,1))==(7,20,36,8,1)
    print("alternants at distinct integer nodes",cnt1)
    print("polynomial mixed differences, incl. Stirling specialization",cnt2)
    print("nonzero",positive,"zero",zero)
    print("W(1,2;x), W(2,2;x):",W((1,2),(0,1)),W((2,3),(0,1)))
    print("PASS")
if __name__=='__main__': run()
