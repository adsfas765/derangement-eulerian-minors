"""Exact coefficient checks by direct weighted permutation enumeration.
No use of the transfer matrix, nested kernels, EGF or Gamma estimates.
The exponent of x_t is packed in digit t, radix 8. The other exponent at
the same position is determined by the homogeneous degree b_t.
"""
from itertools import permutations, combinations
from collections import Counter
from functools import cache
from hashlib import sha256
from math import comb
assert __debug__
N=5
H=4
assert H<8
@cache
def row(W):
    pol=[Counter() for _ in range(N)]
    for p in permutations(W):
        j=sum(a>b for a,b in zip(p,W))
        fixed=sum(8**i for i,k in zip(W,p) if i==k)
        pol[j][fixed]+=1
    return pol
@cache
def signs(J):
    return [(V,(-1)**sum(a>b for j,a in enumerate(V) for b in V[j+1:])) for V in permutations(J)]
def det(I,J,L):
    R=[row(tuple(k for k in range(n) if not (L>>k)&1)) for n in I]
    poly=Counter()
    for perm,s in signs(J):
        if any(not r[j] for r,j in zip(R,perm)): continue
        t={0:s}
        for r,j in zip(R,perm):
            u=Counter()
            for a,x in t.items():
                for b,y in r[j].items(): u[a+b]+=x*y
            t=u
        poly.update(t)
    return {e:x for e,x in poly.items() if x}
def degree(e):
    return sum(e//8**k%8 for k in range(N))
def degrees(I,J):
    if not I[0] or any(i<=j for i,j in zip(I,J)): return set()
    low,skip=(I[0],1) if J[0]==0 else (0,0)
    high=low+sum(i-1-j for i,j in zip(I[skip:],J[skip:]))
    return set(range(low,high+1))
def audit():
    stats=[0]*6
    digest=sha256()
    for h in range(1,H+1):
        for I in combinations(range(N+1),h):
            top=I[-1]
            b=[sum(i>k for i in I) for k in range(top)]
            for J in combinations(range(N),h):
                base=det(I,J,0)
                assert all(v>0 for v in base.values())
                if I[0]: assert {degree(e) for e in base}==degrees(I,J)
                stats[0]+=1;stats[1]+=len(base)
                masks={e:sum(1<<k for k,c in enumerate(b) if e//8**k%8==c) for e in base}
                ar=[]
                for L in range(1<<top):
                    shift=sum(c*8**k for k,c in enumerate(b) if (L>>k)&1)
                    poly={e+shift:z for e,z in det(I,J,L).items()}
                    assert poly=={e:z for e,z in base.items() if masks[e]&L==L}
                    ar.append(Counter({e:(-1)**L.bit_count()*z for e,z in poly.items()}))
                for k in range(top):
                    for S in range(1<<top):
                        if (S>>k)&1: ar[S].update(ar[S^(1<<k)])
                for S,z in enumerate(ar):
                    selected={e:y for e,y in z.items() if y}
                    assert selected=={e:y for e,y in base.items() if masks[e]&S==0}
                    assert all(y>0 for y in selected.values())
                    stats[2]+=1
                    stats[3]+=int(bool(selected))
                    stats[4]+=len(selected)
                    stats[5]+=sum(selected.values())
                    digest.update(f"{I} {J} {S} {sorted(selected.items())}\n".encode())
    print('n=0..5, j=0..4, h=1..4, all subsets of marked positions')
    print('minors, monomials, marked cases, nonzero, retained monomials, coefficient sum',stats)
    print('sha256',digest.hexdigest())
    print('Direct deletion, exact polynomial positivity, and degree support PASS')
if __name__=='__main__': audit()
