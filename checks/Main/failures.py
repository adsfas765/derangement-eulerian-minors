"""Check two failed strengthenings by exact independent integer formulas."""
from itertools import permutations, combinations
from math import comb,prod

def by_sum(A):
    n=len(A)
    return sum((-1)**sum(x>y for i,x in enumerate(p)for y in p[i+1:])*
               prod(row[j] for row,j in zip(A,p)) for p in permutations(range(n)))

def cross(A):
    m=[row[:] for row in A]
    prev=sign=1
    for k in range(len(m)-1):
        j=next((z for z in range(k,len(m)) if m[z][k]),None)
        if j is None:return 0
        if j!=k:
            m[k],m[j]=m[j],m[k]
            sign=-sign
        for r in range(k+1,len(m)):
            for c in range(k+1,len(m)):
                x=m[k][k]*m[r][c]-m[r][k]*m[k][c]
                assert x%prev==0
                m[r][c]=x//prev
        prev=m[k][k]
    return sign*m[-1][-1]

def E(m,j):
    return sum((-1)**k*comb(m+2,k)*(j+1-k)**(m+1) for k in range(j+1))
def X(m,j):
    n=m+2
    return sum((-1)**(n-k)*comb(n,k)*E(k-1,j+1) for k in range(1,n+1))
def run():
    M=[[E(m,j) if j%2==0 else (m+2)*sum(E(m,k) for k in range(j)) for j in range(4)] for m in range(4)]
    print("alternating prefix substitutions",M,"det",cross(M))
    assert cross(M)==by_sum(M)==-53
    R=[[y for j in range(3)for y in (X(m,j),X(m+1,j+1)-(j+2)*X(m,j+1))]for m in range(7)]
    print("interleaving",R)
    neg=[]
    count=0
    for h in range(1,7):
        for I in combinations(range(7),h):
            for J in combinations(range(6),h):
                B=[[R[a][b] for b in J] for a in I]
                d=by_sum(B)
                assert d==cross(B)
                if d<0:neg.append((I,J,d))
                count+=1
    assert count==comb(13,6)-1 and neg==[(tuple(range(1,7)),tuple(range(6)),-5447680)]
    print("total nonempty minors in the displayed block",count,"negative cases",neg)
    print("PASS auxiliary matrices only")
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    run()
