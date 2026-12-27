"""Independent checks of the supplied edge and prefix, no code imported from the kit."""
from pathlib import Path
from hashlib import sha256
from math import comb, factorial, lcm
from functools import cache
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Use normal Python with assertions enabled.")

@cache
def elt(m,j):
    if not 0<=j<=m: return 0
    j=min(j,m-j)
    return sum((-1)**b*comb(m+2,b)*(j+1-b)**(m+1) for b in range(j+1))

def divide(a,b):
    assert b>0
    q,r=divmod(a,b)
    assert not r
    return q

def edge(s,n):
    # Fraction-free elimination with an upper bandwidth s.
    # Before step i the first s entries from column i are all we need.
    # Column i+s is still d[i] times the original column.
    d=[1]
    mat=[[elt(r+s,j) for j in range(s)] for r in range(n)]
    for i in range(n):
        p=mat[i][0]
        assert p>0 and elt(i+s,i+s)==1
        for r in range(i+1,n):
            u=mat[r]
            mat[r]=[divide(p*u[j]-u[0]*mat[i][j],d[i]) for j in range(1,s)]+[p*elt(r+s,i+s)-u[0]]
        d.append(p)
    return d

def checkedge():
    h,w=edge(1,159),[0]+edge(2,158)
    for n in range(1,160):
        hn=Q(h[n],h[n-1])/2**(n+1)
        assert Q(1,4)<=hn<=2 and w[n]>=h[n-1]>=1
        if n>=2:
            zn=Q(w[n],w[n-1])/3**(n+1)
            assert Q(1,27)<=zn<=2
            assert Q(w[n],h[n]*h[n-1])*2<=Q(w[n-1],h[n-1]*h[n-2])
    print("independent banded Bareiss:",len(h)-1,len(w)-2,"leading determinants")
    print("h_1..6",h[1:7],"w_2..7",w[2:8])
    n=160
    for c,a,b in ((4,Q(4,3),Q(1,2)),(54,Q(5,4),Q(2,3))):
        assert a**4*b**3<1 and 2*c*a**(n+1)*b**120<1
    assert 96*3**n < 4**n and 2304*8**n<9**n
    assert 54*2**10<=3**10 and n**12*2**n<=3**n and 2*(n+1)**12<3*n**12
    assert 200*n*2**93<3**93
    assert n*n-20*n>240*93 and 2*n+1-20>240
    assert 4*(n+2)*2**(n+1)<3**(n+1)
    assert 128*3**(n+1)<4**(n+1) and 4*2**n<3**(n+1)
    print("edge induction constants at 160: PASS")
    return h,w

def threshold(k):
    if k<=2: return 0
    m0=lcm(*range(1,k))
    hn=(20 if k<=6 else 10)*sum(m0//t for t in range(1,k))
    m=0
    for j in range(2,k+1):
        t=0
        while hn*(k+1-j)*(j-1)**(t+1)>m0*j**(t+1):
            t+=1
        m=max(m,t)
    return m

def digest(vals):
    b=[]
    for x in vals:
        q=x.to_bytes((x.bit_length()+7)//8,"big")
        b.append(len(q).to_bytes(8,"big")+q)
    return sha256(b"".join(b)).hexdigest()

def prefix(h,w):
    data=Path(__file__).resolve().parents[1]/"kit"/"prefix.tsv"
    records=data.read_text(encoding="utf-8-sig").splitlines()
    K=32
    cut=[0]+[threshold(k) for k in range(1,K+1)]
    top=max(cut)
    assert top==cut[-1]==145
    old=[[1]*(K+1) for _ in range(top+K+1)]
    now=[[elt(i,j) for j in range(K)] for i in range(top+K)]
    cols=mult=rate=0
    for k in range(1,K+1):
        v=[r[0] for r in now]
        assert v[0]==1 and v[1]==h[k] and v[2]==w[k+1]
        assert [str(k),str(cut[k]),"1",str(v[cut[k]].bit_length()),digest(v[:cut[k]+1])]==records[k].split()
        for j in range(K+1-k):
            assert now[j][j]==1
            for i in range(len(now)-1):
                assert (now[i][j]>0)==(i>=j)
                assert (now[i+1][j]>now[i][j])==((i+1>=j) and (k,j)!=(1,0))
                cols+=1
        for i in range(top):
            mult+=int(v[i+1]*old[i][0]<k*v[i]*old[i+1][0])
            rate+=int(v[i+1]<factorial(k)*v[i])
        nxt=[]
        for i in range(len(now)-1):
            row=[]
            for j in range(K-k):
                if i<j:
                    row.append(0)
                else:
                    row.append(divide(now[i][j]*now[i+1][j+1]-now[i][j+1]*now[i+1][j],old[i+1][j+1]))
            nxt.append(row)
        old,now=now,nxt
    print("all 32 prefix digests match; cutoffs",cut[1:])
    print("required prefix inequalities",sum(cut),"adjacent minors checked",cols)
    print("exploratory, k=1..32, s=0..144: failures of N, factorial",mult,rate)

if __name__=="__main__":
    prefix(*checkedge())
