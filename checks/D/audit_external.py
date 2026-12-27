"""Independent check of the row-shift reduction and the E1 constants.

No imports from other scripts. Exact integers and rationals only.
"""
from fractions import Fraction as F
from itertools import permutations,combinations,product
from math import comb,prod
from functools import cache

@cache
def A(n,j):
    if n==0:
        return int(j==0)
    if j<0 or j>=n:
        return 0
    return sum((-1)**b*comb(n+1,b)*(1+j-b)**n for b in range(j+1))

@cache
def T(n,j):
    # Inclusion-exclusion, fixing exactly a prescribed subset.
    return sum((-1)**i*comb(n,i)*A(n-i,j) for i in range(n+1))

def X(m,j):
    return T(m+2,j+1) if m>=0 else 0

def check_polys():
    # Independent definitions from all permutations up to 8 letters.
    for n in range(9):
        a,d = [0]*(n+1),[0]*(n+1)
        for s in permutations(range(n)):
            a[sum(x>y for x,y in zip(s,s[1:]))]+=1
            if all(i!=v for i,v in enumerate(s)):
                d[sum(i<v for i,v in enumerate(s))]+=1
        for j in range(n+1):
            assert a[j]==A(n,j)
            assert d[j]==T(n,j)
    count=0
    for m in range(61):
        n=m+2
        assert X(m,0)==X(m,m)==1
        for j in range(m+1):
            x=X(m,j)
            assert x==X(m,m-j)>0
            if m>=2:
                assert x==(j+1)*X(m-1,j)+(m+1-j)*X(m-1,j-1)+(m+1)*X(m-2,j-1)
            a=j+1
            b=m-j
            z=sum(comb(i,b)*X(m,i) for i in range(b,m+1))
            bound=a**n-(n+1)*(a-1)**n-n*(a-1)**(n-1)
            assert bound<=x<=z<=a**n
            stirling=sum((-1)**(a-i)*comb(a,i)*i**n for i in range(a+1))
            assert stirling==sum(comb(i,n-a)*A(n,i) for i in range(n-a,n))
            assert x<=z<=stirling
            count+=1
    print('Eulerian/derangement permutation counts: n=0..8')
    print('X coefficient identities and bounds: m=0..60, entries =',count)


@cache
def signed_columns(J):
    return tuple((p,(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])) for p in permutations(J))

@cache
def minor(V,I,J):
    return sum(sign*prod(V(i,j) for i,j in zip(I,p)) for p,sign in signed_columns(J))

@cache
def successors(K):
    return tuple(v for take in product((0,1),repeat=len(K)) if any(take)
                 for v in [tuple(x+y for x,y in zip(K,take))]
                 if all(x<y for x,y in zip(v,v[1:])))


def check_differences():
    count=0
    for h in range(1,5):
        cols=list(combinations(range(7),h))
        for I in combinations(range(6),h):
            Ip=tuple(i+1 for i in I)
            weights={K:minor(comb,Ip,K) for K in combinations(range(Ip[-1]+1),h) if all(k<=i for k,i in zip(K,Ip))}
            assert all(w>0 for w in weights.values())
            for q in range(6):
                if q:
                    new={}
                    for K,w in weights.items():
                        for H in successors(K):
                            new[H]=new.get(H,0)+w
                    weights=new
                for J in cols:
                    lhs=sum((-1)**(q-z)*comb(q,z)*minor(A,tuple(i+z for i in Ip),J) for z in range(q+1))
                    rhs=sum(w*minor(T,H,J) for H,w in weights.items())
                    assert lhs==rhs>=0
                    assert (rhs>0)==(q>=max(j-i for i,j in zip(I,J)) and (J!=(0,) or q==0))
                    count+=1
    print('direct differences vs independent positive-path sum, q=0..5:',count)


def le(x):
    """Two-sided bounds for exp(x), 0 <= x <= 40."""
    u=F(x)/64
    assert 0<=u<=F(5,8)
    t=v=F(1)
    for i in range(1,15):
        v=v*u/i
        t+=v
    return t**64,(t+v*u/14)**64


def em(x):
    return 1/le(x)[0]


def up(x):
    # Return integer millionths rounded upwards.
    return -((-x*10**6)//1)


def check_right():
    # Machin via the differences of consecutive partial sums.
    def arc(x):
        t=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(8))
        return t,t+x**17/17
    a,b=arc(F(1,5))
    c,d=arc(F(1,239))
    lo,hi=16*a-4*d,16*b-4*c
    assert F('3.14159')<lo<hi<F('3.14160')
    Y=hi/2-F('1.2')/hi+(F('1.2')/hi)**3/3
    assert Y<F('1.21')
    assert F('.2')*Y**2/(1-F('.08')*Y**2)<F('.35')
    assert F('.2')*hi**2/(1-F('.08')*Y**2)<F('2.5')
    assert em('1.2')<F(1,3) and 1/(6*lo)<F('.06')
    Tmin=F(3,4)*(F('1.2')**2+lo*lo)-F('1.2')
    assert Tmin>F('7.26')
    assert (1+(hi/Tmin)**2)<F('1.19')
    finite=F(0)
    for x,q,C,delta,z,m in [(4,5,9,'.55','1.7',2),(8,F('8.5'),15,'.72','2',2),
                            (32,F('32.125'),56,'.91','5.4',5)]:
        z=F(z)
        assert x*x+9*lo*lo<4*lo*lo*z*z
        if x==4:
            assert lo/4-(4-lo)/(4+lo)>hi/q
        else:
            assert F(x)/(1-hi*hi/(3*x*x))<q
        assert (q+F('.006')*Y*Y)*F('1.19')<C*F('.69')
        finite+=C*em(10*F(delta))*(m-1+(z/F(m+F('.5')))**10*(1+F(m+F('.5'))/9))
    for i,top in [(2,F('1.01')),(3,F('.81'))]:
        assert hi/4+(hi-i)/(hi+i)<top
        assert F('.2')*top*top/(1-F('.08')*top*top)<(F('.23') if i==2 else F('.14'))
    for x,u in [(2,'.95'),(3,'.82'),(4,'.699'),(5,'.59'),(6,'.5'),(8,'.36')]:
        assert 1+8*lo**2/(x*x+lo**2)>le(2*F(u))[1]
    for x,c,d in [(4,'1.67','.59'),(5,'2.6','.5'),(6,'3.5','.36')]:
        assert le(2*(x-F(c)))[0]>x*x+9*hi**2
        assert F(c)*(F(d)-F('2.5')/(x*x))>F('.72')
    for u,v,c in [(8,16,'.68'),(16,24,'.81'),(24,32,'.86')]:
        c=F(c)
        assert le(2*u*(1-c))[0]>u*u+9*hi**2
        assert c*(4*lo**2*v/(v*v+5*lo**2)-F('2.5')/u)>F('.91')
    assert 1-em(32)-F(1,32)>F('.968')
    assert (32+F(4,32)+F('.006')*Y*Y)*(1+hi**2/(F('.968')*1024)**2)<32*F('1.01')
    assert 1+hi*hi/1024<F('1.01')**2
    assert le(F('1.7')+F('2.5')/1024)[1]<2*lo/F('1.01')
    assert le(F('.2')*32-1-F('2.5')/1024)[0]>F('1.01')*32
    assert 128*em(32)<F('1e-8')
    assert 1+(F(65,32)*hi)**2<49
    assert le('6.4')[0]>7*64
    assert F('1.01')/(F('.96')*F('.8'))<F('1.4')
    assert 4*lo**2*1024/(1024+5*lo**2)>37
    assert 4*hi**2*42/1024<2
    assert lo**2*1024/(1024+lo**2)>F('9.75')
    assert le('3.6')[1]<40
    assert F('.1')*(F('1.8')*49-F('2.5'))>7*F('1.2')
    c=F('.225')
    end=F('1.01')*em(64*c)*(64**2/c+128/c**2+2/c**3)
    middle=F('1.4')*(88*em(10)+em('3.45')+5*em('5.57')+em('8.4')/(1-em('1.2')))
    total=finite+middle+end+F('1e-8')
    assert total<F('.173')
    print('independent E1 upper millionths: finite, middle, end, total =',
           [up(u) for u in (finite,middle,end,total)])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check_right()
    check_polys()
    check_differences()
    print('PASS')
