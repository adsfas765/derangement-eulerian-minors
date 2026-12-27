"""Eight exact low-layer certificates for the short verification of the derangement triangle, Brenti 2.13.
Only integer operations and fractions are used.  Do not use -O.
"""
from fractions import Fraction as Q

def solvecert(A,d,N,u):
    # Generate a candidate for every suffix. Only the final test matters.
    B = [r[:N] for r in A]
    f = [0]*N
    for i in reversed(range(d,N)):
        row = B[i]
        z = u-sum(A[i][N:])
        f[i] = (u*z-sum(row[j]*f[j] for j in range(i+1,len(row))))//row[i]
        for j in range(d,i):
            row[j] = (row[j]*u)//row[i]
        for h in range(max(d,i-d),i):
            v = B[h][i]
            for j in range(d,i):
                B[h][j] -= (row[j]*v)//u
    left = [[(j,x) for j,x in enumerate(B[i]) if x and j<i] for i in range(N)]
    for t in range(d,N):
        x = [0]*t+[u]*(N+d-t)
        for i in range(t,N):
            x[i] = f[i]-sum(w*x[j] for j,w in left[i])//u
        yield x

def check(d):
    a = d+1
    N,D,u = 3*a*a+14*a, 7*a, 2**176
    r = 1+Q(1,a)+Q(1,2*a*a)
    assert d<=N-D and 1+Q(1,a)<r<Q(2*a+1,2*a-1)
    assert (2**16+a)*1024 < 2**16*1025
    C = [2**16]
    for i in range(1,N+d):
        C.append(-(-C[-1]*r.numerator**i//r.denominator**i))
    A = [[] for _ in range(N)]
    Fo,F = [],[1]
    for m in range(1,N):
        H = [(m+1-j)*(x+y) for j,(x,y) in enumerate(zip(F+[0],[0]+F))]
        if m>=2:
            for j,f in enumerate(Fo):
                H[j]+=(m+1)*f
                H[j+1]+=(m+1)*f
        Fo,F = F,H
        if m>=d:
            A[m] = [0]*d+[(-1 if (m+n)%2 else 1)*(u*F[n-d]*C[n]//(a**(m+2)*C[m])) for n in range(d,m+d+1)]
    data=[[(n,w) for n,w in enumerate(row) if w] for row in A]
    candidates = solvecert(A,d,N,u)
    v = 2**(14*d)
    count = 0
    for t in range(d,N):
        x = next(candidates)
        assert len(x)==N+d and all(type(q)==int for q in x)
        assert x[:t]==[0]*t and x[t]>0 and x[N:]==[u]*d
        assert max(map(abs,x)) <= v*u and max(map(abs,x[N-D:N])) <= 2*u
        for m in range(t,N):
            assert 2*(sum(x[n]*w for n,w in data[m])-(N+d)*v*u)>u*u
            count += 1
    def L(h):
        return (1+Q(h,a))**(a+h+1)/r**(h*a+h*(h-1)//2)
    def R(h):
        return (1-Q(h,a))**(N+2)*r**(h*(N+1)+h*(h-1)//2)
    def S(h):
        return (1+Q(h,a))**(N+2)/r**(h*(N+1)-h*(h+1)//2)
    assert 2*L(D+2)<L(D+1)
    diag = 1-(N+3+Q(N+2,a-1))*(1-Q(1,a))**(N+2)
    off = sum(R(h) for h in range(1,d+1))+2*sum(S(h) for h in range(1,D+1))+2*v*L(D+1)
    net = diag-Q(1025,1024)*off
    assert net>Q(1,3) and count==(N-d)*(N-d+1)//2
    print('layer',d,'N',N,'starts',N-d,'rows',count,'tail floor/100',net*100//1)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    for d in range(1,9):
        check(d)
