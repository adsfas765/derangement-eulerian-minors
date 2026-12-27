"""Check the actual eight.py vectors against the unrounded B by integers.
The source file is executed unchanged, with an observation wrapper around the
proposal function in an isolated copy of the function namespace.
"""
from pathlib import Path
from types import FunctionType
import runpy
import hashlib

if not __debug__:
    raise RuntimeError("Run without -O")


def translate(x):
    # Horner evaluation at 1+z. Positive integer additions only.
    v = [x[-1]]
    for a in reversed(x[:-1]):
        v = [v[0]+a] + [b+c for b,c in zip(v,v[1:])] + [v[-1]]
    return v


def shifted(n):
    X = [[1],[1,1]]
    for m in range(2,n):
        f,g=[0]+X[-1]+[0],[0]+X[-2]+[0]
        X.append([(k+1)*f[k+1]+(m+1-k)*f[k]+(m+1)*g[k] for k in range(m+1)])
    return [translate(row) for row in X]


def weights(d,N):
    a = d+1
    x,y=2*a*a+2*a+1,2*a*a
    c=[1<<16]
    for i in range(1,N+d):
        c.append(1+(x**i*c[-1]-1)//(y**i))
    return c


def execute(Z,check,d):
    a = d+1
    N, U, V = 3*a*a+14*a, 2**176, 2**(14*d)
    c = weights(d,N)
    dens = [c[m]*a**(m+2) for m in range(N)]
    W = [[0]*d + [(-z if (m+n)&1 else z)*c[n] for n,z in enumerate(Z[m],d)]
         for m in range(N)]
    submit = check.__globals__['solvecert']
    starts, bounds, necessary = [], [], []
    closest = None
    def observe(A,dd,NN,uu):
        nonlocal closest
        assert (dd,NN,uu)==(d,N,U)
        assert len(A)==N
        for m in range(d,N):
            assert len(A[m])==m+d+1
            for w,q in zip(W[m],A[m]):
                assert w*q>=0 and abs(q)*dens[m]<=abs(w)*U<(abs(q)+1)*dens[m]
        for t,vec in enumerate(submit(A,d,N,U),d):
            starts.append(t)
            assert len(vec)==N+d and all(type(x)==int for x in vec)
            assert not any(vec[:t]) and vec[t]>0 and vec[N:]==[U]*d
            assert max(map(abs,vec)) <= U*V and max(map(abs,vec[N-7*a:N]))<=2*U
            # Extra consistency test, derived in Review section 6.4.
            K = t-d+1
            lhs, rhs = 3*vec[t]*K**(t+2), U*a**(t+2)
            assert lhs > rhs
            necessary.append(10**8*lhs//rhs)
            for m in range(t,N):
                num=sum(v*w for v,w in zip(vec[t:m+d+1],W[m][t:]))
                denom=U*dens[m]
                # The raw value is num/denom, without integer rounding in B.
                assert num*100000000 > 99999999*denom
                if closest is None or num*closest[1] < closest[0]*denom:
                    closest=(num,denom,t,m)
                bounds.append(m)
            yield vec
    scope=dict(check.__globals__,solvecert=observe)
    tapped=FunctionType(check.__code__,scope)
    tapped(d)
    assert starts==list(range(d,N)) and len(bounds)==(N-d)*(N-d+1)//2
    print("  unrounded",d,"rows",len(bounds),"min(t,m)",closest[2:],
          "min times 10^8 floored",(10**8*closest[0])//closest[1],
          "minimum 3x_t(K/p)^(p+K) times 10^8 floored",min(necessary),flush=True)
    return len(starts),len(bounds)


if __name__=="__main__":
    root=Path(__file__).resolve().parent
    src=root.parent/"Main"/"eight.py"
    print("submitted file sha256",hashlib.sha256(src.read_bytes()).hexdigest(),flush=True)
    Z=shifted(369)
    assert runpy.run_path(str(root/"eight_independent.py"))["make_Z"](369)==Z
    print("Horner-translated rows agree with onto inversion:",len(Z),flush=True)
    check=runpy.run_path(str(src))["check"]
    totals=tuple(map(sum,zip(*(execute(Z,check,d) for d in range(1,9)))))
    assert totals==(1432,174072)
    print("PASS unrounded exact lower bound > .99999999",totals)
