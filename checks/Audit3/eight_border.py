"""Quick independent bordering proposal, with exact audits from eight_independent.
No imported manuscript checking code. Only the submitted generator is replayed
in a separate second pass, on newly generated data.
"""
from pathlib import Path
import runpy
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run without -O")

HERE = Path(__file__).resolve().parent
tools = runpy.run_path(str(HERE / 'eight_independent.py'))
U = tools['U']
P = 280
R = 1 << P


def border(d, N, c, Z):
    # For a suffix with outside coordinates x_k fixed, record the affine
    # solution x_j = z_j + sum_k L[j,k] x_k. Enlarge it one row at a time.
    # All rounding here affects proposals only. The verifier uses exact ints.
    L, z = [[] for i in range(N)], [0]*N
    for t in reversed(range(d,N)):
        div = (d+1)**(t+2) * c[t]
        row = [0]*d + [(-1 if (t^j)&1 else 1)*((v*c[j]*R + div//2)//div)
                       for j,v in enumerate(Z[t],d)]
        right = range(t+1, min(t+d+1,N))
        denom = row[t]*R + sum(row[j]*L[j][t] for j in right)
        assert denom != 0
        y = (R-sum(row[N:]))*R - sum(row[j]*z[j] for j in right)
        z[t] = y*R//denom
        L[t] = [0]*d + [(-row[k]*R-sum(row[j]*L[j][k] for j in right))*R//denom
                        for k in range(d,t)]
        for j in range(t+1,N):
            line = L[j]
            v = line.pop()
            if v:
                z[j] += (v*z[t]) >> P
                for k in range(d,t):
                    line[k] += (v*L[t][k]) >> P
        yield t, [0]*t + [(x*U+R//2)>>P for x in z[t:]] + [U]*d


def main():
    Z = tools["make_Z"](369)
    print("reconstructed",len(Z),"rows of Z via onto counts and inclusion-exclusion",flush=True)
    counts, margins = [], []
    for d in range(1,9):
        a = d+1
        N, D, V = 3*a**2+14*a, 7*a, 1<<(14*d)
        r = 1+F(1,a)+F(1,2*a*a)
        assert 1+F(1,a)<r<F(2*a+1,2*a-1) and N-D>=d
        assert F(65536+a,65536)<F(1025,1024)
        print("d",d,"N",N,flush=True)
        margins.append((tools["tail"](d,N,D,V,r), d))
        c,A = tools["matrix"](d,N,Z,r)
        counts.append(tools["verify"](d,N,D,V,A,border(d,N,c,Z),"border"))
        proposal = runpy.run_path(str(HERE.parent / 'Main' / 'eight.py'))['solvecert']
        assert counts[-1] == tools["verify"](d,N,D,V,A,enumerate(proposal(A,d,N,U),d),"submitted")
    assert min(margins)[1] == 8 and (100*min(margins)[0])//1 == 60
    totals = tuple(map(sum,zip(*counts)))
    assert totals == (1432,174072)
    print("PASS each candidate family: starts, row bounds",totals)


if __name__ == "__main__":
    main()
