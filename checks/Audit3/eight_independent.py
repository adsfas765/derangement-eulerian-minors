"""Low-layer check. Run with python -I -B -S.
Our independent candidates use a triangular inverse and exact d-by-d solves.
For comparison the manuscript proposal function alone is also replayed.
"""
from fractions import Fraction as F
from math import comb, gcd
from pathlib import Path
import runpy
import sys
from time import perf_counter

if not __debug__:
    raise RuntimeError("Run without -O")

HERE = Path(__file__).resolve().parent
U = 1 << 176
SCALE = 10**8


def decimal_floor(x):
    i = (x * SCALE) // 1
    return f"{i // SCALE}.{i % SCALE:08d}"


def sign(i):
    return -1 if i & 1 else 1


def make_Z(size):
    # A_n(1+z)[z^k] counts onto functions from n to n-k labels.
    # Inclusion-exclusion removes fixed points, then divide by 1+z.
    E = [[1]]
    Z = []
    for n in range(1, size + 2):
        prev = [0] + E[-1] + [0]
        E.append([(n-k) * (prev[k]+prev[k+1]) for k in range(n)] + [0])
        if n == 1:
            continue
        coeff = [sign(n-l) * comb(n, l) for l in range(n+1)]
        z = []
        for k in range(n):
            der = sum(E[l][k] * coeff[l] for l in range(k, n+1))
            z.append(der - (z[-1] if k else 0))
        assert z.pop() == 0 and z[-1] == 1 and min(z) > 0
        # Check the shifted recurrence after the inversion was completed.
        m = n-2
        if m >= 2:
            f, g = [0]+Z[-1]+[0], [0]+Z[-2]+[0, 0]
            assert all(v == (m+1-k)*(f[k]+f[k+1]) + (m+1)*(g[k]+g[k+1])
                       for k, v in enumerate(z))
        Z.append(z)
    assert Z[:4] == [[1], [2, 1], [9, 9, 1], [44, 66, 24, 1]]
    return Z


def inverse_unit(Z):
    # W Z = I. This step uses only integrality and the diagonal.
    W = []
    for i, row in enumerate(Z):
        w = [0]*(i+1)
        w[i] = 1
        for j in reversed(range(i)):
            w[j] = -sum(w[k] * Z[k][j] for k in range(j+1, i+1))
        W.append(w)
    return W


def solve_integer(H):
    # Bareiss elimination on the augmented system. Common denominator.
    n = len(H)
    prev = 1
    for k in range(n-1):
        j = next(i for i in range(k, n) if H[i][k])
        H[k], H[j] = H[j], H[k]
        pivot = H[k][k]
        for i in range(k+1, n):
            c = H[i][k]
            for j in range(k+1, n+1):
                x, rem = divmod(pivot*H[i][j] - c*H[k][j], prev)
                assert rem == 0
                H[i][j] = x
            H[i][k] = 0
        prev = pivot
    den = abs(H[-1][-2])
    assert den
    v = [0]*n
    g = den
    for i in reversed(range(n)):
        b = H[i][n]*den - sum(H[i][j]*v[j] for j in range(i+1, n))
        v[i], rem = divmod(b, H[i][i])
        assert rem == 0
        g = gcd(g, v[i])
    return den//g, [x//g for x in v]


def propose(d, N, c, W):
    # y_k = (-1)^(k+d) c_(k+d) x_(k+d), z = Z y.
    # Set z_m=0 below t-d and z_m=(-1)^m c_m a^(m+2) from m=t on.
    # The d unknown z entries are determined by the last d prescribed y.
    # t may exceed N-d. Final direct checks do not use W or z.
    a = d+1
    b = [0]*N
    for t in reversed(range(d, N)):
        fixed = sign(t) * c[t] * a**(t+2)
        for k in range(t, N):
            b[k] += W[k][t]*fixed
        H = []
        for k in range(N-d, N):
            H.append((W[k][t-d:t] + [0]*max(0, t-1-k))
                     + [sign(k+d)*c[k+d] - b[k]])
        assert all(len(row) == d+1 for row in H)
        den, z = solve_integer(H)
        q = [0]*t
        for k in range(t-d, N-d):
            num = den*b[k] + sum(v*w for v, w in zip(z, W[k][t-d:t]))
            # Round once, after solving the rational system exactly.
            div = den*c[k+d]
            q.append((sign(k+d)*U*num + div//2)//div)
        yield t, q + [U]*d


def tail(d, N, D, V, r):
    a = d+1
    degree = lambda n: n*(n+1)//2
    def off(m, n):
        return F(a+m-n, a)**(m+2)*r**(degree(n)-degree(m))
    L1, L2 = (off(d+h, d) for h in [D+1, D+2])
    assert 2*L2 < L1
    bound = sum(off(N, n) for n in range(N+1, N+d+1))
    bound += 2*sum(off(N, n) for n in range(N-D, N))
    bound += 2*V*L1
    b0 = 1 - F((N+3)*(a-1)**(N+2)+(N+2)*(a-1)**(N+1), a**(N+2))
    delta = b0 - F(1025,1024)*bound
    assert delta > F(1,3)
    print("  tail: delta floor", decimal_floor(delta), "L2/L1 floor", decimal_floor(L2/L1),
          "diagonal floor", decimal_floor(b0), flush=True)
    return delta


def matrix(d, N, Z, r):
    c = [65536]
    rn = F(1)
    for n in range(1, N+d):
        rn *= r
        x, rem = divmod(c[-1]*rn.numerator, rn.denominator)
        c.append(x + (rem != 0))
    assert c[-1]*1024 < 65536*1025*r**(n*(n+1)//2)
    A = [[] for _ in range(d)]
    for m in range(d, N):
        div = c[m]*(d+1)**(m+2)
        A.append([0]*d + [sign(m-n)*((v*c[n] << 176)//div)
                          for n, v in enumerate(Z[m], start=d)])
    return c, A


def verify(d, N, D, V, A, candidates, label):
    # Use a sparse representation only for literal zero coefficients.
    rows = [[(i, v) for i, v in enumerate(row) if v] for row in A]
    worst = t_min = None
    peak = last = count = 0
    starts = set()
    for t, q in candidates:
        assert type(t) is int and d <= t < N and t not in starts
        starts.add(t)
        assert len(q) == N+d and all(type(z) is int for z in q)
        assert not any(q[:t]) and q[t] > 0 and q[N:] == [U]*d
        if t_min is None or q[t] < t_min:
            t_min = q[t]
        peak = max(peak, max(map(abs, q)))
        last = max(last, max(map(abs, q[N-D:N])))
        assert peak <= U*V and last <= 2*U
        for m in range(t, N):
            val = sum(w*q[i] for i, w in rows[m]) - (N+d)*V*U
            assert val > U*U//2, (d, m, t)
            if worst is None or val < worst:
                worst, arg = val, (t, m)
            count += 1
    assert starts == set(range(d, N))
    assert count == (N-d)*(N-d+1)//2
    print(" ", label, "starts", len(starts), "rows", count, "worst(t,m)", arg,
          "min value floor", decimal_floor(F(worst, U*U)),
          "min q_t/u floor", decimal_floor(F(t_min, U)),
          "ceil max|x|", (peak+U-1)//U, "ceil max last|x|", (last+U-1)//U, flush=True)
    return len(starts), count


def main():
    layers = [int(s) for s in sys.argv[1:]] or list(range(1, 9))
    assert all(1 <= d <= 8 for d in layers)
    size = lambda d: (3*(d+1)+14)*(d+1)
    tic = perf_counter()
    Z = make_Z(size(max(layers)))
    print("onto, inclusion-exclusion, division and shifted recurrence OK, rows", len(Z),
          "seconds", int(perf_counter()-tic), flush=True)
    W = inverse_unit(Z)
    print("triangular inverse ready, seconds", int(perf_counter()-tic), flush=True)
    total_t = total_m = 0
    tails = []
    for d in layers:
        a, N, D, V = d+1, size(d), 7*(d+1), 1 << (14*d)
        r = F(2*a*a + 2*a + 1, 2*a*a)
        assert 1+F(1,a) < r < F(2*a+1,2*a-1)
        assert N-D >= d and F(65536+a,65536) < F(1025,1024)
        print("d", d, "N", N, "D", D, "V", V, flush=True)
        tails.append((tail(d, N, D, V, r), d))
        c, A = matrix(d, N, Z, r)
        s, k = verify(d, N, D, V, A, propose(d, N, c, W), "independent")
        # Replay only the primary manuscript's vector proposal. None of its
        # checks, its row construction or secondary audit files are used.
        original = runpy.run_path(str(HERE.parent / "Main" / "eight.py"))["solvecert"]
        assert (s, k) == verify(d, N, D, V, A, enumerate(original(A, d, N, U), d), "submitted")
        total_t += s
        total_m += k
        print("  elapsed", int(perf_counter()-tic), "seconds", flush=True)
    if layers == list(range(1, 9)):
        assert (total_t, total_m) == (1432, 174072)
        assert min(tails)[1] == 8 and (100*min(tails)[0])//1 == 60
    print("PASS per candidate family:", total_t, "starts", total_m, "row bounds")


if __name__ == "__main__":
    main()
