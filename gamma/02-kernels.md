**Gamma integrals with a phase** / 2 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](01-results.md) / [Next](03-phase.md)

## Part I. From weighted kernels to the derangement matrix

The layer is the kernel dimension $`d`$, corresponding in Part II to the integer $`p=d+1`$.

### 1. Nested weighted kernels

Write

```math
X_m(u)=\sum_{j=0}^m X(m,j)u^j,\qquad
       J=\mathrm{diag}((-1)^m)_{m\ge0}.
```

In this section $`D_m,G_m`$ are scaling weights. By (0.3), $`X(m,j)\le(j+1)^{m+2}`$. For fixed $`d\ge1`$, writing $`p=d+1`$, we also have

```math
0\le p^{m+2}-X(m,d)\le(m+3)d^{m+2}+(m+2)d^{m+1}
                         \qquad(m\ge d). \qquad\text{(1)}
```

Fix $`d\ge1`$ and write

```math
p=d+1,\qquad \gamma=\frac{2p+1}{2p-1},\qquad
    D_m=\gamma^{m(m+1)/2},\qquad G_m=p^{m+2}D_m .
```

Let $`\mathcal K_d`$ be the space of real row vectors $`c`$ satisfying

```math
\sum_m G_m|c_m|\lt \infty,\qquad
                \sum_m c_m X(m,j)=0\quad(j\ge0). \qquad\text{(2)}
```

The series in the entire identity $`\sum c_mX_m(u)=0`$ then converges absolutely and uniformly on compact sets. Since $`\gamma`$ decreases strictly with $`d`$, the ratio of the weight in layer $`d+1`$, namely $`G_m`$, to the corresponding weight in layer $`d`$, namely $`G_m`$, is $`\exp(-c_d m^2+O_d(m))`$ with $`c_d\gt 0`$. Thus $`\mathcal K_d\subset\mathcal K_{d+1}`$.

**Lemma 1.** We have $`\dim\mathcal K_d=d`$. There is a real matrix $`U`$ with rows numbered from 1 and columns from 0, such that for $`U_d=U[1..d,:]`$ the rows of $`U_dJ`$ form a basis of $`\mathcal K_d`$ and

```math
g_d(I)=\det U_d[:,I],\qquad
          g_d[k]=g_d([k,k+d-1])\gt 0\quad(k\text{ sufficiently large}). \qquad\text{(3)}
```

List $`I`$ in the prescribed order, increasing unless otherwise stated. The empty determinant is 1.

**Proof.** For $`m\ge0,\space n\ge d`$ put

```math
A_{mn}=\frac{D_n}{G_m}X(m,n-d).
```

For $`m\ge d`$ we have $`\sum_{n\ge d}|A_{mn}-{\mathbf{1}}_{n=m}|\le C_d\omega_d^m`$ with $`0\lt \omega_d\lt 1`$. On the diagonal divide (1) by $`p^{m+2}`$. For positive offsets $`1\le h\le d`$ and negative offsets $`1\le h\le m-d`$ use, respectively,

```math
\begin{aligned}
 A_{m,m+h}&\le(1-h/p)^{m+2}\gamma^{h(m+1)+h(h-1)/2},\\
 A_{m,m-h}&\le(1+h/p)^{m+2}\gamma^{-mh+h(h-1)/2}.
 \end{aligned}
```

Larger positive offsets give zero. By $`1+1/p\lt \gamma\lt p/(p-1)`$ and Bernoulli's inequality, each fixed $`h`$ gives geometric decay. In detail, $`(1-h/p)\gamma^h\le[(1-1/p)\gamma]^h\lt 1`$ and $`(1+h/p)\gamma^{-h}\le[(1+1/p)\gamma^{-1}]^h\lt 1`$. For sufficiently large $`h`$, use $`\log(1+h/p)\le h\log\gamma/4`$ and $`h\le m`$ to bound the second expression by $`\gamma^{-hm/4}`$, which is summable.

Take $`k`$ sufficiently large and put $`M=k+d`$. The difference of $`A_{\ge M}=A[M..\infty\mid M..\infty]`$ from the identity has maximum absolute row sum less than $`1/3`$. Right multiplication by this tail matrix is invertible on absolutely summable row vectors, with inverse given by a geometric series whose difference from the identity has norm less than $`1/2`$. In particular, each diagonal entry of the inverse is strictly positive.

Prescribe $`c_k,\ldots,c_{M-1}`$ arbitrarily and use the equations of (2) with $`j\ge k`$ first. One need only solve the tail row equation above for $`(G_m c_m)_{m\ge M}`$, whose right side comes from the $`d`$ prescribed coordinates and has finite support. Solve for the remaining coordinates in order $`j=k-1,\ldots,0`$ by back substitution, since $`X(j,j)=1`$. This proves the dimension assertion and the independence of any sufficiently late block of $`d`$ consecutive columns.

Choose the bases successively by nesting. To check orientation prescribe $`c_k=1`$ and $`c_{k+1}=\cdots=c_{M-1}=0`$. In row $`k`$ the only nonzero entry for $`j\ge k`$ is a single 1, so the right side of the tail equation has just its first entry $`-D_M`$ nonzero. Thus $`c_M\lt 0`$. In $`U_d`$ express column $`M`$ in terms of the columns in $`[k,M-1]`$. Evaluation against this row relation gives $`(-1)^d c_M`$ as the coefficient of the first column. Moving the remaining $`d-1`$ columns one place left contributes the sign $`(-1)^{d-1}`$. Hence

```math
\frac{g_d[k+1]}{g_d[k]}=-c_M\gt 0.
```

Each new row can therefore be assigned a sign once and for all so that (3) holds. $`\square`$

### 2. Signs forced by the first failure

**Initial-row lemma.** On an interval of columns, suppose the minors of a matrix using the first $`r`$ rows and any $`r`$ consecutive columns are positive ($`1\le r\le d`$). Then the minors using the first $`r`$ rows and any $`r`$ increasing columns are positive. It suffices to prove this on a finite interval. Divide each column by its first entry. Starting with the second row take all adjacent column differences, later minus earlier. The consecutive initial-row minors of the new matrix are those of one higher order in the normalized matrix, as seen by subtracting columns from right to left and expanding along the first row. For arbitrary selected columns subtract from right to left as well. Each resulting difference is a sum of adjacent differences over the interval between consecutive selected columns. These intervals are nonempty, disjoint and ordered. Multilinearity in the columns and induction on the number of rows give the claim.

If some $`g_d[j]\le0`$, choose the least such $`d`$ and in that layer the greatest failing index $`j`$, which exists by (3). Define

```math
b_m=\det U_d[:,\thinspace j+1,\ldots,j+d-1,m]\qquad(m\ge0),
```

where $`m`$ always comes **last**, without reordering. The following is all the sign information needed in advance.

* For $`r\lt d`$ all $`g_r(I)`$ are strictly positive on increasing columns by the initial-row lemma.
* We have $`g_d[k]\gt 0`$ for $`k\gt j`$. Applying the same lemma on $`[j+1,\infty)`$ gives $`b_m\gt 0`$ for $`m\ge j+d`$. This does not use positivity of $`g_d[j]`$.
* The entries $`b_{j+1},\ldots,b_{j+d-1}`$ vanish, and $`b_j=(-1)^{d-1}g_d[j]`$ may be zero. **No sign assumption is made on $`b_i,\space i\lt j`$.**

Set $`K=j+1,\space N=p+K`$ and $`a_m=b_m`$ for $`m\ge j+d=N-2`$. Expanding along the last column gives $`((-1)^m b_m)_m\in\mathcal K_d`$, so

```math
\begin{aligned}
   R(u)&=\sum_{m\ge N-2}(-1)^m a_m X_m(u)
              =-\sum_{m=0}^j(-1)^m b_m X_m(u),\\
   C(v)&=\tfrac12(-1)^{p+1}v^2R(-v)=\sum_{k=1}^K c_kv^{k+1},\qquad
       c_K=\tfrac12(-1)^p b_j=\tfrac12 g_d[j]. \qquad\text{(4)}
 \end{aligned}
```

Here we used monicity of $`X_j`$. The kernel decay follows from (2), in particular
$`\log a_m\le-\tfrac12(\log\gamma)m^2+O_{d,j}(m)`$.

The sign theorem of Part II applies with $`p=d+1\ge2`$ and $`K=j+1`$. Its first assertion gives $`c_K\gt 0`$, a contradiction. For $`p=2,3`$ this step uses the explicit weights of Appendix E, and for $`p\ge4`$ a single estimate for a Gamma integral with a phase.

Thus every $`g_d[j]\gt 0`$. Applying the initial-row lemma once more, **all** $`g_d(I)`$ are strictly positive on increasing columns.

### 3. Approximating the derangement matrix by positive initial-row minors

No unproved sign of a minor of $`X`$ is assumed in what follows. Construct unit lower triangular band matrices $`M_d`$ with each column $`k`$ supported on $`[k,k+d]`$ and with $`U_d J M_d=0`$. Set $`M_0=I`$. Given $`M_{d-1}`$, put

```math
w_k=\frac{g_d[k]}{g_{d-1}[k+1]}\gt 0 .
```

In $`U_d[:,k..k+d-1]`$ replace the first column by the combination with coefficients $`(-1)^k J M_{d-1}[:,k]`$ on the indicated block. Its first coefficient is 1, so the determinant is unchanged, and its top $`d-1`$ entries become zero. Expansion along this column gives

```math
(U_d J M_{d-1})_{d,k}=(-1)^{d-1+k}w_k .
```

Thus we may take

```math
M_d=M_{d-1}B_d,\qquad (B_d)_{k,k}=1,\quad
            (B_d)_{k+1,k}=w_k/w_{k+1}, \qquad\text{(5)}
```

All other entries of $`B_d`$ vanish. Nonnegative lower bidiagonal matrices are totally nonnegative, since only the order-preserving matching can contribute to a minor. Finite Cauchy-Binet on every leading square block therefore gives total nonnegativity of $`M_d`$.

Fix $`j\ge0`$ and again form the quantities in (4) for $`d,j`$, namely $`b_m,a_m,R,C`$. We now have $`b_j\ne0,\space c_K\gt 0`$. From $`b_{j+1}=\cdots=b_{j+d-1}=0`$, the bandwidth of $`M_d`$ and $`U_d J M_d=0`$, we obtain the **finite row identity**

```math
(M_d^{-1})_{j,i}=(-1)^{j+i} b_i/b_j \qquad (0\le i\le j).
 \qquad\text{(6)}
```

Indeed, on multiplying the indicated row by column $`k\lt j`$, any support beyond $`j`$ extends only through $`k+d\le j+d-1`$. Completing the tail leaves the inner product unchanged, so the product vanishes. For column $`j`$ the product is 1. No operator norm for the infinite inverse is needed.

The second assertion of the theorem in Part II also gives, for each fixed $`K=j+1`$ and each fixed $`0\lt R_0\lt K`$,

```math
\frac{1}{c_K}\sum_{m\ge j+d}a_m R_0^{m+2}\longrightarrow0
                                                     \quad(d\to\infty).
```

For $`k\lt j`$ take $`R_0=k+1`$. From (6), (2) and (0.3) we get

```math
\left|(M_d^{-1}X)_{j,k}\right|
    =\left|\sum_{m\ge j+d}(-1)^{m+j}a_m X(m,k)/b_j\right|
    \le \frac{\sum_{m\ge j+d}a_m(k+1)^{m+2}}{2c_K}
      \longrightarrow0 . \qquad\text{(7)}
```

The diagonal is always 1 and entries above it are zero. For $`j=0`$ only the diagonal remains. Thus on each fixed leading square block $`M_d^{-1}X\to I`$. Inverting only on this finite block gives $`M_d\to X`$. Total nonnegativity is preserved under entrywise limits, so all finite minors of $`X`$ are nonnegative.

### 4. Which minors are strictly positive?

A finite positive contribution in (5) gives strict positivity. Let $`I=(i_1\lt \cdots\lt i_h),\space J'=(j_1\lt \cdots\lt j_h)`$. If some $`i_a\lt j_a`$, the first $`a`$ selected rows can be nonzero in at most $`a-1`$ selected columns, forcing a zero determinant. If $`i_a\ge j_a`$ componentwise, take $`H=\sum_a(i_a-j_a)`$. In the Cauchy-Binet expansion of $`M_H`$ proceed from the rightmost factor to the left. Move the largest index $`j_h`$ one row down in each layer until it reaches $`i_h`$, holding the other positions fixed. Then do the same for $`a=h-1,\ldots,1`$ in turn. The positions in each layer are distinct, and the bidiagonal minors used are strictly positive. For $`H=0`$ use the identity. Thus $`\det M_H[I,J']\gt 0`$. With each additional factor on the right, the principal minor preserving $`J'`$ is 1 and other contributions are nonnegative, so the minor cannot decrease. By the convergence in (7),

```math
\boxed{\quad \det X[I,J']\gt 0\quad\Longleftrightarrow\quad
                                 i_a\ge j_a\quad(1\le a\le h).\quad}
```

Thus $`X`$ is the entrywise limit of path matrices of these finite-layer networks with positive weights.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](01-results.md) / [Next](03-phase.md)
