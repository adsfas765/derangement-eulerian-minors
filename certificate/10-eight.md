**The eight-layer certificate route** / 10 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](09-poles.md)

## Appendix F. Direct integer certificates for the first eight layers

This appendix treats layers $`1\le d\le8`$. **The generator proposes integer vectors. Each finite row inequality is checked by direct substitution.** The estimates in Section 3 cover all remaining rows.

### 1. The assertion needed

Let $`a=d+1,\space r=1+1/a+1/(2a^2)`$, so $`1+1/a\lt r\lt \gamma=(2a+1)/(2a-1)`$. Take

```math
c_0=2^{16},\qquad c_n=\lceil r^n c_{n-1}\rceil .
```

Write $`l_n=r^{n(n+1)/2}`$. Divide each rounding increment by the corresponding $`l_n`$ and sum to obtain

```math
2^{16}\le c_n/l_n \lt  2^{16}+\sum_{i\ge1}r^{-i}
                    \lt  2^{16}+a \lt  2^{16}\cdot1025/1024 .
```

Write $`Z(m,k)=[z^k]X_m(1+z)`$, with entries outside the range set to zero. Substituting $`1+z`$ into (0.2) and comparing coefficients gives

```math
Z(0,0)=1,\qquad (Z(1,0),Z(1,1))=(2,1),
```

```math
Z(m,k)=(m+1-k)(Z(m-1,k)+Z(m-1,k-1))+
      (m+1)(Z(m-2,k)+Z(m-2,k-1)),\qquad m\ge2.
```

Put

```math
B_{mn}=(-1)^{m-n}\frac{c_n}{a^{m+2}c_m}Z(m,n-d),\qquad m,n\ge d .
```

We will prove that for each $`t\ge d`$ there exists a bounded real sequence $`x_n`$ satisfying

```math
x_t\gt 0,\qquad \sum_{n=t}^{m+d} B_{mn}x_n\gt 0\quad(m\ge t). \qquad\text{(1)}
```

This suffices for Section 2 of Part I. Indeed, suppose $`d`$ is the first layer where positivity fails and $`j`$ is its rightmost failing start. Set $`t=j+d`$. In (4) of Part I extract $`[z^{j+h}]`$ column by column at $`u=1+z`$ to obtain

```math
g_d[j]Z(j,j+h)=\sum_{m\ge t}(-1)^{m-t}a_m Z(m,j+h),\qquad a_m\gt 0 .
```

Multiply by $`(-1)^h c_{t+h}x_{t+h}`$ and sum over $`h\ge0`$ to obtain

```math
g_d[j]c_t x_t
       =\sum_{m\ge t}a_m c_m a^{m+2}\sum_{n=t}^{m+d}B_{mn}x_n\gt 0.
```

Interchange is justified by $`c_{m+d}=O(l_{m+d})`$, $`r\lt \gamma`$ and $`\sum_k Z(m,k)\le2^m(m+2)!`$. This contradicts $`g_d[j]\le0`$. Sections 2 and 3 make no assumption on the sign of any $`g_d[j]`$.

### 2. Direct substitution in each finite row

Take $`N=3a^2+14a,\space D=7a,\space u=2^{176},\space V=2^{14d}`$, so $`N-D\ge d`$. For $`d\le m\lt N,\space d\le n\le m+d`$ define signed integers

```math
A_{mn}=(-1)^{m-n}
           \left\lfloor\frac{u\thinspace Z(m,n-d)c_n}{a^{m+2}c_m}\right\rfloor .
```

Thus $`|u B_{mn}-A_{mn}|\lt 1`$. For each starting index $`d\le t\lt N`$ the program [eight.py](../checks/Main/eight.py) produces an integer vector $`q=(q_n)_{0\le n\lt N+d}`$ and, independently of the rule that produced it, checks

```math
\begin{gathered}
   q_n=0\space (n\lt t),\quad q_t\gt 0,\quad q_n=u\space (N\le n\lt N+d),\\
   |q_n|\le Vu,\qquad |q_n|\le2u\quad(N-D\le n\lt N),\\
   \sum_{n=d}^{m+d} A_{mn} q_n - (N+d)Vu\gt u^2/2
                 \quad(t\le m\lt N). \qquad\text{(2)}
 \end{gathered}
```

Take $`x_n=q_n/u`$ and extend the sequence by ones indefinitely. The subtraction in the last line covers all rounding errors. Dividing by $`u^2`$ gives a left side in (1) strictly greater than $`1/2`$. If $`t\ge N`$, set $`x_n=1`$ for $`n\ge t`$ and zero elsewhere. No finite check is needed in that case. In both cases all included indices $`n\ge N`$ have weight 1.

In the program **solvecert** proposes vectors by fixed-point backward elimination. The function **check** first computes each row independently from the shifted derangement recurrence, evaluating $`c_n`$ and $`A_{mn}`$ by integer division directly from their definitions and storing all nonzero pairs $`(n,A_{mn})`$. Two loops then cover every $`t`$ and $`m`$, checking the type, length and bounds of the vectors and asserting (2) term by term. In each layer the number of row checks must equal $`(N-d)(N-d+1)/2`$. Whatever approximations the elimination chooses, the argument uses only the results of the assertions.

### 3. A single comparison for the infinite tail

Let $`m\ge\max(t,N)`$. The diagonal term has weight 1. By (0.3) of Part 0 the diagonal satisfies

```math
B_{mm}\ge b_0:=1-\left(N+3+\frac{N+2}{a-1}\right)(1-1/a)^{N+2}.
```

since $`(1+n a/(a-1))(1-1/a)^n`$ decreases for $`n\ge N+2\ge a`$. For off-diagonal terms the upper bound in (0.3) and the scaling estimates give

```math
\begin{aligned}
 |B_{m,m+h}|&\le \tfrac{1025}{1024}
         (1-h/a)^{m+2}r^{h(m+1)+h(h-1)/2}\qquad(1\le h\le d),\\
 |B_{m,m-h}|&\le \tfrac{1025}{1024}
         (1+h/a)^{m+2}r^{-h(m+1)+h(h+1)/2}
                       \qquad(h\ge1,\space m-h\ge d).
 \end{aligned}
```

For fixed $`h`$ both bounds decrease with $`m`$ by $`(1-1/a)r\lt 1\lt (1+1/a)^{-1}r`$ and Bernoulli's inequality. For the upper side $`1\le h\le d`$ and the lower side $`1\le h\le D`$ put $`m=N`$ and remove the factor $`1025/1024`$. Denote the resulting expressions by $`R(h),S(h)`$, respectively. On the upper side $`x_{m+h}=1`$. On the lower side for $`h\le D`$ we have $`|x_{m-h}|\le2`$. Omitting columns below $`t`$ can only decrease the absolute upper bound.

On the lower side for $`h\gt D`$ take $`m=d+h`$ and remove $`1025/1024`$ to obtain

```math
L(h)=(1+h/a)^{a+h+1}r^{-ha-h(h-1)/2}.
```

The second derivative of its logarithm satisfies $`1/(a+h)-1/(a+h)^2-\log r\lt 0`$ for $`h\ge D`$ since $`\log r\gt \log(1+1/a)\ge1/(a+1)`$. In each layer verify by exact rational arithmetic that

```math
2L(D+2)\lt L(D+1),
```

Thus the sum over all $`h\gt D`$ is at most $`2L(D+1)`$. Here $`|x_{m-h}|\le V`$. Again verify by exact rational arithmetic that

```math
\Delta=b_0-
       \frac{1025}{1024}\left(
        \sum_{h=1}^d R(h)+2\sum_{h=1}^D S(h)+2V L(D+1)\right)\gt 1/3 .
```

Consequently the left side of (1) is at least $`\Delta\gt 1/3`$ throughout the tail. This covers every $`t\ge N`$ without solving any finite system of rows. $`\square`$

### 4. Scope of the checks

Run **python -I -B -S checks/Main/eight.py**. The eight layers have a total of 1432 finite starting indices and 174072 row inequalities. The smallest tail margin occurs at $`d=8`$ and is $`.60`$ when truncated to two decimal places. As an optional check, [audit_eight.py](../checks/B/audit_eight.py) reconstructs derangement numbers from Eulerian numbers, shifts the polynomials and directly checks the products of the unrounded $`B_{mn}`$ with the same candidate vectors. Leave assertions enabled for both checks.

The finite row counts in the table are totals over all starting indices. The last column gives $`\Delta`$ from Section 3 truncated to eight decimal places. Both can be determined before constructing the candidate vectors.

| Layer $`d`$ | Cutoff $`N`$ | Starts | Finite rows | Lower bound on $`\Delta`$ |
|---:|---:|---:|---:|---:|
|1|40|39|780|.81640998|
|2|69|67|2278|.78378912|
|3|104|101|5151|.74819349|
|4|145|141|10011|.71388068|
|5|192|187|17578|.68261656|
|6|245|239|28680|.65483938|
|7|304|297|44253|.63039093|
|8|369|361|65341|.60890676|

**Optional cross-checks.** The [unrounded row check](../checks/Audit3/unrounded.py) uses Horner's method on the original $`X_m`$ to compute $`X_m(1+z)`$ and compares all 369 rows with those obtained from surjection counts and inclusion-exclusion on fixed points. It then takes every integer vector from the original generator and clears the denominators in (1) of Section 1 directly. All finite left sides are strictly greater than $`.99999999`$. This bound uses exact comparisons, independent of the displayed decimal margins.

An [independent construction](../checks/Audit3/eight_border.py) produces another set of candidate vectors by adjoining one bordering row and column at a time. Rounding in this construction affects only the proposals. Both sets of vectors are checked term by term against (2) of Section 2. The Audit3 directory records the results. This separates vector generation from verification.

These certificates are used only for the first eight layers of this version. The phased Gamma argument uses explicit scalar weights in its first two layers and a single integral inequality for all remaining layers.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](09-poles.md)
