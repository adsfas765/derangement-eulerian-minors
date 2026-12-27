**Gamma integrals with a phase** / 1 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Next](02-kernels.md)

# Total nonnegativity of the derangement matrix and higher differences of Eulerian minors

**A candidate proof using Gamma integrals with a phase**

Choose equally long, strictly increasing lists of rows and columns of the Eulerian triangle. Keep the columns fixed and shift the selected rows together. We claim that the resulting determinant has nonnegative forward differences of every order, and give the equality cases. The first difference for consecutive rows and columns gives Brenti's Conjecture 2.13. Order zero includes Conjecture 2.12.

The key assertion is total nonnegativity of the matrix counting derangements by excedances. Part I converts the rightmost failure into a leading coefficient problem involving an entire function. Part II treats the exact phase, retains the half-residue on the negative real axis and uses integral estimates to exclude a zero or negative leading coefficient. Appendices A through D supply the geometry and error bounds. Appendix E treats the first two layers with two explicit weights. The inequalities have proofs by hand. All terminating decimals denote rational numbers. Computational checks of scalar substitutions are supplementary.

**Anonymous AI-assisted candidate.** This manuscript may contain a fatal error. It has no external peer review or end-to-end formal verification. The two versions share important arguments.

**Attribution.** Brenti stated Conjectures 2.12 and 2.13. The conditional transfer from derangement minors to all orders of common forward differences already appears in [g4nesh, math-commons, monotone.md, revision 5cc9716](https://github.com/g4nesh/math-commons/blob/5cc97167835a34f42b0a334daf8497234b095ec1/research/brenti-eulerian/monotone.md). The question here is whether the required sign condition holds in every order. No priority claim is made. See the repository's reading list for context.

## Part 0. Statement, factorization and consequences

Let $`E(m,j)`$ count permutations of $`m+1`$ letters with $`j`$ descents, with zero entries outside the triangle. Rows and columns start at 0 and $`E(0,0)=1`$. Let $`I=(i_1\lt \cdots\lt i_h)`$ and $`J'=(j_1\lt \cdots\lt j_h)`$ be lists of nonnegative indices, with $`h\ge1`$. For a common shift of the selected rows write

```math
f(z)=\det E[I+z,J'],\qquad (\Delta f)(z)=f(z+1)-f(z),\qquad z=0,1,\ldots .
```

**Main theorem.** For every integer $`q\ge0`$ we have $`\Delta^q f(0)\ge0`$. Put $`q_0=\max(0,\max_a(j_a-i_a))`$. When $`J'\ne(0)`$,

```math
\Delta^q f(0)\gt 0\quad\Longleftrightarrow\quad q\ge q_0.
```

When $`J'=(0)`$ we have $`f\equiv1`$. The theorem includes order $`q=0`$. Taking $`q=1`$, $`I=(i,\ldots,i+k-1)`$ and $`J'=(j,\ldots,j+k-1)`$ gives 2.13. Except for $`k=1,j=0`$, the difference is strictly positive if $`i+1\ge j`$ and zero otherwise.

### 0.1. Derangement polynomials

Write $`A_0=1,\space A_n(v)=\sum_j E(n-1,j)v^j`$ ($`n\ge1`$). Then $`A_n`$ also counts permutations by the number of excedances $`\#\lbrace i:\pi(i)\gt i\rbrace`$. Add the new largest letter $`n+1`$ as a fixed point or insert it into an arrow of the permutation. Given $`k`$ excedances, $`k+1`$ choices preserve the count $`k`$ and the remaining $`n-k`$ choices raise it to $`k+1`$. Deleting the new letter recovers the input uniquely. This gives the Eulerian recurrence and initial value.

Let $`\mathcal D_n(v)`$ count fixed-point-free permutations by excedances, with $`\mathcal D_0=1,\mathcal D_1=0`$. Once the set of moved points is chosen, renumbering in increasing order preserves excedances. Thus

```math
A_n(v)=\sum_{l=0}^n\binom nl\mathcal D_l(v),\qquad
 X_m(v)=\mathcal D_{m+2}(v)/v,\quad X(m,j)=[v^j]X_m(v).
```

For $`n\ge2`$, every derangement has at least one excedance and one position with a smaller image. Inversion replaces the excedance count by $`n`$ minus that count. The permutation with $`n-1`$ excedances is unique, since the images are forced in order from the penultimate position backwards. Thus $`X_m`$ is monic and palindromic of degree $`m`$ with nonnegative coefficients, and $`X_m(1)\le(m+2)!`$.

The Eulerian recurrence gives the following identities for $`|v|\lt 1`$,

```math
A_n(v)=(1-v)^{n+1}\sum_{l\ge0}(l+1)^n v^l,\qquad
 \sum_{n\ge0}\mathcal D_n(v)z^n/n!=
             \frac{(1-v)e^{-vz}}{1-v e^{(1-v)z}} . \qquad\text{(0.1)}
```

For the first identity, start at $`n=0`$ and apply $`d/dv`$ to $`v`$ times the previous series. For the second, sum over $`n`$ and multiply by $`e^{-z}`$. One may read the identity coefficientwise in $`z`$. The Taylor coefficients on the right at $`z=0`$ are rational functions of $`v`$ whose denominators can vanish only at $`v=1`$. On $`|v|\lt 1`$ they agree with the given polynomials, so the second identity holds for every $`v\lt 0`$ near $`z=0`$. Calling the right side $`T`$, we obtain $`(1-vz)T_z=vzT+v(1-v)T_v`$ by differentiation. Hence $`X_0=1,\space X_1=1+v`$ and, for $`m\ge2`$,

```math
X_m=(1+mv)X_{m-1}+(m+1)vX_{m-2}+v(1-v)X'_{m-1}. \qquad\text{(0.2)}
```

We will also use $`Z(m,k)=[z^k]X_m(1+z)`$. If $`0\le j\le m`$ and $`a=j+1,\space n=m+2`$, then

```math
a^n-(n+1)(a-1)^n-n(a-1)^{n-1}
 \space \le\space X(m,j)=X(m,m-j)\space \le\space Z(m,m-j)\space \le\space a^n . \qquad\text{(0.3)}
```

Indeed, $`X(m,m-j)=[v^{n-a}]\mathcal D_n`$. The same coefficient in $`A_n`$ is $`[v^{a-1}]A_n`$. Removing permutations with a fixed point subtracts at most $`n[v^{n-a}]A_{n-1}=n[v^{a-2}]A_{n-1}\le n(a-1)^{n-1}`$. By (0.1), $`a^n=[v^{a-1}]\big(A_n/(1-v)^{n+1}\big)`$. Terms of degree less than $`a-1`$ contribute at most $`(n+1)(a-1)^n`$, since the ratio of successive binomial weights is at most $`n+1`$. For $`a=1`$ we read negative-degree coefficients as zero. Translation adds only nonnegative terms. Also,

```math
Z(m,m-j)\le[z^{n-a}]\mathcal D_n(1+z)
 \le[z^{n-a}]A_n(1+z)=a!\thinspace S(n,a)\le a^n.
```

The first step uses $`\mathcal D_n(1+z)=(1+z)X_m(1+z)`$. The last equality follows by substituting $`1+z`$ in the Eulerian recurrence to obtain the recurrence for surjection counts $`L(n,a)=a(L(n-1,a-1)+L(n-1,a))`$ with $`L(0,0)=1`$. Here $`S(n,a)`$ is a Stirling number of the second kind.

### 0.2. From derangement minors to 2.13

Our task below is to prove the following theorem.

> **Theorem X.** Every finite square minor of $`X`$ is nonnegative. With increasing indices it is strictly positive exactly when each row index is at least the corresponding column index.

Assume Theorem X for now. Set $`P(n,l)=\binom nl,\space T(l,j)=[v^j]\mathcal D_l(v)`$, so $`E(m,j)=(PT)(m+1,j)`$. In $`T`$ the only nonzero entry of row 0 is a 1 in column 0. Row 1 is zero, and column 0 vanishes on all remaining rows. Removing those two rows and column 0 leaves $`X`$. Thus all minors of $`T`$ are nonnegative. The minors of $`P`$ are also nonnegative, and strictly positive precisely when the row indices dominate the column indices componentwise. For strictness, work on a finite leading block with the lower bidiagonal matrix $`L`$ whose only nonzero entries are $`L_{i+1,i}=i+1`$. The finite series gives $`P=e^L`$. Let $`C_h`$ denote the matrix of minors of order $`h`$. The derivative of $`C_h(e^{tL})`$ with respect to $`t`$ is a fixed matrix times $`C_h(e^{tL})`$ on the left, by Cauchy-Binet applied to $`e^{(t+u)L}=e^{uL}e^{tL}`$ and differentiation at $`u=0`$. This fixed matrix is nonzero only for a move from the column list to the row list increasing one index by 1 without collision. Its value then is positive, since only such matchings occur to first order. In the exponential series, moving indices in decreasing order reaches all componentwise feasible row lists, proving the assertion.

Let $`U_+`$ have ones on the first superdiagonal and zeros elsewhere. Put $`Q=C_h(I_{\mathrm{id}}+U_+)-I_{\mathrm{id}}`$, where $`I_{\mathrm{id}}`$ denotes the identity of the indicated size. Only an order-preserving matching can contribute to a minor of an upper bidiagonal matrix. Thus the entries of $`Q`$ are 0 or 1, with 1 precisely when the column list comes from the row list by increasing each index by 0 or 1, preserving strict order and increasing at least one index. The Pascal row recurrence is $`P(n+1,:)=P(n,:)(I_{\mathrm{id}}+U_+)`$. Cauchy-Binet and the binomial formula give

```math
\boxed{\quad \Delta^q f(0)=
      \big[C_h(P)\space Q^q\space C_h(T)\big]_{I+1,J'} .\quad} \qquad\text{(0.4)}
```

A finite block through $`\max(i_h+1+q,j_h+1)`$ suffices because it includes all indices reachable in at most $`q`$ steps. This gives the asserted sign.

If $`q\lt q_0`$, then for each $`0\le z\le q`$ there is an index with $`i_a+z\lt j_a`$. The first $`a`$ rows can be nonzero only in the first $`a-1`$ selected columns, so $`f(z)=0`$. Suppose $`J'\ne(0)`$ and $`q\ge q_0`$. Take

```math
H_a=\left\lbrace \begin{array}{ll}0&j_a=0,\\ j_a+1&j_a\gt 0,\end{array}\right.
 \qquad K_a=\min(H_a,i_a+1).
```

The lists $`K,H`$ and $`\min(K+u,H)`$ are strictly increasing. We have $`C_h(P)_{I+1,K}\gt 0`$. From $`K`$ to $`H`$ one can follow $`\min(K+u,H)`$ in exactly $`q_0`$ steps, with some index moving at each step. Now increase the largest index by another $`q-q_0`$ steps. The resulting list $`H'`$ satisfies $`C_h(T)_{H',J'}\gt 0`$, since $`H_h\ge2`$ and Theorem X gives the remaining sign. Thus (0.4) has at least one positive contribution. This includes $`q=0`$ and $`q_0=0`$. The proof of Theorem X does not use these consequences.

### 0.3. Mixed differences in the row gaps

Put $`g_1=i_1+1,\space g_a=i_a-i_{a-1}`$ ($`2\le a\le h`$). Regard the determinant defining $`f`$ as a function of the positive integer vector $`g`$, denoted by $`D(g)`$. Let $`\Delta_a`$ be the forward difference increasing $`g_a`$ by 1, thus moving precisely the selected rows from the $`a`$-th onward down by one. For nonnegative integers $`q_1,\ldots,q_h`$,

```math
\boxed{\quad \Delta_1^{q_1}\cdots\Delta_h^{q_h}D(g)\ge0.\quad} \qquad\text{(0.5)}
```

For $`J'\ne(0)`$, strict positivity is equivalent to requiring, for each $`a`$, that $`i_a+\sum_{b\le a}q_b\ge j_a`$. The case $`J'=(0)`$ remains the constant exception.

**Proof.** Write $`B=I_{\mathrm{id}}+U_+`$. Start with an empty matrix and proceed in order $`a=h,h-1,\ldots,1`$. Each time insert a unit row $`e_0`$ at the top, then multiply the whole matrix on the right by $`B^{g_a}`$. At the end row $`a`$ is exactly $`e_0B^{g_a+\cdots+g_1}=P(i_a+1,:)`$. Finally multiply on the right by $`T`$ and select the columns $`J'`$.

Throughout, keep track only of the minors using all current rows, starting with the empty minor 1. Suppose there are $`b=h-a+1`$ rows just after insertion. Expanding along the new row, only column lists starting with 0 contribute. They give the old minor after deleting that 0, with positive sign. By Cauchy-Binet the next operation multiplies the row vector of these minors on the right by $`C_b(B)^{g_a}`$. Taking the difference of order $`q_a`$ thus replaces this single factor by

```math
C_b(B)^{g_a}\big(C_b(B)-I_{\mathrm{id}}\big)^{q_a}.
```

Only one factor per stage depends on the corresponding gap, so all these replacements can be made at once. By Section 0.2, each factor and insertion preserves nonnegativity. The final factor $`C_h(T)`$ is also nonnegative. It suffices to truncate at the larger of the maximum reachable row index $`i_h+1+\sum q_a`$ and $`j_h+1`$.

If an inequality fails, every determinant in the mixed difference vanishes by the zero pattern. Conversely, when $`J'\ne(0)`$, choose one family of paths by increasing the position of each newly inserted row at every step from insertion onward, except that for $`j_1=0`$ the last inserted row stays at 0. Before each insertion the earlier rows have all moved at least once, so collisions cannot occur. The largest index always moves, as required by each difference factor. In the final column list, positions with $`j_a\gt 0`$ have index $`i_a+1+\sum_{b\le a}q_b\ge j_a+1`$ and the position with $`j_a=0`$ has index 0. By Theorem X the corresponding minor of $`T`$ is strictly positive. This one term suffices. $`\square`$

In particular, for any nonzero integer step vector $`0\le v_1\le\cdots\le v_h`$ we may replace a common shift by adding to row index $`a`$ the increment $`v_a`$. With $`v_0=0`$ the difference operator for this step is

```math
\prod_{a=1}^h (1+\Delta_a)^{v_a-v_{a-1}}-1 .
```

As a polynomial in the $`\Delta_a`$ it has nonnegative coefficients, with coefficient 1 at the largest multi-index. Mixed differences along any finite sequence of such steps are therefore nonnegative as well. For $`J'\ne(0)`$, strict positivity is equivalent to componentwise domination of the column list by the row list after all steps, since the term at the largest multi-index already satisfies the preceding criterion.

Moving a single selected row down while fixing the others need not be monotone. For example, with rows $`0,2`$ and columns $`0,1`$ the minor is 4. Replacing only the first selected row by row 1 reduces the minor to 3.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Next](02-kernels.md)
