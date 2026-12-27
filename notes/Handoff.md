**Additional results and checks** / 5 of 6 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Center.md) / [Next](Boundary.md)

# First-column reduction, partial ranges and counterexamples to stronger claims

**Scope.** Background and limits of finite reductions. The main manuscripts do not rely on this route.

This optional supplement reconstructs partial results for Conjecture 2.13. Both proposed proofs via derangements are independent of these ranges. The finite calculations here do not establish Conjecture 2.12.

## 1. Reduction and quantifiers

Write $`D_k(i,j)=\det E[i..i+k-1\mid j..j+k-1]`$, $`F_k(s)=D_k(s,0)`$ and $`D_0=1`$. Let $`\Delta`$ denote the forward difference for a simultaneous shift of all rows down by one. For the block starting at $`(i,j)`$ of order $`k+1`$, apply the Desnanot-Jacobi identity to its first and last rows and columns. The common interior block starts at $`(i+1,j+1)`$ and has order $`k-1`$. Adding and subtracting $`D_k(i,j)D_k(i,j+1)`$ gives

```math
D_k(i,j)\Delta D_k(i,j+1)
 =D_k(i,j+1)\Delta D_k(i,j)+D_{k+1}(i,j)D_{k-1}(i+1,j+1).
```

This holds for every unit lower triangular matrix. For $`i\lt j`$ the determinant is zero, and for $`i=j`$ it is one, so the step across the feasibility boundary is immediate. Assume $`\Delta F_k\ge0`$ at every order and starting row. Then $`F_k\ge1`$ everywhere. Proceed as follows.

1. Induct on the starting column $`j`$. Establish the difference inequalities and positivity at all needed orders in the old column before advancing.
2. In column $`j+1`$, start at $`k=1`$ and increase the order, using positivity at order $`k-1`$ in the new column. The empty minor is one.
3. For each fixed order, increase the starting row from $`i=j+1`$, with diagonal value one. The coefficient on the left comes from the old column and is at least one. The first term on the right is nonnegative by the old difference inequality and the current value in the new column. The second term is strictly positive. This gives a strictly positive difference at the next step of the new column and propagates positivity.

Thus the comparisons starting at column zero in every order are equivalent to Conjecture 2.13. If we prove them only through order $`K`$, each column advance costs one order from the old column, and the direct conclusion is only $`k+j\le K`$. This argument uses no assumption of Conjecture 2.12. To propagate all orders through $`K`$ to arbitrary columns, one sufficient extra hypothesis is strict positivity of all feasible consecutive minors through order $`K`$ and nonnegativity at order $`K+1`$. Then the same identity has a positive divisor and a nonnegative remainder. Positivity through $`K`$ alone need not suffice. For $`K=1`$ take a unit lower triangular matrix with ones throughout the lower triangle except for a two at $`(2,1)`$. Column zero is constant but column one drops from two to one.

## 2. Large starting rows

For $`k\ge3`$ define $`H,T(k,s),C_k,S_k`$ as follows. Put $`H=\sum_{r=1}^{k-1}1/r`$ and $`T(k,s)=\max_{2\le m\le k}(k-m+1)((m-1)/m)^{s+1}`$. Take $`C_k=20`$ for $`3\le k\le6`$ and $`C_k=10`$ for $`k\ge7`$. Let $`S_k`$ be the least nonnegative integer $`s`$ with $`C_k H T(k,s)\le1`$. Write $`v(x)=(1,x,\ldots,x^{k-1})^{\mathsf T}`$ and $`V=(v(1),\ldots,v(k))`$. For row $`s+a`$, take the generating polynomial of its first $`k`$ entries, multiply by $`(1-t)^{-s-2}`$ and truncate at the same length. This gives the same unit upper triangular column transformation for every row. Using the Eulerian generating formula and dividing column $`c`$ (numbered from one) by $`c^{s+1}`$ gives the columns

```math
Q_c=v(c)+\sum_{x=1}^{c-1}(-1)^{c-x}(x/c)^{s+1}x^{c-x}
                   [z^{c-x}]v(x+z).
```

In component $`a`$, the binomial coefficient comes from $`[t^{c-x}](1-t)^a`$, with no extra factorial. Put $`b_x=(x-1)!(k-x)!`$ and $`B=\mathrm{diag}(b_x)`$. For $`B V^{-1}v(x+z)/b_x`$, the sum over components of the absolute coefficients at each degree is bounded by the corresponding coefficient of

```math
(1+2Hz)\exp(2Hz)
```

Indeed, the Lagrange polynomial at node $`x`$ is a product of factors $`1+z/(x-u)`$. After taking absolute coefficients, bound each factor by its exponential majorant. At any other node $`h`$ omit the factor indexed by $`u=h`$ and include $`z/|x-h|`$. The sum of reciprocal distances is at most $`2H`$. Also,

```math
x^{c-x}(x/c)^{s+1}\frac{b_x}{b_c}
 =\prod_{m=x+1}^{c}\frac{x}{m-1}(k-m+1)
       \left(\frac{m-1}{m}\right)^{s+1}
 \le T(k,s)^{c-x}.
```

Hence $`R=B(V^{-1}Q-I)B^{-1}`$ satisfies
$`\|R\|_1\le(1+z)e^z-1`$, where $`z=2HT`$. For $`0\lt z\lt 1`$ the right side is strictly less than $`2z/(1-z)`$. When $`s\ge S_k`$, the range $`3\le k\le6`$ gives $`z\le.1`$ and norm below $`1/4`$, while $`k\ge7`$ gives $`z\le.2`$ and norm below $`1/2`$. The same bound applies at the next starting row. Pairing the nonreal eigenvalues with their conjugates and bounding the real eigenvalues puts $`\det(I+R)`$ between the two values $`(1\pm\delta)^k`$, where $`\delta`$ is the corresponding norm bound. Reversing the transformations gives

```math
F_k(s)=(k!)^{s+1}\det V\det(I+R)\gt 0,\qquad
 \frac{F_k(s+1)}{F_k(s)}\ge k!\big((1-\delta)/(1+\delta)\big)^k\gt 1 .
```

Check the final inequality at $`k=3,7`$ respectively. In each range the ratio of successive lower bounds exceeds one. The first two orders give $`1,2^{s+1}-1`$ directly.

## 3. The first two shifts of the starting row

Set $`Y_{i,j}=(-1)^{i+j}(E^{-1})_{i,j}`$ and take a leading block of size $`k+s`$. In Jacobi's complementary minor identity the row and column sets are exchanged and complemented. The sign exponent differs by an even number from that used in $`Y`$. Thus $`F_k(1)=h_k`$ and $`F_k(2)=W_{k+1}`$, where $`y_n=(h_n,g_n)`$ consists of the first two entries of row $`n`$ of $`Y`$ and $`W_n=\det(y_{n-1},y_n)`$. Initially $`y_0=(1,0)`$ and $`y_1=(1,1)`$. The recurrence follows from $`EE^{-1}=I`$. For $`n\ge2`$ palindromicity gives $`y_n=\sum_{q=1}^n(-1)^{q-1}E(n,q)y_{n-q}`$. In $`W_n`$ the term for $`q=1`$ vanishes, and the term for $`q=2`$ is $`+E(n,2)W_{n-1}`$.

Define $`H_n=h_n/h_{n-1}, Z_n=W_n/W_{n-1}, u_n=W_n/(h_{n-1}h_n)`$, forming quotients only once positivity of their denominators is known. We carry the bounds $`2^{n+1}/4\le H_n\le 2\cdot2^{n+1}`$ and $`W_n\ge h_{n-1}`$ for $`n\ge1`$, together with $`3^{n+1}/27\le Z_n\le2\cdot3^{n+1}`$ and $`2u_n\le u_{n-1}`$ for $`n\ge2`$. Here $`u_n=g_n/h_n-g_{n-1}/h_{n-1}`$. Also $`E(n,q)\le(q+1)^{n+1}`$, since assigning each letter to its increasing run determines the permutation. Assuming the induction through $`n-1`$, a remainder term with $`q\ge3`$ in the determinant recurrence, after removing $`E(n,q)`$, has absolute value

```math
h_{n-q}h_{n-1}\sum_{j=n-q+1}^{n-1}u_j
 \le 2W_{n-q+1}h_{n-1}/h_{n-q+1}.
```

Dividing the two recurrences by $`2^{n+1}h_{n-1}`$ and $`3^{n+1}W_{n-1}`$ respectively gives the following absolute bounds on individual remainder terms,

```math
V_q=((q+1)/2)^{n+1}\prod_{m=n-q+1}^{n-1}\frac4{2^{m+1}},\qquad
 U_q=2((q+1)/3)^{n+1}\prod_{m=n-q+2}^{n-1}54(2/3)^{m+1}.
```

The first bound for $`q\ge2`$ uses $`1/H_m`$. The second for $`q\ge3`$ uses $`H_m/Z_m`$, beginning no earlier than $`Z_2`$. For $`n\ge160,q\le n/4`$, the respective initial terms are $`6(3/4)^n,144(8/9)^n`$. The ratios of consecutive terms are at most $`4(4/3)^{n+1}2^{-3n/4},54(5/4)^{n+1}(2/3)^{3n/4}`$, respectively. Both ratios are below $`1/2`$ and each sum is below $`1/8`$. For $`q\gt n/4`$, there are at least $`n/5`$ factors in the product with mean exponent at least $`n/2`$. Using $`54\le(3/2)^{n/16}, n\le(3/2)^{n/12}`$, each of the two sums in this range is at most

```math
2n(2/3)^{n^2(7/80-1/12)-n/12}
 =2n(2/3)^{n^2/240-n/12}\lt .01 .
```

Check the initial constants at 160, then use monotonicity of the exponential bounds and $`(161/160)^{12}\lt 3/2`$. After normalization, $`E(n,1),E(n,2)`$ both lie in $`[3/4,1]`$. Thus $`H_n/2^{n+1},Z_n/3^{n+1}`$ both lie in $`[1/2,5/4]`$, giving positivity. Now $`Z_n\ge H_{n-1}`$ and $`Z_n/(H_nH_{n-1})\le64(3/4)^{n+1}\lt 1/2`$ maintain $`W_n\ge h_{n-1}`$ and $`2u_n\le u_{n-1}`$ simultaneously. The weaker base-case bounds are checked separately in Section 4. This proves $`F_k(2)\ge F_k(1)\ge F_k(0)=1`$.

## 4. Finite checks and their scope

Run **python -I -B -S checks/Main/rebuild.py** from the repository root. The [reconstruction](../checks/Main/rebuild.py) uses the reference digests in [prefix.tsv](../checks/kit/prefix.tsv) and computes the determinants independently. See the [recorded output](../checks/Main/rebuild.txt).

- Compute entries directly using $`E(m,j)=\sum_{b=0}^j(-1)^b\binom{m+2}{b}(j+1-b)^{m+1}`$ and palindromicity. For shifts $`s=1,2`$, fraction-free elimination with upper bandwidth $`s`$ gives the leading determinants together. Before step $`i`$, starting at column $`i`$, store only $`s`$ entries per row. Column $`i+s`$ still equals the leading determinant $`d_i`$ times the original column because all $`i`$ previously used rows vanish in this column. After elimination the new final entry equals $`d_{i+1}E(r+s,i+s)`$ minus the previous first entry of the row, using $`E(i+s,i+s)=1`$. Apply the Bareiss formula to the remaining entries, checking that the previous pivot is positive and that division is exact. This produces all $`159+158`$ determinants directly from the matrix without a signed inverse recurrence.
- Find the cutoff for each $`m`$ and take the maximum. Reconstruct the prefix through order 32 by Dodgson condensation on adjacent corners. Use structural zeros on infeasible blocks and check positive divisors and exact division on feasible blocks. All 32 reference digests match, $`S_{32}=145`$, and all 2,144 required comparisons below the cutoffs pass. The computation also checks a total of 87,472 adjacent comparisons including those cases. No failures of the exploratory multiplier or factorial growth bounds were found in $`1\le k\le32,0\le s\le144`$. Neither bound is used as a theorem.

For the first-column comparisons this covers $`k\le32`$, or $`s=0,1`$, or $`s\ge S_k`$. The range $`k\ge33,\space 2\le s\lt S_k`$ remains outside this partial argument. The proposed general proofs address all minors together and do not start from these boundary cases.

## 5. Three pitfalls

- Consider the unit lower triangular matrix with rows $`(1,0,0,0)`$, $`(1,1,0,0)`$, $`(1,4,1,0)`$ and $`(1,5,5,1)`$. Direct inspection of its 69 nonempty square minors shows that all feasible minors are strictly positive. Yet the consecutive minors of order two on the first two columns are $`1,3,1`$. Total nonnegativity alone does not imply shift monotonicity.
- One might try to prove termwise nonnegativity after taking prefix sums of columns. Replace column $`j`$ by $`(m+2)\sum_{\ell\lt j}E(m,\ell)`$, choosing rows and columns $`0,1,2,3`$ and making the substitution only in columns one and three. This gives

```math
\begin{pmatrix}1&2&0&2\\1&3&0&6\\1&4&1&24\\1&5&11&115\end{pmatrix}.
```

Elimination in the first column gives determinant $`-53`$. This rules out only termwise nonnegativity of this mixed expansion. The positive terms in the main argument come from **products of the compound matrices for the derangement and Pascal factors**.
- A separate strengthening fails for the derangement matrix. Write $`X_j(m)=X(m,j)`$ and $`b_j(m)=X(m+1,j)-(j+1)X(m,j)`$. One could try inserting the remainder columns of the recurrence between consecutive original columns to prove a stronger growth bound term by term. However, columns $`X_0,b_1,X_1,b_2,X_2,b_3`$ and rows $`1,\ldots,6`$ give

```math
\det\begin{pmatrix}
 1&5&1&1&0&0\\
 1&7&7&18&1&1\\
 1&9&21&98&21&47\\
 1&11&51&330&161&609\\
 1&13&113&922&813&4379\\
 1&15&239&2338&3361&23309
 \end{pmatrix}=-5447680.
```

After adding row zero, this is the only negative minor among the 1,715 nonempty square minors of the full $`7\times6`$ block. This rules out total nonnegativity of the entire interleaved matrix. It does not disprove the growth conjecture and gives no counterexample to total nonnegativity of the derangement matrix or to Conjecture 2.13. Both negative determinants were recomputed using signed permutation sums and fraction-free elimination. See the [program](../checks/Main/failures.py) and [output](../checks/Main/failures.txt).

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Center.md) / [Next](Boundary.md)
