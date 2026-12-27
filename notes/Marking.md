**Additional results and checks** / 1 of 6 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Next](Wronskian.md)

# Derangements with position weights and coefficientwise nonnegativity of minors

**Scope.** Conditional on Theorem X in the main manuscript.

This supplement derives a consequence of Theorem X in the main manuscript. It plays no role in the proof of that theorem. The argument explains how removing $`e^z`$ from the Eulerian generating function controls simultaneous shifts and allows an arbitrary fixed-point weight at each position.

## 1. Two independent weights per position

All rows use the same sequence of weights. Row $`n`$ uses the first $`n`$ positions. Give position $`t`$ two commuting indeterminates $`x_t,y_t`$. Use $`x_t`$ at a fixed point and $`y_t`$ otherwise. Index rows by the number of letters $`n\ge0`$ and columns by the number of excedances $`j\ge0`$. Define

```math
A_{\boldsymbol x,\boldsymbol y}(n,j)=
 \sum_{\substack{\pi\in S_n\\\#\lbrace t:\pi(t)\gt t\rbrace =j}}
    \prod_{\pi(t)=t} x_t\prod_{\pi(t)\ne t} y_t .
```

Row zero comes from the empty permutation. With $`T(l,j)=[v^j]\mathcal D_l(v)`$ we have

```math
A_{\boldsymbol x,\boldsymbol y}=B_{\boldsymbol x,\boldsymbol y}T,\qquad
 B_{\boldsymbol x,\boldsymbol y}(n,l)=[u^l]\prod_{t=1}^n(x_t+y_t u).
```

To see this, group the permutations by their sets of nonfixed positions. Relabeling these positions in increasing order preserves the number of excedances. Setting $`x_t=0,y_t=1`$ gives the derangement matrix. Setting $`x_t=y_t=1`$ and taking row $`n=m+1`$ gives $`E(m,j)`$. Only this last step uses the equidistribution of excedances and descents in the unweighted case.

**Theorem.** Every finite minor of this weighted matrix is a polynomial in the position weights with nonnegative integer coefficients.

Fix strictly increasing row indices $`n_1,\ldots,n_h`$ and strictly increasing column indices $`J`$. Set $`n_0=0`$ and process the segments in descending order $`a=h,\ldots,1`$. For each segment, insert the unit row $`e_0`$ at the top and then right-multiply successively by

```math
B_t=x_t I+y_tU_+,\qquad n_{a-1}\lt t\le n_a.
```

Here $`U_+`$ has ones on the first superdiagonal and zeros elsewhere. It shifts a row vector one place to the right. The $`B_t`$ commute, so even with the segments processed in reverse order, row $`a`$ receives exactly the factors $`B_1,\ldots,B_{n_a}`$, each once. If the first row index is zero, the final segment contributes no factors. Finish by right-multiplying by $`T`$.

Expanding along the inserted row filters the minors using all current rows and inserts the index zero with positive sign. With $`b`$ rows, each step acts on the minors by the compound matrix $`C_b(B_t)`$. Bidiagonality precludes a nonzero matching with an inversion, so every nonzero entry is a single monomial $`x_t^{b-r}y_t^r`$, where $`r`$ counts the indices increased by one. It suffices to truncate the matrices at index $`\max(n_h,j_h+1)`$. The final compound $`C_h(T)`$ has nonnegative integer entries by Section 0.2 and Theorem X of the main manuscript. The result follows by Cauchy-Binet, segment by segment.

## 2. Coefficientwise nonnegativity of marked differences

Mark any set of positions $`S\subseteq[1,n_h]`$. Put $`b_t=\#\lbrace a:n_a\ge t\rbrace`$. For $`L\subseteq S`$, delete the positions in $`L`$ from the prefix of each row wherever present. Keep the weights and relative order of the remaining positions, renumber them consecutively and count excedances. Write $`D_L`$ for the resulting determinant. Coincident prefixes give a zero determinant. Then

```math
\boxed{\qquad
 \sum_{L\subseteq S}(-1)^{|L|}\left(\prod_{t\in L}x_t^{b_t}\right)D_L
        \quad\text{has nonnegative coefficients.}\qquad}
```

Indeed, deleting position $`t`$ skips precisely that step. In the compound matrix expansion of Section 1, the factor at a marked position therefore becomes

```math
C_{b_t}(B_t)-x_t^{b_t}I.
```

Each diagonal entry before subtraction is $`x_t^{b_t}`$. Only terms that move at least one index survive. Replacing the factors at all marked positions and distributing gives the displayed sum in the original factor order. If segment $`a\ge2`$ is deleted in full, rows $`a-1`$ and $`a`$ retain identical prefixes. The two consecutive insertions of $`e_0`$ make this term zero. Segment 1 is exceptional. Deleting it in full simply turns the first row into the empty-permutation row. For $`j_1=0`$, expand along this row with positive sign. Only $`j_1\gt 0`$ forces the determinant to vanish on account of this row alone. For example, $`h=1,n_1=1,J=(0),L=\lbrace 1\rbrace`$ gives $`D_L=1`$. This identity places no requirement on the form of the generating function after the weights change.

**A second proof by coefficient extraction.** Expand the undeleted determinant using the permutation definition. In the pair $`(x_t,y_t)`$, each monomial has total degree $`b_t`$. The exponent of $`x_t`$ reaches $`b_t`$ precisely when every row containing $`t`$ chooses a fixed point there. Deleting these fixed points preserves each excedance count and the sign of the column permutation in the determinant expansion. Thus $`\prod_{t\in L}x_t^{b_t}D_L`$ retains precisely those terms in which, for every $`t\in L`$, the exponent of $`x_t`$ is maximal. Inclusion-exclusion leaves just the monomials in which, for each $`t\in S`$, the variable $`y_t`$ occurs at least once. This operation filters the final polynomial, whose coefficients already account for cancellation of like terms. Section 1 makes each surviving coefficient nonnegative.

Set $`n_a=i_a+1+\sum_{b\le a}q_b`$. In segment $`a`$ choose any $`q_a`$ positions to mark. When $`x_t=y_t=1`$ throughout, grouping terms by the deletion count in each segment recovers all the mixed differences in Section 0.3 of the main manuscript. If all positions have the same weights $`x_t=x`$ and $`y_t=1`$, the exponential generating function is the ordinary Eulerian exponential generating function multiplied by $`e^{(x-1)z}`$. Let $`S_a`$ add one step to segment $`a`$ and evaluate $`D`$ at the original rows $`i_a+1`$. Then

```math
\prod_{a=1}^h\big(S_a-x^{h-a+1}I\big)^{q_a}D
                   \in\mathbb Z_{\ge0}[x].
```

Write $`S_a-I=(S_a-x^{h-a+1}I)+(x^{h-a+1}-1)I`$. With $`x=1+u`$, expansion of the product gives nonnegative coefficients by the marked difference formula and the binomial theorem. Thus ordinary mixed forward differences are polynomials in $`u=x-1`$ with nonnegative coefficients. In particular, differences of all orders are nonnegative for all $`x\ge1`$. For $`0\lt x\lt 1`$, even the first difference of column zero, whose entries are $`x^n`$, is negative. The restriction matters.

## 3. Coefficient support for a common fixed-point weight

Take $`x_t=x,\space y_t=1`$, with row indices $`i_a+1`$ and column indices $`j_a`$. If $`i_a\lt j_a`$ for some $`a`$, the minor vanishes. Otherwise its support is exactly the following integer interval, with strictly positive coefficients throughout.

```math
\left\lbrace \begin{array}{ll}
 [\thinspace 0,\space \sum_a (i_a-j_a)\thinspace ], & j_1\gt 0,\\
 {}[\thinspace i_1+1,\space i_1+1+\sum_{a=2}^h(i_a-j_a)\thinspace ],&j_1=0.
 \end{array}\right.
```

Examine each intermediate index set $`K=(k_a)`$ in Cauchy-Binet. A weighted Pascal minor equals the corresponding unweighted minor times $`x^{\sum_a(i_a+1-k_a)}`$. Read this first for $`x\gt 0`$ and then as a polynomial identity after discarding the zero minors. For $`j_a\gt 0`$, strict positivity of both factors requires precisely $`j_a+1\le k_a\le i_a+1`$. If $`j_1=0`$, we also need $`k_1=0`$. Starting from the least index tuple, increase the rightmost movable index one step at a time up to its upper bound, then do the same for the other indices from right to left. The indices remain strictly increasing, and the total degree decreases by exactly one at every step. No intermediate degree is skipped.

## 4. Independent finite checks

The [direct enumeration](../checks/Main/marking.py) builds the weighted rows permutation by permutation and expands each selected determinant as a signed sum over column permutations. It checks the deletion identity and the inclusion-exclusion filter term by term, and checks the degree intervals separately for positive row indices. It stores only the exponents of $`x_t`$, since the total degree at each position determines the other exponent. Base eight suffices without carries for minors of order at most four.

The [recorded run](../checks/Main/marking.txt) of **python -I -B -S checks/Main/marking.py** covers every row and column choice in $`0\le n\le5,\space 0\le j\le4,\space 1\le h\le4`$ and every subset of marks for each choice. It checks 455 minors and 9,295 marked cases, of which 4,362 give nonzero results. A [separate check](../checks/Main/prefix_boundary.py) expands all cases in this range in which an entire segment is deleted. See the [boundary output](../checks/Main/prefix_boundary.txt). These counts play no role in the argument for unbounded indices.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Next](Wronskian.md)
