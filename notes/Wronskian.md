**Additional results and checks** / 2 of 6 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Marking.md) / [Next](Transfer.md)

# Alternants, translation matrices and forward differences of Eulerian polynomials

**Scope.** Uses Part 0 of the main manuscript and, for position weights, the note on marking.

This supplement applies the proposed results on Conjecture 2.13 to Wronskians and the reversed Stirling matrix with factorial weights. It uses the surjection recurrence, the criterion for Pascal minors and the difference theorem in Sections 0.1 through 0.3 of the main manuscript. The position-weighted version also uses the [marked difference argument](Marking.md). All calculations take place in polynomial rings.

## 1. Division by the Vandermonde and exact support

Choose strictly increasing nonnegative row indices $`I=(i_1,\ldots,i_h)`$, and write $`P_m(v)=\sum_b E(m,b)v^b`$. Let $`g_1=i_1+1,\space g_a=i_a-i_{a-1}`$ be the segment lengths and let $`\mathcal L=\prod_a\Delta_{g_a}^{q_a}`$, where $`q_a\ge0`$. The fully shifted row indices are

```math
I^*=(i_a^*)_{a=1}^h,\qquad i_a^*=i_a+\sum_{b=1}^a q_b .
```

For strictly increasing column indices $`J`$ write

```math
V(y)=\prod_{a\lt b}(y_b-y_a),\qquad
 S_J(y)=\det[y_b^{j_a}]_{a,b=1}^h/V(y).
```

First we show directly that $`S_J`$ is a nonzero polynomial with nonnegative integer coefficients. For $`h=1`$ it equals $`y_1^{j_1}`$. For $`a=h-1,\ldots,1`$, replace row $`a+1`$ by itself minus row $`a`$ multiplied by $`y_h^{j_{a+1}-j_a}`$. Expand along the last column. From each remaining column factor out $`y_b-y_h`$. The resulting sign $`(-1)^{h-1}`$ cancels the cofactor sign $`(-1)^{h+1}`$. Expanding the remaining rows by geometric sums gives

```math
S_J(y_1,\ldots,y_h)
 =\sum_{\substack{j_a\le l_a\lt j_{a+1}\\ 1\le a\lt h}}
 y_h^{\sum j_a-\sum l_a-(h-1)}
 S_{(l_1,\ldots,l_{h-1})}(y_1,\ldots,y_{h-1}).
```

The exponents are nonnegative, and each tuple of indices $`l_a`$ is automatically strictly increasing. Thus we can evaluate the quotient as a polynomial even when variables coincide. In fact, $`S_J`$ is the Schur polynomial indexed by the partition $`(j_h-h+1,\ldots,j_2-1,j_1)`$.

Applying Cauchy-Binet term by term gives

```math
\boxed{\displaystyle
 \mathcal L\thinspace \frac{\det[P_{i_a}(y_b)]}{V(y)}
   =\sum_{J}\big(\mathcal L\det E[I,J]\big)S_J(y) .}
```

The largest column index needed is $`i_h^*`$. By the main theorem, the Schur coefficients on the right are nonnegative integers. For $`h\gt 1`$, strict positivity holds precisely when $`j_a\le i_a^*`$ for every $`a`$. Equivalently, the partitions that occur are exactly those contained in $`(i_h^*-h+1,\ldots,i_1^*)`$. In the single-row case $`h=1`$, omit the constant term when $`q_1\gt 0`$. There is no exception when $`q_1=0`$.

The same expansion works with the position-weighted excedance matrix in place of $`E`$ and the [marked deletion difference](Marking.md) in place of $`\mathcal L`$. Each Schur coefficient is then a polynomial in the position weights with nonnegative integer coefficients.

## 2. Arbitrary derivative orders and the translation matrix

Choose strictly increasing nonnegative derivative orders $`B=(b_1,\ldots,b_h)`$. Write

```math
P_{m}^{[b]}(x)=P_{m}^{(b)}(x)/b!,\qquad
 W_{I,B}(x)=\det[P_{i_a}^{[b_c]}(x)]_{a,c=1}^h .
```

Since $`P_m^{[b]}(x)=[z^b]P_m(x+z)`$, the same expansion yields

```math
\mathcal L W_{I,B}(x)=
 \sum_{J\ge B} \left(\mathcal L\det E[I,J]\right)
 \det\left[\binom{j_a}{b_c}\right]_{a,c=1}^h
 x^{\sum_a(j_a-b_a)} . \qquad\text{(1)}
```

The comparison $`J\ge B`$ is componentwise. By the Pascal minor criterion in Section 0.2 of the main manuscript, terms indexed by all other $`J`$ vanish and each retained Pascal minor is strictly positive. Thus every coefficient is a nonnegative integer.

We can determine the support exactly. If $`i_a^*\lt b_a`$ for any index, expression (1) vanishes. Otherwise put $`d=\sum_a(i_a^*-b_a)`$. Starting with $`J=B`$, increase the rightmost index one step at a time to $`i_h^*`$, then raise the remaining indices to their targets from right to left. The indices remain strictly increasing and the degrees run through $`0,\ldots,d`$. By Section 0.3 of the main manuscript, the coefficient at every such degree is strictly positive, with just one exception. When $`h=1,b_1=0,q_1\gt 0`$, the constant term vanishes. In particular, ordinary derivatives of any order or differences with nonnegative steps in the common parameter $`x\ge0`$ can be combined with the row-gap differences, since they preserve coefficientwise nonnegativity in the monomial basis.

At $`x=1`$ we have

```math
P_m^{[b]}(1)=(m+1-b)!\thinspace S(m+1,m+1-b)\qquad(0\le b\le m),
```

by the surjection recurrence following (0.3) in the main manuscript, where $`S`$ denotes a Stirling number of the second kind. Hence the reversed Stirling matrix with the displayed factorial weights is totally nonnegative, and every mixed row-gap difference of every minor is nonnegative. Strict positivity holds exactly when $`I^*\ge B`$. The single-row exception affects only the constant term. At $`x=1`$ in that case, $`d=i_1+q_1\ge1`$, so the remaining terms ensure strict positivity.

## 3. The ordinary Wronskian with normalized columns

Take $`B=(0,1,\ldots,h-1)`$. The degrees and leading coefficients of the binomial polynomials give the Pascal minor in (1) as

```math
\frac{\prod_{a\lt c}(j_c-j_a)}{\prod_{c=0}^{h-1}c!}.
```

This is also $`S_J(1,\ldots,1)`$. To see the specialization directly, substitute $`y_c=x+\epsilon z_c`$ into the determinant in Section 1. The lowest possible degree in $`\epsilon`$ is $`\binom h2`$, since the columns must use distinct Taylor orders, starting with $`0,\ldots,h-1`$. Its coefficient is $`W_{I,B}(x)V(z)`$. Dividing by the denominator $`\epsilon^{\binom h2}V(z)`$ yields the value at $`y_1=\cdots=y_h=x`$.

Now take $`I=(s,\ldots,s+h-1)`$, with only the first segment differenced, to order $`q`$. Denote the corresponding normalized Wronskian by $`W(s,h;x)`$. Then

```math
[x^b]\Delta_s^q W(s,h;x)\gt 0
 \quad\text{if and only if}\quad 0\le b\le h(s+q),
```

again excluding $`h=1,q\gt 0,b=0`$. When $`q=0`$ there are no exceptions, and the coefficients are positive throughout $`0,\ldots,hs`$. Thus $`W(s,h;x)\gt 0`$ for every $`x\ge0`$. Write $`r_s(h)`$ for the largest positive real root, with value zero if there is none. Define $`R_N`$ by taking, over the range $`s+h-1\le N`$, the maximum of $`r_s(h)`$. It follows that for every $`s,h`$ we have $`r_s(h)=0`$, so every $`R_N=0`$. This is a direct consequence of the coefficient result. No dichotomy for the largest root, scale estimate for complex roots or assumption about sign changes is needed.

For example, $`W(1,2;x)=3+2x+x^2`$. Shifting once gives $`W(2,2;x)=7+20x+36x^2+8x^3+x^4`$, so the difference has constant coefficient $`4`$ and linear coefficient $`18`$. This uses $`E(1,:)=(1,1)`$, $`E(2,:)=(1,4,1)`$ and $`E(3,:)=(1,11,11,1)`$.

## 4. Finite cross-checks

The [program](../checks/Main/wronskian.py) was run as **python -I -B -S checks/Main/wronskian.py**. See the [recorded output](../checks/Main/wronskian.txt). It chooses row indices from $`0,\ldots,5`$ and derivative orders from $`0,\ldots,6`$, with $`1\le h\le4`$ and nonnegative difference orders totaling at most two. It differentiates successively and computes the differences of signed polynomial determinants directly. It separately builds (1) using Eulerian inclusion-exclusion and Pascal minors, then compares the specialization at $`x=1`$ with the Stirling recurrence. Of 16,891 polynomials, 9,010 were nonzero and 7,881 were zero. All had the predicted support. Another 1,066 alternant comparisons used two choices of distinct integer nodes, including zero. These finite checks test indexing and signs.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Marking.md) / [Next](Transfer.md)
