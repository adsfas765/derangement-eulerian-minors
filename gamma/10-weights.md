**Gamma integrals with a phase** / 10 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](09-tail.md)

## Appendix E. Explicit weights for the first two layers

This appendix gives proofs by hand for $`p=2,3`$. For $`p=2`$ we adapt a weight ratio for Eulerian rows and rederive the argument for derangement rows. For $`p=3`$ we use an eventually geometric sequence of weight ratios and multiply the leftmost weight of the chosen suffix by $`3/4`$. Both arguments cover all starting indices without finite matrix inversion, numerical fitting or external computational certificates.

### 1. Notation and a common reduction

Let $`d=p-1`$, $`j=K-1\ge0`$ and $`\gamma=(2p+1)/(2p-1)`$. Retain the derangement polynomials $`X_m(v)=\mathcal D_{m+2}(v)/v`$ and write $`X(m,k)=[v^k]X_m(v)`$, with out-of-range entries zero. We need only the row recurrence, palindromicity and $`X_m(1)\le(m+2)!`$. The row recurrence is

```math
X(m,k)=(k+1)X(m-1,k)+(m+1-k)X(m-1,k-1)+(m+1)X(m-2,k-1), \qquad\text{(1)}
```

where $`m\ge2`$ and $`X_0=1,\space X_1=1+v`$.

Suppose $`a_m\ge0`$ for all $`m\ge j+d`$, with at least one strictly positive coefficient. Assume the following bound and suppose the series

```math
\log a_m\le-\tfrac12(\log\gamma)m^2+O(m\log(m+2)),\qquad
 R(v)=\sum_{m\ge j+d}(-1)^m a_m X_m(v)
```

defines a polynomial of degree at most $`j`$, possibly the zero polynomial. Put

```math
C(v)=\tfrac12(-1)^{p+1}v^2R(-v),\qquad c_K=[v^{K+1}]C(v).
```

**We claim $`c_K\gt 0`$.**

Write $`w_0=1,\space w_k=r_k w_{k-1}`$ with all $`r_k\gt 0`$. Take $`0\lt \eta\le1`$. On the suffix $`k\ge j`$ set $`\varepsilon_j=\eta,\space \varepsilon_k=1`$, the latter choice applying for $`k\gt j`$. In both constructions $`r_k\le c q^k`$ with $`c\ge1,\space 1\lt q\lt \gamma`$. Hence $`\max_{k\le m}w_k\le c^m q^{m(m+1)/2}`$, and the strict margin in the Gaussian decay justifies interchanging absolutely convergent sums. Since $`[v^k]R=0`$ for $`k\gt j`$,

```math
2c_K\eta w_j=\sum_{k\ge j}(-1)^{d+k}\varepsilon_k w_k[v^k]R
 =\sum_{m\ge j+d}a_m S_{m,j},\quad
 S_{m,j}=\sum_{k=j}^m(-1)^{m-d-k}\varepsilon_k X(m,k)w_k . \qquad\text{(2)}
```

It suffices to prove $`S_{m,j}\gt 0`$ for each term.

In what follows put $`n=m+2`$ and $`x_m=X(m,1),\space y_m=X(m,2),\space z_m=X(m,3)`$. From

```math
\mathcal D_n(v)=(1-v)\sum_{\ell\ge0}v^\ell(\ell-(\ell+1)v)^n
```

direct coefficient extraction gives

```math
\begin{aligned}
 x_m&=2^n-2n-1 &&(m\ge1),\\
 y_m&=3^n-(3n+2)2^{n-1}+2n^2 &&(m\ge2),\\
 z_m&=4^n-(4n+3)3^{n-1}+(9n^2+3n)2^{n-3}
              -\tfrac23 n(n-1)(2n-1) &&(m\ge3).
\end{aligned} \qquad\text{(3)}
```

**Comparison to the left.** Suppose $`r_k/r_{k-1}\ge4/3`$ for $`k\ge2`$ and

```math
X(m,m-d-1)\lt r_{m-d}X(m,m-d)\qquad(m\ge d+1), \qquad\text{(4)}
```

Then $`X(m,k-1)\lt r_k X(m,k)`$ for every $`1\le k\le m-d`$. Induct on $`m`$. At the rightmost index use (4). In the interior $`k\le m-d-1`$, for the first term in (1) use the comparison at index $`k`$ in the preceding row. For the second and third terms use the comparison at index $`k-1`$ one and two rows earlier, respectively. The ratio of the second coefficients is $`(m+2-k)/(m+1-k)\le4/3`$, and the third coefficients are equal. For $`k=1`$ the second and third terms on the left are zero. Thus the terms strictly decrease in absolute value moving left from $`m-d`$. Multiplying the last term by $`\eta`$ preserves this property.

**Exponential differences.** Write $`D_b f(t)=f(t+1)-b f(t)`$ with $`b\gt 0`$. We use the following identity twice,

```math
f(t)=\sum_{\ell=0}^t\binom t\ell b^{t-\ell}D_b^\ell f(0).
```

which is the binomial expansion of the shift operator.

### 2. First layer, $`p=2`$

Take $`\eta=1,\space q=33/20,\space c=3/2,\space r_k=c(q^k-1)`$. Then $`q\lt 5/3=\gamma`$, $`r_1=39/40\lt 1`$ and $`r_k/r_{k-1}\gt q`$. Let

```math
A_m=(x_m-r_m)r_{m-1}-y_m\qquad(m\ge2).
```

Below we prove $`A_m\gt 0`$. This implies both (4) and $`x_m\gt r_m`$. Hence for $`m\ge2`$ the three rightmost terms sum to $`A_m w_{m-2}`$. If the suffix contains only two terms, the omitted term is negative. The remaining terms to the left start with a positive term and each successive pair has positive sum, so $`S_{m,j}\gt 0`$. For $`m=1`$ the only possibility is $`j=0`$ and the conclusion is $`1-r_1\gt 0`$.

Expanding by (3),

```math
\begin{aligned}
 A_m={}&(4c/q)(2q)^m-9\cdot3^m-(c^2/q)(q^2)^m
 +(6m+10)2^m\\
 &+\big(c^2+(c/q)(c-2m-5)\big)q^m
 -2m^2-5m-11/4 .
 \end{aligned} \qquad\text{(5)}
```

Direct substitution of $`m=2,\ldots,7`$ gives values in the respective intervals

```math
(3,4),\quad(19,20),\quad(55,56),\quad(111,112),\quad(180,181),\quad(368,369).
```

Thus $`A_6\gt 0,\space D_q A_6\gt 0`$, where $`D_q`$ acts on the index $`m`$. For $`\ell\ge2`$, the term in (5) consisting of $`q^m`$ times a linear polynomial vanishes and $`2^m`$ times a linear polynomial gives a positive contribution. Put $`h=q-1`$. Then

```math
\begin{aligned}
 D_q^\ell A_6\ge{}&
 (4c/q)(2q)^6 q^\ell-9\cdot3^6(3-q)^\ell
 -(c^2/q)(q^2)^6(qh)^\ell\\
 &-h^\ell\left(\tfrac{419}4+31\ell/h+2\ell(\ell-1)/h^2\right).
\end{aligned} \qquad\text{(6)}
```

The bracket comes from the ordinary differences of $`2m^2+5m+11/4`$ at 6, namely $`419/4,31,4`$. At $`\ell=2`$ the right side exceeds 100. After division by $`q^\ell`$ the first positive term is constant and the moduli of the two negative exponential terms decrease strictly. The last bracket expands as a quadratic in $`\ell`$ with all coefficients positive. Its successive ratio is therefore at most $`(1+1/\ell)^2\le9/4`$ and $`(9/4)h/q\lt 1`$. Hence (6) stays positive. By the exponential difference expansion, $`A_m\gt 0`$ for $`m\ge6`$. The initial values above complete the proof.

### 3. Second layer, $`p=3`$

Take $`\eta=3/4`$, $`q=11/8\lt 7/5=\gamma`$ and

```math
(r_1,\ldots,r_6)=(1/10,\space 2/3,\space 2,\space 17/4,\space 8,\space 14),\qquad
 r_k=24q^{k-7}\quad(k\ge7). \qquad\text{(7)}
```

These weight ratios satisfy $`r_k/r_{k-1}\ge4/3`$. Write

```math
s_m=\frac{(x_m-r_m)r_{m-1}}{y_m}\quad(m\ge2),\qquad
 t_m=\frac{z_m}{y_m r_{m-2}}\quad(m\ge3).
```

We shall prove

```math
0\lt s_m\lt \tfrac34,\qquad 0\lt t_m\lt 1,\qquad s_m+\tfrac34 t_m\lt 1,\qquad
 s_m+t_m\lt 1\quad(m\ge9). \qquad\text{(8)}
```

The first three inequalities hold throughout their respective domains. Only the last requires $`m\ge9`$. The inequality $`t_m\lt 1`$ gives exactly (4).

Divide $`S_{m,j}`$ by $`y_m w_{m-2}`$. For $`m-j=2`$ the result is $`3/4-s_m`$, and for $`m-j=3`$ it is $`1-s_m-(3/4)t_m`$. For $`m-j\ge4`$ the first four terms sum to $`1-s_m-t_m`$. The rest start with a positive term and can be paired using (4), so (8) will cover every case with $`m\ge9`$.

#### Initial scalar values

To handle $`m\le8`$ and $`m-j\ge4`$, put

```math
u_m=\frac{X(m,4)}{y_m r_{m-2} r_{m-3}}\quad(m\ge4),\qquad
 v_m=\frac{X(m,5)}{X(m,4)r_{m-4}}\quad(m\ge5).
```

Substitution from (1) and (7) gives the following relaxed rational bounds. Here and below terminating decimals denote exact rational numbers.

```math
\begin{aligned}
 &s_2=19/30,\quad
     .47\lt t_m\lt .55,\quad 0\lt s_m,\quad s_m+t_m\lt 1.08 &&(3\le m\le8),\\
 &s_m+t_m\lt 1.06,\quad u_m\gt .09 &&(m=4,5),\\
 &u_m\gt .11 &&(m=6,7,8),\\
 &v_m\lt 1/5 &&(5\le m\le8).
\end{aligned} \qquad\text{(9)}
```

To facilitate hand calculations, for $`m=2,\ldots,8`$ the values of $`y_m`$ are $`1,21,161,813,3361,12421,42865`$, respectively. For $`m=3,\ldots,8`$ the values of $`z_m`$ are $`1,51,813,7631,53833,320107`$, respectively. By palindromicity, apart from $`X(8,4)=607009`$ these numbers together with $`x_m,1`$ give all required numerators and denominators. The identity $`X(8,4)=10\cdot53833+9\cdot7631`$ also follows directly from (1).

By (9), $`s_m\lt 1.08-.47\lt .75`$ and $`s_m+.75t_m\lt 1.08-.25\cdot.47\lt 1`$. If $`m-j=4`$ the fifth term is $`.75u_m`$. If $`m-j\ge5`$ the sum of the fifth and sixth terms is at least $`(1-v_m)u_m\gt .75u_m`$ and terms farther left are paired using (4). Thus for $`m-j\ge4`$ the normalized sum is at least $`1-s_m-t_m+.75u_m`$. For $`m=4,5`$ use $`1-1.06+.75\cdot.09\gt 0`$ and for $`m=6,7,8`$ use $`1-1.08+.75\cdot.11\gt 0`$. The comparison to the left uses only $`t_m\lt 1`$ and does not presuppose positivity of the total sum.

#### Uniform bounds for all $`m\ge9`$

Write $`l=m-9\ge0`$ and $`n=11+l`$, so $`(r_{m-2},r_{m-1},r_m)=(24,33,363/8)q^l`$. By (3) we have $`x_m\gt r_m`$ directly, since the sum of $`2n+1`$ and $`r_m`$ at $`l=0`$ is less than $`2^{11}`$ and thereafter each has successive ratio less than 2. Also

```math
y_m\ge 3^n\big(1-\tfrac{3n+2}{2}(2/3)^n\big)\gt .79\cdot3^n,\qquad
 s_m\lt \frac{33\cdot2^{11}}{.79\cdot3^{11}}(11/12)^l\lt .5.
```

The terms subtracted inside the parentheses decrease from $`n=11`$ onward. Thus it suffices to prove

```math
B_l=y_m-(x_m-r_m)r_{m-1}-z_m/r_{m-2}\gt 0 . \qquad\text{(10)}
```

This is exactly $`s_m+t_m\lt 1`$.

Take $`b=3/2`$. Direct substitution from (3) and (7) gives the integer parts of $`B_0,\ldots,B_4`$ as

```math
5192,\qquad 16781,\qquad 52697,\qquad 175936,\qquad 634230 .
```

Even allowing an upward error of less than 1 in each value, the binomial expansion gives lower bounds for $`D_b^k B_0`$ at $`k=0,\ldots,4`$ strictly exceeding $`5100,8900,14000,34000,89000`$, respectively. It remains to estimate only $`k\ge5`$.

Substituting (3) in (10), still with $`n=11+l`$, we obtain

```math
\begin{aligned}
 B_l={}&3^{11}3^l-\frac{4^{11}}{24}(32/11)^l
       -33\cdot2^{11}(11/4)^l-(35+3l)2^{10}2^l\\
 &+\frac{3^{10}}{24}(47+4l)(24/11)^l+\frac{33\cdot363}{8}(121/64)^l+E_l,\\
 E_l={}&2n^2+33(2n+1)(11/8)^l
   -\frac{2^8}{24}(9n^2+3n)(16/11)^l
   +\tfrac1{36}n(n-1)(2n-1)(8/11)^l .
\end{aligned} \qquad\text{(11)}
```

The first two terms on the second line are positive under $`D_b^k`$. To control $`E_l`$, for a polynomial $`P(l)`$ and $`0\lt \lambda\le b`$ use

```math
D_b^k[P(l)\lambda^l]_{l=0}
 =\sum_{i=0}^k\binom ki(\lambda-b)^{k-i}\lambda^i D_1^i P(0).
```

Hence its modulus is at most $`b^k\max_i|D_1^iP(0)|`$. For all four terms of $`E_l`$ the maxima occur at $`i=0`$ and are $`242,759,11968,2310/36`$, respectively. Their sum is less than $`.074\cdot3^{11}`$. Thus

```math
\frac{D_b^k B_0}{3^{11}b^k}\ge
 1-(31/33)^k-.382(5/6)^k-.006(35+12k)3^{-k}-.074 .
```

At $`k=5`$ the right side exceeds $`.038`$ and increases thereafter. Hence (10) holds for all $`l\ge0`$. This proves (8) and by (2) establishes the strict sign for the second layer.

The argument requires only the coefficients of seven small rows with $`m\le8`$ and two fixed-length sets of initial scalar differences. The text gives direct formulas for all rational comparisons. No candidate vectors need to be generated as a function of $`j`$, the number of rows or the order of the minor.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](09-tail.md)
