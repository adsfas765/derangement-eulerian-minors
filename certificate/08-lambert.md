**The eight-layer certificate route** / 8 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](07-regions.md) / [Next](09-poles.md)

## Appendix D. Lambert peaks and variable truncation

This appendix proves the far-end lemma used in the sign argument. The main proof supplies the angles, derivative estimates for the conformal map and the positive mass formula in the half-plane. The argument adapts the peak method and the estimates for opposite signs from the Eulerian case. We derive the series, shifts and constants anew for the derangement matrix. All terminating decimals below denote exact rational numbers.

### 1. Hypotheses and conclusion

Let $`D_n(v)`$ denote the derangement polynomials, which satisfy

```math
\sum_{n\ge0} D_n(v)z^n/n!=\frac{(1-v)e^{-vz}}{1-v e^{(1-v)z}},
 \qquad X_m(v)=D_{m+2}(v)/v .
```

Take integers $`p\ge10,\space K\ge1,\space N=p+K`$ and coefficients $`a_m\ge0`$ for $`m\ge N-2`$, with at least one positive, satisfying
$`\log a_m\le-\tfrac12 c m^2+O(m\log(m+2))`$, where $`c\gt 1/p`$ and $`\log0=-\infty`$. Set

```math
\begin{aligned}
 F(u)&=\sum a_m u^{m+2},&G(u)&=\sum a_m (m+2)!u^{m+3},\\
 R(v)&=\sum(-1)^m a_m X_m(v),&
 C(v)&=\tfrac12(-1)^{p+1}v^2R(-v).
 \end{aligned}
```

Throughout, the sums range over $`m\ge N-2`$. Take

```math
\Pi(t)=\prod_{i=1}^J\frac{\rho_i-t}{1+\rho_i},\quad
 \rho_i\ge0,\quad 0\le J\le K-1 .
```

Using the exterior coordinates $`\xi(x)=\log(1+e^x)-\tfrac12\log(x^2+\pi^2)`$ and $`A(\lambda),B(x)`$ from the main argument, put

```math
r=e^{-A(\lambda)},\quad t=e^{-B(x)},\qquad
 \mu_i=\frac{r}{r+\rho_i},\quad b_{\ast}(\lambda)=p+\sum_i\mu_i .
```

We require $`A,B`$ to be strictly increasing onto the real line, $`A'\gt 0`$, the asymptotics $`A(\lambda)\sim \lambda^2/2`$ and $`B(x)\sim x^2/2`$ at positive infinity, and the local coordinate bounds (2) below. Write

```math
\omega(r)=e^{-\lambda}-r\ge0,\qquad
 D_0(\lambda)=r^p\Pi(-r)G(e^\lambda),\qquad
 D(\lambda)=e^{\omega(r)}D_0(\lambda).
```

Assume that the main argument has established $`0\lt L\lt \infty`$ and $`\int_{\mathbb R}D(\lambda)A'(\lambda)\thinspace d\lambda\le L`$. Most of this appendix uses only the smaller quantity $`D_0`$, avoiding differentiation of $`\omega`$.

**Truncation lemma.** If $`\Pi(t)C(e^x)\le0`$ for all real $`x`$, then

```math
\boxed{\quad\lambda\ge4b_{\ast}(\lambda)\space \Longrightarrow\
 D(\lambda)\le L e^{-\lambda/4}.\quad} \qquad\text{(1)}
```

No restriction relates the sizes of $`K,J`$ and $`p`$ here. Section 6 gives a version with a positive term for fixed $`K`$ and specifies its normalization.

### 2. Bounds for large coordinates and tangents

For $`x\ge20`$ we use

```math
x+3/x\le A'(\xi(x))\le x+4/x,\qquad
 |A''(\xi(x))|\le1.4,\qquad
 |B(x)-A(\xi(x))|\le5/x . \qquad\text{(2)}
```

For $`x\ge30`$ we have $`|A''|\le1.3`$. These follow directly from (1) of Appendix A. Indeed, for $`v=\pi/x`$ use
$`v-v^3/3\le\arctan v\le v-v^3/3+v^5/5`$ to obtain $`x+3.2/x\le\pi/\arctan v\le x+3.4/x`$. Then use the lower error $`.003v^2`$, the upper error $`v^2/8`$, $`1.2+.9v`$ and $`\pi\tan(.4v)\le5/x`$.

For $`s\ge25`$ and $`x=\xi^{-1}(s)`$ we have

```math
s+\log s\le x\le s+\log s+.2,\qquad
 A'(s)\le s+\log s+.4,\qquad 0\lt \xi'(x)\lt 1. \qquad\text{(3)}
```

Indeed, for $`x\ge20`$ we have $`0\lt x-\log x-\xi(x)\le5/x^2`$. To check the proposed upper bound it suffices that $`(\log s+.2)/s+5/s^2\lt .2`$. The strict lower bound above follows from $`\frac12\log(1+\pi^2/x^2)\gt \log(1+e^{-x})`$. For $`s\ge29`$ we also have $`A'(s)\le1.13s`$. For $`s\ge40`$ replace $`.2`$ by $`.15`$ in the upper bound to obtain $`A'(s)\le s+\log s+.3`$.

Put $`\Psi(v)=pv-\log\Pi(-e^{-v})`$. Then $`\Psi'(A(\lambda))=b_{\ast}(\lambda)`$ and $`\Psi''(A(\lambda))=-\sum_i\mu_i(1-\mu_i)`$. For real $`\lambda,\nu`$ set

```math
Q=\Psi(A(\lambda))+b_{\ast}(\lambda)(A(\nu)-A(\lambda))-\Psi(A(\nu))\ge0 .
```

We have

```math
D_0(\lambda)\le b_{\ast}(\lambda)L,\qquad
 D_0(\nu)e^{-Q}\le 2 b_{\ast}(\lambda)L . \qquad\text{(4)}
```

For the first estimate integrate $`D_0(\nu)\ge D_0(\lambda)\exp[-b_{\ast}(\lambda)(A(\nu)-A(\lambda))]`$ over $`\nu\ge\lambda`$. For the second, if $`\nu\ge\lambda`$ use the fact that $`b_{\ast}`$ is nonincreasing. Otherwise write $`z=\mu_i(\lambda)\le v=\mu_i(\nu)`$ for each root. If $`z=v=1`$, this root contributes zero to $`Q`$. For every other root the contribution is

```math
\int_z^v\frac{u-z}{u(1-u)}\thinspace du\ge\frac{(v-z)^2}{2v}.
```

If $`v\gt 2z`$ this contribution is at least $`v/8`$. Summing yields $`b_{\ast}(\nu)\le2b_{\ast}(\lambda)+8Q`$, and $`2b_{\ast}(\lambda)\ge8`$ now gives (4).

### 3. A series identity for derangements and the peak

For $`|v|\lt 1`$ expand the exponential generating function to get

```math
D_n(v)=(1-v)\sum_{l\ge0}v^l\big(l(1-v)-v\big)^n .
```

The original generating function is invariant under $`(v,z)\mapsto(1/v,vz)`$, so $`X_m(v)=v^m X_m(1/v)`$. Take $`u\gt 2,\space x=\log(u-1)`$. Substitute $`v=1/(1-u)`$ above and use palindromicity to obtain

```math
(-1)^m X_m(1-u)=
 -\frac{u}{(u-1)^2}\sum_{l\ge0}(-1)^l e^{-lx}(lu+1)^{m+2}.
```

Summing over $`m`$ gives

```math
\boxed{\quad
 \sum_{l\ge0}(-1)^{l+1}e^{-lx}F(lu+1)
       =\frac{(u-1)^2}{u}R(1-u).\quad} \qquad\text{(5)}
```

For each fixed $`u\gt 2`$ take $`\varepsilon=x/(2u)`$ and use
$`(lu+1)^n\le n!\varepsilon^{-n}\exp(\varepsilon(lu+1))`$ to justify interchange by absolute convergence. Equation (5) includes the $`l=0`$ term $`-F(1)`$, and the shift is plus one.

Let $`\lambda_0=2.9 b_{\ast}(\lambda_0)`$. Monotonicity and $`p\le b_{\ast}\le p+J`$ give existence and uniqueness of this real number. Write $`b_0=b_{\ast}(\lambda_0)`$ and $`\theta=.9p`$. We will show that

```math
D_0(\lambda)\le2 b_0 L e^{-\theta(\lambda-\lambda_0)}
                      \quad(\lambda\ge\lambda_0). \qquad\text{(6)}
```

Otherwise $`D_0(\lambda)e^{\theta(\lambda-\lambda_0)}`$ attains its maximum on $`[\lambda_0,\infty)`$ at some $`\lambda\gt \lambda_0`$, with value greater than $`2b_0L`$. At the left endpoint use (4). At positive infinity we have $`A(\lambda)\sim\lambda^2/2`$. In the Gaussian coefficient bound use any $`1/p\lt c'\lt c`$ to absorb the factorial and error terms and complete the square to get $`\log G(e^\lambda)\le\lambda^2/(2c')+O(\lambda+1)`$. Hence the exponentially weighted function still tends to zero.

From now on $`b_{\ast}=b_{\ast}(\lambda)`$ and $`\lambda\gt 2.9 b_{\ast}\ge29`$. Take a random integer $`M=m+2`$ with probabilities

```math
{\mathbb P}_\lambda(M=m+2)=
        a_m(m+2)!\thinspace  e^{(m+3)\lambda}/G(e^\lambda).
```

At the peak the first and second logarithmic derivatives give

```math
b={\mathbb E}_\lambda M=b_{\ast}A'(\lambda)-1-\theta,\qquad
 0\le\mathrm{Var}_\lambda M\le
 b_{\ast}A''(\lambda)-A'(\lambda)^2\sum_i\mu_i(1-\mu_i).
```

Let $`a=p+\#\lbrace i:\mu_i\gt 1/2\rbrace`$, so $`p\le a\le p+J\le N-1`$. By (2) and (3),

```math
\begin{aligned}
 \mathrm{Var}_\lambda M&\le1.4 b_{\ast},&
 |a-b_{\ast}|&\le\sum_i\min(\mu_i,1-\mu_i)\le 2.8 b_{\ast}/\lambda^2\lt .034,\\
 |b_{\ast}/a-1|&\le2.82/\lambda^2,&
 a&\le.347\lambda,\qquad b_{\ast}/a\lt 1.004,\\
 b/b_{\ast}&\ge\lambda+\log\lambda-1\ge\lambda+2.36,&
 b/a^2&\ge2.9+2/a. \qquad\text{(7)}
 \end{aligned}
```

For the last estimate first use $`b_{\ast}/a\ge1-2.82/\lambda^2`$ to get the lower bound $`2.9(1-2.82/\lambda^2)^2+(1-2.82/\lambda^2)2.36/a`$. Then use $`a\le.347\lambda`$ and $`\lambda\ge29`$ to absorb the losses.

Take $`x_0=\xi^{-1}(\lambda)`$ and $`z=b/a-x_0`$. We have

```math
z=(b_{\ast}/a-1)A'(\lambda)+(A'(\lambda)-x_0)-(1+\theta)/a,\qquad
 -.9-1.2/a\le z\le .25 .
```

The first term has modulus at most $`2.82\cdot1.13/\lambda`$. The second lies between $`3/x_0`$ and $`4/x_0`$, with $`\lambda\lt x_0\le1.13\lambda`$. Let $`u=b e^\lambda/a\gt 2`$ and $`x=\log(u-1)`$. By $`x_0\gt 32`$ and

```math
x-x_0=\log(1+z/x_0)-(x_0-\log x_0-\lambda)+\log(1-1/u)
```

we obtain $`|x-x_0|\le1.3/x_0`$ since the absolute values of the three terms are at most $`1.02/(x_0-1.02),\thinspace 5/x_0^2,\thinspace 2/u`$, respectively. Also $`x-x_0\le z/x_0`$, so

```math
-1.04\le s:=b/a-x\le.35,\qquad |B(x)-A(\lambda)|\lt 1.5 . \qquad\text{(8)}
```

For the last estimate (2) and $`\xi'\le1`$ give the upper bound $`5/31+(x_0+.1+4/31)1.3/x_0`$. Since $`.034 e^{1.5}\lt 1-.034`$, by (7) each root lies strictly on the same side of both $`e^{-B(x)}`$ and $`e^{-A(\lambda)}`$. Thus

```math
\mathrm{sgn}\Pi(e^{-B(x)})=(-1)^{a-p}.
```

The sign hypothesis of the truncation lemma now gives $`(-1)^aR(1-u)\ge0`$. We deduce the opposite strict inequality from (5) below.

### 4. A Poisson comparison with a shift

Write $`P_j(y)=e^{-y}y^j/j!`$ and $`P_{\ast}=\max_{j\ge0}P_j(b)=P_{\lfloor b\rfloor}(b)`$. Then

```math
1-\frac{(|j-b|+1)^2}{2b}\le P_j(b)/P_{\ast}\le1.
```

Multiply the successive ratios from the mode to $`j`$. Each step to the right incurs a loss $`1-b/k\le(k-b)/b`$ and each step to the left a loss $`1-k/b=(b-k)/b`$. Sum these bounds as an arithmetic progression. By (7) and the Cauchy inequality,

```math
{\mathbb E}_\lambda P_M(b)/P_{\ast}
   \ge1-\frac{(\sqrt{1.4b_{\ast}}+1)^2}{2b}\gt .96 .
```

For any $`\delta\ge0`$ we have $`P_j(b+\delta)=\sum_{h=0}^jP_{j-h}(b)P_h(\delta)\le P_{\ast}`$, interpreted by continuity at $`\delta=0`$. This convolution bound prevents amplification of the shift by the unbounded index $`M`$.

For real $`\nu`$ and $`y\gt 0`$ the distribution defined above gives

```math
F(y e^\nu)=e^{y-\nu}G(e^\nu){\mathbb E}_\nu P_M(y).
```

Put $`l\ge1,\space h=l-a,\space v=l/a,\space \nu=\lambda+\log v,\space \delta=a e^{-\lambda}/l`$, so $`lu+1=(b+\delta)e^\nu`$. Using $`F(au+1)\ge F(au)`$ in the denominator yields

```math
\frac{F(lu+1)}{F(au+1)}\le
 \frac{e^\delta}{.96\thinspace v}\frac{G(e^\nu)}{G(e^\lambda)},
 \qquad e^\delta\le\exp(.347\lambda e^{-\lambda})\lt 1.001 . \qquad\text{(9)}
```

The choice of the peak gives $`D_0(\nu)e^{-Q}/D_0(\lambda)\le v^{-\theta}`$. Indeed, for $`\nu\ge\lambda_0`$ use $`Q\ge0`$ and maximality. For $`\nu\lt \lambda_0`$, by (4) the numerator is at most $`2b_{\ast}L\le2b_0 L`$ while the denominator exceeds $`2b_0L e^{-\theta(\lambda-\lambda_0)}`$. Equivalently,

```math
\frac{G(e^\nu)}{G(e^\lambda)}
 \le\exp\lbrace b_{\ast}(A(\nu)-A(\lambda))-\theta\log v\rbrace .
```

Since $`\nu\ge\lambda-\log(.347\lambda)\gt 25`$, (2) applies throughout the interval. Combine the linear term of $`A`$ with $`-(1+\theta)\log v`$ and use $`b=b_{\ast}A'(\lambda)-1-\theta`$ to get

```math
\frac{e^{-lx}F(lu+1)}{e^{-ax}F(au+1)}
 \le\frac{1.001}{.96}\exp(-T_h+s h),\qquad
 T_h=b(v-1-\log v)-.7 b_{\ast}\log^2 v . \qquad\text{(10)}
```

**The two adjacent terms.** Write $`q=1/a\le.1`$. Then

```math
\begin{aligned}
 -q-\log(1-q)&\ge q^2/2+q^3/3,&-\log(1-q)&\le q/(1-q),\\
 q-\log(1+q)&\ge q^2/2-q^3/3,& \log(1+q)&\le q .
 \end{aligned}
```

Thus by (7),

```math
\begin{aligned}
 T_{-1}&\ge(2.9+2q)(1/2+q/3)-.7\cdot1.004(10/9)^2q\ge1.45,\\
 T_1&\ge(2.9+2q)(1/2-q/3)-.7\cdot1.004 q\ge1.37 .
 \end{aligned}
```

The function $`e^{-1.45-s}+e^{-1.37+s}`$ is convex in $`s`$ and is less than $`.754`$ at both endpoints in (8), so the sum of the two adjacent exponentials is less than $`.754`$.

**Remaining terms of opposite sign.** For $`v\ge1/a`$ we have

```math
\log^2v\le(2+\log a)(v-1-\log v).
```

For $`v\ge1`$ use the quadratic lower bound on the exponential. Otherwise, with $`w=-\log v\in[0,\log a]`$, we have $`(2+w)(w+e^{-w}-1)-w^2=w-2+(w+2)e^{-w}\ge0`$ since the derivative is nonnegative. Moreover $`.7(2+\log(.347\lambda))/(\lambda+2.36)\lt .1`$ holds at $`\lambda=29`$ and the left side decreases thereafter. Using $`v-1-\log v\ge(v-1)^2/(2\max(1,v))`$ gives

```math
T_h\ge1.305 h^2/(1+|h|/a).
```

If $`|h|\ge3`$, then $`T_h-s h\ge1.8 |h|`$ since $`a\ge10,\space |s|\le1.04`$. Thus the sum of the exponentials over both tails is at most $`2e^{-5.4}/(1-e^{-1.8})\lt .011`$. The terms of opposite sign have odd $`h`$, so the terms $`|h|=2`$ are unnecessary.

For the remaining $`l=0`$ term use the order of vanishing of $`F`$ at zero and $`N\ge a+1`$ directly to obtain

```math
e^{ax}\frac{F(1)}{F(au+1)}
 \le (u-1)^a(au)^{-N}\le u^{-1}\lt .001 .
```

The sum of the moduli of the terms of opposite sign, relative to the main term, is less than $`1.001(.754+.011)/.96+.001\lt .81`$. Even discarding all remaining terms of the same sign, we have

```math
(-1)^a\frac{(u-1)^2}{u}R(1-u)\le-.19 e^{-a x} F(au+1)\lt 0. \qquad\text{(11)}
```

This contradicts the sign at the end of Section 3 and proves (6). The quantitative estimates from the choice of the peak through (11) do not require the sign hypothesis.

### 5. From a fixed to a variable threshold

Suppose $`\lambda\ge4 b_{\ast}(\lambda)`$, so $`\lambda\ge40`$ and $`\lambda\gt \lambda_0`$. We will prove $`D_0(\lambda)\le L e^{-\lambda/4-1}`$. If $`\lambda-\lambda_0\ge.04\lambda`$, (6) gives

```math
D_0(\lambda)/L\le .69\lambda e^{-.36\lambda}\le e^{-\lambda/4-1}.
```

Indeed $`2/2.9\lt .69`$, and $`\log(.69\lambda)+1\lt .11\lambda`$ holds at 40 with increasing margin thereafter.

Otherwise $`\lambda_0\gt .96\lambda`$, hence $`b_0\gt .331\lambda`$. Write $`m(s)=(d/ds)\log G(e^s)`$. This function is nondecreasing, and $`(\log D_0)'(s)=m(s)-b_{\ast}(s)A'(s)`$. If

```math
m(\lambda)\gt b_{\ast}(\lambda)A'(\lambda)+.5\lambda,
```

then for $`0\le v\le1.5`$ we have $`(\log D_0)'(\lambda+v)\ge.5\lambda-.325\lambda v`$ since $`b_{\ast}`$ is nonincreasing and (2) gives $`|A''|\le1.3`$. Integration yields an increase of at least $`.384\lambda`$. By (4),

```math
D_0(\lambda)/L\le(\lambda/4)e^{-.384\lambda}\le e^{-\lambda/4-1}.
```

It remains to consider

```math
m(\lambda)\le .25\lambda(\lambda+\log\lambda)+.575\lambda,
```

where we used the improvement of (3) for $`\lambda\ge40`$. Set $`s_0=\lambda_0-.12\lambda\gt .84\lambda`$. Apply (4) at $`\lambda_0`$ as the point of tangency, evaluating at $`s_0`$, and use the monotonicity of $`m`$ to obtain

```math
D_0(\lambda_0)\le2 b_0 L
 \exp\big\lbrace .12\lambda m(\lambda)-b_0(A(\lambda_0)-A(s_0))\big\rbrace .
```

Since $`A'(s)\ge s+\log s`$,

```math
A(\lambda_0)-A(s_0)\ge.12\lambda\big(.90\lambda+\log(.84\lambda)\big).
```

The exponent is therefore at most $`-.12\cdot.039\lambda^3`$. Here

```math
.331\cdot.9-.25+
 \frac{.081\log\lambda+.331\log(.84)-.575}{\lambda}\gt .039
```

holds at 40. The fraction increases while its numerator is negative, and the inequality is immediate when the numerator is nonnegative. On $`[\lambda_0,\lambda]`$,

```math
(\log D_0)'(s)\le.5\lambda+
 b_{\ast}(\lambda)(A'(\lambda)-A'(s))
 \le .5\lambda+.325\lambda(\lambda-s).
```

Integration gives an increase of at most $`.02\lambda^2+.1625\cdot.04^2\lambda^3`$. Thus

```math
D_0(\lambda)/L\le.69\lambda e^{-.0039\lambda^3}\le e^{-\lambda/4-1}.
```

Finally $`0\le\omega(r)\le e^{-\lambda}\lt 1`$ gives (1).

### 6. Returning to fixed degree after removing the leading term

Suppose in addition that $`\deg R\le K-1`$ and $`c_K=[v^{K+1}]C(v)\gt 0`$. Take a new multiplier satisfying
$`\Pi(t)(C(e^x)-c_K e^{(K+1)x})\le0`$. Recompute $`L`$ for this multiplier, still assuming the integral bound of Section 1. If $`p\ge\max(10,K)`$ and $`L\ge c_K`$, then (6) and (1) continue to hold. This is the only point at which we restrict the relative sizes of $`p,K`$. If (6) fails, at the same peak the sign of the multiplier gives

```math
(-1)^aR(1-u)\ge-2c_K e^{(K-1)x}.
```

Combining this with (11) yields

```math
.19 e^{-a x}F(au)\le 2 c_K e^{Kx}.
```

But $`F(au)\ge .96 e^{b-\lambda}G(e^\lambda)/(4b+4)`$ since a Poisson random variable with mean $`b`$ has at least half its mass in $`[0,2b]`$ and hence mass at least $`1/(4b+4)`$ at its mode. The relation $`r+\omega(r)=e^{-\lambda}`$ gives $`A(1)\ge1`$. Write $`s=\xi(z)\ge1`$. Then $`z\gt 0`$ and $`z\ge s+\log(\pi/2)`$. By (1) of Appendix A, $`A'(s)\ge z-.003\pi^2\gt s`$, hence $`A(\lambda)\ge(\lambda^2+1)/2`$. Also $`\Pi(-e^{-A(\lambda)})\le1`$ and $`D_0(\lambda)\gt 2p c_K e^{-.9p\lambda}`$, so

```math
\frac{.19 e^{-ax}F(au)}{2 c_K e^{Kx}}\gt 
 .19\cdot.96p\thinspace \frac{e^b}{4b+4}
 \exp\big(p A(\lambda)-.9p\lambda-\lambda-(a+K)x\big).
```

Here $`b\ge N\ge11`$, so $`e^b\ge 1+b+b^2/2\gt 4b+4`$. Also $`.19\cdot.96p\gt 1`$, and the estimates $`x_0\le1.13\lambda`$ and $`|x-x_0|\le1.3/x_0`$ in Section 3 give $`x\lt 2\lambda`$. Since $`a+K\le3p`$ and $`\lambda\ge2.9p`$, the exponent is at least $`p\lambda(\lambda/2-7)\gt 0`$, a contradiction.

Suppose that together the two sets of error estimates in the main argument give a constant independent of $`p`$, say $`c_0\gt 0`$, satisfying

```math
c_0 L\le 2 c_K\int_{\mathbb R}|\Pi(t)|t^p e^t e^{(K+1)x}\thinspace dB(x)
 \quad(L\ge c_K),
```

and that the inverse map bounds $`X=-x\ge t-1.98-\log(t+2)`$ for $`x\le0`$ and $`\omega(r)\le1.98+\log(r+2)`$ hold. Then for each fixed $`0\lt R_0\lt K`$ we have

```math
F(R_0)/c_K=O_{K,R_0}\big(p^{4K+2}(R_0/K)^p\big)\longrightarrow0 .
```

Indeed, for $`x\ge0`$ use $`B(x)\sim x^2/2`$ and $`\sup t e^{(K+1)x}\lt \infty`$ to bound the contribution by a constant times a fixed base raised to the power $`p`$. For $`x\le0`$ the estimate $`|\Pi(t)|\le(1+t)^{K-1}`$ gives the upper bound

```math
e^{1.98(K+1)}
 \int_0^\infty(1+t)^{K-1}(2+t)^{K+1}t^{p-1}e^{-Kt}\thinspace dt
 \le C_K p^{2K}\Gamma(p)K^{-p}.
```

Combining this with the case $`L\lt c_K`$ gives $`L\le C'_K c_K p^{2K}\Gamma(p)K^{-p}`$. Take $`a_0=p/R_0=e^{-\lambda}`$. Then $`a_0=r+\omega(r)`$, and for all sufficiently large $`p`$ we have $`r\ge a_0/2\ge1`$ and
$`p\log(a_0/r)\le2R_0\omega(r)\le2K\log p+O_{K,R_0}(1)`$. Using (4), $`\Pi(-r)\ge1`$ and $`(a_0R_0)^j/j!\le e^p`$ gives

```math
F(R_0)\le a_0 e^p G(1/a_0)\le a_0 e^p(p+K)L r^{-p}.
```

Substitute the bounds on $`L`$ and $`r`$ and apply $`\Gamma(p)\le C p^{p-1/2}e^{-p}`$ to obtain the stated estimate.

### 7. Rational checks

Run the following command from the repository root. The program checks the scalar estimates used here and several derangement identities in small degrees. The geometric and integral hypotheses require separate verification.

~~~
python -I -B -S checks/C/check_lambert.py
~~~

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](07-regions.md) / [Next](09-poles.md)
