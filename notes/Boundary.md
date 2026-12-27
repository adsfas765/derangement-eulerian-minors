**Additional results and checks** / 6 of 6 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Handoff.md)

# Monotonicity in the order of the negative-bank Gamma kernel and an explicit positive margin

**Scope.** Provisional addition after the main review. Neither manuscript needs this extension. The scalar checks do not verify the argument for all real orders.

This supplementary argument treats the delicate case of order two. It avoids a further split at $`R=1.4`$ and extends the estimate to real orders. The main Gamma argument only needs integer orders $`n\ge6`$ and is independent of this supplement.

## 1. The boundary value

Take $`0\lt R\le\pi/2`$ and $`w=-R`$. Let $`z=x-iB`$ denote the inverse on the branch specified in the main manuscript. Thus $`q=z-R`$ satisfies

```math
q-\log q=-R-\log R-i\pi,\qquad -\pi\lt \arg q\lt 0 .
```

If $`\arg q=-\theta`$, then $`B=\pi+\theta`$ and $`q=B(\cot\theta-i)`$. The left side of the real-part equation is

```math
B\cot\theta-\log(B/\sin\theta).
```

As $`\theta`$ increases from $`0`$ to $`\pi`$, this expression decreases from positive infinity to negative infinity, with derivative $`-(B\cot\theta-1)^2/B-B`$. Thus the solution on this branch exists and is unique. In particular,

```math
\pi\lt B\lt 2\pi,\qquad R^2e^{2x}=(x-R)^2+B^2,\qquad
B=\frac{3\pi}{2}-\arctan\frac{x-R}{B}.
 \qquad\text{(1)}
```

The real-part equation immediately gives $`x=\log(|q|/R)\ge\log(B/R)\gt \log(\pi/R)\gt 0`$. Write $`\lambda=-2\pi i/z`$ and $`a=\Re\lambda=2\pi B/(x^2+B^2)\gt 0`$.

For real $`\nu\gt 0`$ take $`p_\nu(u)=u^{\nu-1}e^{-u}/\Gamma(\nu)`$. We consider only the boundary value obtained by passing above $`u=R`$ along the real axis,

```math
T_\nu(-R)=\mathrm{PV}\int_0^\infty
 \frac{p_\nu(u)}{1-e^{-\lambda(u-R)}}\thinspace du+\frac z2p_\nu(R).
 \qquad\text{(2)}
```

Near the positive real axis use the branch of $`u^{\nu-1}`$ that is positive on that axis. The kernel has residue at $`R`$ equal to $`1/\lambda`$. The upper semicircle traversed from left to right is clockwise and contributes $`-i\pi/\lambda=z/2`$. This accounts for the plus sign in (2). We make no termwise use of the divergent complex-phase series on the negative bank.

**Proposition.** For fixed $`R`$ the normalized quantity

```math
\Phi_\nu(R)=\frac{\Re T_\nu(-R)-1/2}{p_\nu(R)}
```

is continuous and strictly increasing on $`\nu\gt 0`$. Moreover,

```math
\boxed{\quad \Re T_\nu(-R)\gt \frac12+\frac{p_\nu(R)}{100}
\qquad(0\lt R\le\pi/2,\space \nu\ge2).\quad}
 \qquad\text{(3)}
```

The margin is relative to $`p_\nu(R)`$. This gives no uniform positive additive constant independent of $`\nu,R`$.

## 2. Reduction to order two

Put

```math
K(v)=\Re\left(\frac1{1-e^{-\lambda v}}-\frac12\right)
=\frac{\sinh(av)}{2(\cosh(av)-\cos(v\Im\lambda))}.
```

This function is odd, positive for $`v\gt 0`$, of order $`O(1/|v|)`$ near zero and bounded outside any neighborhood of zero. By $`\int_0^\infty p_\nu=1`$ and (2),

```math
\Phi_\nu(R)=\frac x2+
 \mathrm{PV}\int_0^\infty K(u-R)e^{R-u}(u/R)^{\nu-1}\thinspace du.
```

For $`\nu\gt \mu\gt 0`$ subtraction cancels the half-residue and gives an ordinary absolutely convergent integral,

```math
\Phi_\nu(R)-\Phi_\mu(R)=
 \int_0^\infty K(u-R)e^{R-u}
 \big((u/R)^{\nu-1}-(u/R)^{\mu-1}\big)\thinspace du\gt 0 .
 \qquad\text{(4)}
```

The two sign-changing factors are both negative for $`u\lt R`$ and both positive for $`u\gt R`$. The bracket vanishes to first order at $`R`$. On any compact interval of positive orders, the power corresponding to the least order dominates near zero. Exponential decay controls the tail, and a uniformly bounded first derivative controls the bracket near $`R`$. Thus (4) also gives continuity. It remains to prove $`\Phi_2(R)\gt 1/100`$.

## 3. Negative and positive contributions at order two

Let $`L=e^R(\Re T_2(-R)-1/2)=R\Phi_2(R)`$. Pairing $`R-v`$ with $`R+v`$ gives

```math
L=\frac{Rx}{2}+
 2\int_0^R K(v)(v\cosh v-R\sinh v)\thinspace dv+
 e^R\int_{2R}^\infty K(u-R)u e^{-u}\thinspace du .
 \qquad\text{(5)}
```

When $`R\le1`$ we have $`v\cosh v-\sinh v\gt 0`$ for positive $`v`$, since the expression has derivative $`v\sinh v\gt 0`$ and vanishes at zero. In this case $`\Phi_2\gt x/2\gt 1/2`$.

Now suppose $`1\lt R\le\pi/2`$. We first prove three coarse bounds on the slightly larger range $`1\le R\le\pi/2`$,

```math
\frac{21}{20}\lt x\lt \frac53,\qquad \pi\lt B\lt 5,\qquad \frac98\lt a\lt 2 .
 \qquad\text{(6)}
```

If $`x\le21/20`$, equation (1) gives $`B\gt 3\pi/2-1/60`$. But $`R\thinspace e^x\lt (11/7)(29/10)\lt 3\pi/2-1/60`$, contradicting $`R\thinspace e^x\ge B`$. Hence
$`B\lt 3\pi/2+(11/7-21/20)/\pi\lt 5`$.
If $`x\ge5/3\gt R`$, then $`e^{2x}\le R^2e^{2x}\lt x^2+25`$. This is impossible because $`e^{10/3}\gt 25+25/9`$ and $`e^{2x}-x^2`$ is increasing thereafter. Finally, $`B\gt x`$, so $`B/(B^2+x^2)`$ decreases as $`B`$ increases. Thus

```math
\frac98\lt \frac{2(3.14)\cdot5}{25+25/9}\lt a\lt 2\pi/B\lt 2 .
```

For $`v\gt 0`$ we have

```math
\tfrac12\tanh(av/2)\le K(v)\le\tfrac12\coth(av/2)
 \le\frac1{av}+\frac{av}{12}.
 \qquad\text{(7)}
```

The first two inequalities use the cosine bounds $`-1,1`$. The last is equivalent to $`(1+t^2/3)\sinh t-t\cosh t\ge0`$, where $`t=av/2`$. The left side has derivative $`t(t\cosh t-\sinh t)/3\ge0`$. For $`0\lt v\le R`$, since $`(av)^2\lt \pi^2\lt 12`$, the final upper bound decreases in $`a`$ and we may use $`a_0=9/8`$ throughout.

**Negative contribution.** In the series

```math
R\sinh v-v\cosh v=\sum_{j\ge0}(R-2j-1)\frac{v^{2j+1}}{(2j+1)!}
```

every term starting with the cubic is negative. Set $`y^2=6(R-1)/(3-R)\lt 12/5`$. The positive part is therefore at most $`(R-1)v(1-v^2/y^2)_+`$. Denote by $`D`$ the possible loss from the paired integral in (5). Use (7) to apply this estimate first on $`0\lt v\lt \min(R,y)`$, then integrate the resulting nonnegative polynomial bound up to $`y`$. This gives

```math
D\le 2(R-1)\left(\frac{2y}{3a_0}+\frac{a_0y^3}{90}\right).
```

Substituting $`y\lt 31/20`$ and $`(R-1)/R\lt 4/11`$ yields

```math
D/R\lt \frac{16676357}{23760000}\lt .702 .
 \qquad\text{(8)}
```

**Positive contribution.** Retain just the half-residue and the tail with $`u\gt 2R`$. Here $`u-R\ge R`$, so by (7) their sum $`P`$ satisfies

```math
P\ge Rx/2+\frac{1+2R}{2}e^{-R}\tanh(aR/2).
```

For $`1\lt R\lt 11/7`$ the function $`(1+2R)e^{-R}/2`$ decreases and stays above $`21/50`$. On the positive half-line $`\tanh`$ is concave and vanishes at zero. Thus

```math
\tanh(aR/2)\gt \tanh(9R/16)
 \ge\frac{7R}{11}\tanh(99/112)\gt \frac{7R}{11}\frac7{10}.
```

Hence

```math
P/R\gt \frac{21}{40}+\frac{21}{50}\frac7{11}\frac7{10}
 =\frac{7833}{11000}\gt .712 .
 \qquad\text{(9)}
```

Combining (8) and (9) gives $`\Phi_2(R)\ge(P-D)/R\gt 242923/23760000\gt 1/100`$. Equation (4) now implies (3).

**Checking the constants.** The four exponential bounds used are $`e^{21/20}\lt 29/10`$, $`e^{10/3}\gt 25+25/9`$, $`e^{11/7}\lt 49/10`$ and $`e^{99/56}\gt 17/3`$. For $`0\lt t\lt 4`$, truncate the exponential series after degree 18 and bound the remainder between zero and $`t^{19}/(19!(1-t/20))`$. The alternating series in $`\pi/4=\arctan(1/2)+\arctan(1/3)`$ verify $`3.14\lt \pi\lt 22/7`$. The accompanying [constant check](../checks/check_constants.py) uses rational arithmetic throughout.

## 4. A consequence and the limits of the estimate

Fix $`R`$. As the real order ranges over $`\nu\gt 0`$, the quantity $`\Re T_\nu(-R)-1/2`$ changes sign exactly once. Indeed, set $`\mu=2`$. For $`0\lt \nu\lt 2`$ the difference in (4) has the reverse sign and its integrand is negative. On $`0\lt u\lt R/2`$ the function $`K(u-R)`$ has a strictly negative upper bound and $`\int_0^{R/2}(u/R)^{\nu-1}du=R2^{-\nu}/\nu`$. Thus $`\Phi_\nu(R)\to-\infty`$ as $`\nu\downarrow0`$. Continuity, strict monotonicity and (3) give a unique zero $`\nu_{\ast}(R)\in(0,2)`$. Now take $`\nu=1+R`$. The logarithm of the ratio of the two paired densities is $`R\log((R+v)/(R-v))-2v\gt 0`$, so $`\nu_{\ast}(R)\lt \min(2,1+R)`$.

At order two, pointwise comparison of the paired densities can fail. The sign follows from the combined contributions in (5). The argument applies only to the branch and upper detour specified by (1) and (2). It gives no series assertion for arbitrary complex phases.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Handoff.md)
