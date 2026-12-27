**Gamma integrals with a phase** / 7 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](06-seam.md) / [Next](08-middle.md)

## Appendix D. Total error for constant-step shifts on the outer piece

Put $`P(X)=(1+e^{-X})^{-1}`$, $`X\ge0`$, $`P=P(X)`$, $`w=P\cdot(X+i\pi)`$ and $`t=Z(w)\gt 0`$. With the probability measure $`\mu`$ of the inverse map,

```math
P=\mu(0,t),\quad XP=t-\int\log|1-t/s|\thinspace d\mu(s),\quad
 W_-(r)=r+\omega(r),\quad \omega(r)=\int\log(1+r/s)\thinspace d\mu(s).
```

Let

```math
\mathcal F(y)=(-t)^p\Pi(t)e^{t-w-iy}
 \sum_{k\ge0}G\!\left(-\frac{1}{w+iy+2\pi i k}\right),\quad
 H_{\ast}=\int_0^\infty r^p\Pi(-r)e^{\omega(r)}G(1/W_-(r))\thinspace \frac{dr}{r}.
```

Assume $`p\ge4`$, that $`\Pi(-r)`$ and $`G`$ have nonnegative coefficients and that every nonzero product term $`r^m z^n`$ in $`r^p\Pi(-r)G(z)`$ satisfies $`n\ge m+2`$. Write

```math
E_\ell=\mathcal F(2\pi\ell P)-\mathcal F(2\pi(\ell-1)P+2\pi).
```

The first two sections of this appendix prove

```math
\int_{X\ge0,\thinspace t\le3}|E_1|\thinspace \frac{dt}t \lt .144H_{\ast},
 \qquad
 \int_{X\ge0,\thinspace t\le12}\sum_{\ell\ge2}|E_\ell|\thinspace \frac{dt}t \lt .049H_{\ast} .
 \qquad\text{(1)}
```

Throughout assume $`0\lt H_{\ast}\lt \infty`$. In addition to the radial bound $`\omega(r)\le1.553+\log(1+r)`$ we use only the following two upper bounds on the positive bank, both already proved independently,

```math
t\le P L_0(X),\qquad
 L_0(X)=\frac12\left(X+\sqrt{X^2+\pi^2}
       \cos(.37(\pi/2+\arctan(X/\pi)))^{-1/.37}\right),
 \qquad\text{(2)}
```

```math
t\le P L_u(X),\quad L_u(X)=u[X+.91/P+C_0(u)]\quad(u\gt 1),
```

```math
C_0(u)=-\log(u-1)+\tfrac12\log(1+u+u^2)
 -\sqrt3\left(\arctan\frac{2u+1}{\sqrt3}-\frac\pi6\right).
 \qquad\text{(3)}
```

Formula (2) follows from $`2t-XP\le W_-(t)`$ and the path comparison for angles.

**A common single-term estimate.**

For all $`r\gt 0`$,

```math
e^{t-XP-\omega(r)}
 =\exp\int\log\frac{|s-t|}{s+r}\thinspace d\mu(s)\space \le\space (t/r)^P.
 \qquad\text{(4)}
```

Indeed, for $`s\lt t`$ the ratio is at most $`t/r`$ and for $`s\gt t`$ at most 1. By $`|\Pi(t)|\le\Pi(-t)`$ and the nonnegative expansion it suffices to compare the integral of the modulus of each term with

```math
I_{mn}=\int_0^\infty r^{m-1}e^{\omega(r)}W_-(r)^{-n}\thinspace dr .
```

If $`W_-(r)\le\alpha r+\delta`$, put $`L=m+P\ge4.5`$. Then $`n-L\gt 1`$ and (4) gives

```math
I_{mn}\ge e^{t-XP}t^{-P}\alpha^{-L}\delta^{L-n}\mathrm B(L,n-L).
```

Given $`B\gt \delta`$, write $`R=(B-\delta)/\alpha`$, $`e=1-\delta/B`$ and
$`U_{L,n}=e^L(1-e)^{n-L}/\mathrm B(L,n-L)`$. Since $`nU_{L,n}=LU_{L+1,n+1}/e`$,

```math
\frac{e^{t-XP}t^m}{I_{mn} B^n}\le(t/R)^L U_{L,n},\qquad
 \frac{n e^{t-XP}t^m}{I_{mn} B^{n+1}}
 \le(t/R)^L\frac{L}{B-\delta}U_{L+1,n+1}.
 \qquad\text{(5)}
```

For real $`L\gt 0`$ and integral $`n\gt L`$,

```math
U_{L,n}\le\sqrt L\thinspace C(L,e),\quad
 C(L,e)=\sqrt{\frac{1-e/(1+e/L)}{2\pi}}.
 \qquad\text{(6)}
```

With $`L,e`$ fixed, maximize over all integers $`n\gt L`$. By the successive ratio $`n(1-e)/(n-L)`$ a maximum occurs at $`n\le L/e+1`$, allowing for the first integer as well. For any $`n`$ replace $`e`$ by the maximizing value $`L/n`$. The real-parameter Stirling bound gives $`U_{L,n}\le\sqrt{L(1-L/n)/(2\pi)}`$, yielding (6). We have used positivity and monotone decrease of the remainder in the logarithmic Stirling formula. Indeed, by its recurrence and vanishing limit the remainder equals
$`\sum_{k\ge0}[(z+k+1/2)\log(1+1/(z+k))-1]`$. Each term is positive and decreasing by the midpoint lower bound and the trapezoidal upper bound for $`1/x`$ on successive unit intervals, respectively. The function $`C(L,e)`$ decreases in each variable separately.

### 1. First pair, $`t\le3`$

The tangent to the radial logarithm at $`r=2`$ allows $`\alpha=4/3,\delta=1.985`$. We first prove

```math
3\pi P\ge D(t)=\max\lbrace 4.71,\min(1.7t+2.54,1.12t+3.67)\rbrace .
```

In (2), $`L_0`$ is increasing and convex on $`X\ge0`$. Indeed, the second derivative of the radical times the power of cosine equals the function itself times
$`1.37\pi^2\sec^2(.37(\pi/2+\arctan(X/\pi)))/(X^2+\pi^2)^2`$. Also $`X=\log(P/(1-P))`$ is increasing and convex for $`P\ge1/2`$, so $`PL_0`$ is convex in $`P`$. At $`P=.5,.62,.75`$ its values are less than $`1.276,1.935,3.022`$, respectively. Taking chords on the two intervals gives $`1.7t+2.54\le9.42P`$ on the first and $`1.12t+3.67\le9.42P`$ on the second. For $`P\ge.75`$ use $`t\le3`$ directly.

Take moduli at the two endpoints separately. Put $`q=D/(3\pi)`$. In term $`k`$ the denominators in the two moduli are at least $`D+2k\pi`$ and $`\pi(q+2+2k)`$, respectively. Since $`n\ge6`$, after factoring out $`D^{-n}`$ the sum for the two endpoints is at most

```math
T(q)=1+\left(\frac{3q}{q+2}\right)^6+
 \frac{3q}{10}\left[\left(\frac{3q}{3q+1}\right)^5+
 \left(\frac{3q}{q+3}\right)^5\right].
```

The last two terms use the integral bound from the midpoint rule for convex functions on the terms with $`k\ge1`$. The function $`T`$ is increasing. Take $`B=D`$ and put $`k(t)=\alpha t/(D-\delta)`$. This increases with $`t`$ and satisfies $`k(t)\lt .793`$. Thus $`\sqrt L\thinspace k(t)^L`$ decreases on $`L\ge4.5`$. By (5) and (6), the total density with respect to $`dt/t`$ after division by $`I_{mn}`$ is at most

```math
T(q)\sqrt{4.5}\thinspace C(4.5,1-\delta/D)\thinspace k(t)^{4.5}.
```

The breakpoints are $`0,217/170,113/58,3`$. On each segment $`[A,B']`$ evaluate $`T`$ at the right endpoint and $`C`$ at the left. On the constant segment $`\int k^{4.5}\thinspace dt/t=k(B')^{4.5}/4.5`$. On a sloping segment $`D=ut+v`$, use $`k(B')^{1/2}k(t)^4`$ as an upper bound for $`k(t)^{4.5}`$ to obtain the integral bound

```math
k(B')^{1/2}(\alpha/u)^4
 \left[-\log(1-z)-z-z^2/2-z^3/3\right]_{z(A)}^{z(B')},
 \quad z(t)=ut/(ut+v-\delta).
```

Substituting segment by segment, the three integrals including $`T\sqrt{4.5}C`$ are less than $`.0168,.0423,.0836`$, respectively, with sum less than $`.144`$.

### 2. Second and subsequent pairs, $`t\le12`$

The tangent at $`r=8`$ allows $`\alpha=10/9,\delta=2.87`$. Fix $`t`$ and group by $`h=\ell+k\ge2`$. For each $`h`$ and $`\ell=2,\dots,h`$ the short segments join end to end from imaginary part $`\pi(2h+1)P`$ to $`\pi(3P+2(h-1))`$. Let

```math
b_h(X,s)=XP+i\pi[(2h+1)P+2(h-1)(1-P)s],\quad 0\le s\le1.
```

Integrate the modulus of the derivative on each short segment. Differentiating the exponential contributes 1 and differentiating the power contributes $`n/|b_h|`$. The total density of a single term divided by $`I_{mn}`$ is at most

```math
\sum_{h\ge2}2\pi(h-1)(1-P)
 \int_0^1\frac{e^{t-XP}t^m}{I_{mn}}
 \left(|b_h(X,s)|^{-n}+n|b_h(X,s)|^{-n-1}\right)ds.
 \qquad\text{(7)}
```

All the bounds are nonnegative, so we may interchange sums and integrals. For $`0\le x\le X`$ we may replace $`1-P`$ and $`|b_h(X,s)|`$ in (7) by $`1-P(x)`$ and $`|b_h(x,s)|`$, respectively, since the real and imaginary parts both increase with $`X`$. Keep $`e^{t-XP}`$ and always use the actual $`P`$ in (5).

#### Two interpolation bounds

Put $`B_h=P(x)\sqrt{x^2+(2h+1)^2\pi^2}`$ and $`R_h=(B_h-\delta)/\alpha`$. Between the $`x`$ nodes in the following table interpolate $`\log T_{\ast}(x)`$ and $`\log R_{\ast}(x)`$ linearly so that $`t(x)\le T_{\ast}(x)`$ and $`R_2\ge R_{\ast}(x)`$.

| $`x`$ | $`0`$ | $`1`$ | $`2.5`$ | $`4.5`$ | $`7.5`$ |
|---|---:|---:|---:|---:|---:|
| $`T_{\ast}`$ | $`1.348`$ | $`3.053`$ | $`5.773`$ | $`8.282`$ | $`12`$ |
| $`R_{\ast}`$ | $`4.481`$ | $`7.760`$ | $`10.620`$ | $`11.907`$ | $`13.022`$ |

More precisely, on each successive interval $`[a,b]`$ take $`q=(a+b)/2`$. For the four segments of $`T_{\ast}`$ use $`L_0,L_{1.65},L_{1.30},L_{1.15}`$, respectively. Each $`L`$ is convex. Thus in $`P(x)L(x)`$ we may bound $`L`$ from above by its chord and then take the midpoint tangent to the logarithm of the resulting product. By concavity of $`\log P`$ and of the logarithm of a positive affine function this gives the following endpoint upper bounds

```math
P(q)\frac{L(a)+L(b)}2
 \exp\left[\pm\left(\frac{b-a}2(1-P(q))
 +\frac{L(b)-L(a)}{L(b)+L(a)}\right)\right].
```

For $`R_{\ast}`$ the midpoint tangent to the radical gives

```math
R_2\ge\frac{P(x)}{\alpha}\left(
 \frac{25\pi^2+qx}{\sqrt{25\pi^2+q^2}}-\delta(1+e^{-x})\right).
```

The logarithm of the right side is concave, so endpoint values give a lower bound by log-linear interpolation. The tabulated endpoints are rounded up and down respectively, allowing for both adjacent intervals at shared endpoints.

For $`t\le1.348`$ take $`x=0`$. Otherwise solve $`T_{\ast}(x)=t`$ for $`x`$. Since $`T_{\ast}`$ increases and covers values up to 12, we always have $`0\le x\le X`$. Throughout, $`k=t/R_{\ast}(x)\lt 1`$.

#### Joint control of shifts and powers

On each interval $`[a,b]`$ put

```math
d=4+P(a),\quad e_0=1-\frac{\delta}{\delta+\alpha R_{\ast}(a)},\quad
 \eta=\frac{.4e^{-b}}{1+(b/(5\pi))^2},\quad
 c=\frac{10\pi^2}{\sqrt{b^2+25\pi^2}
            (\sqrt{b^2+25\pi^2}-\delta/P(b))}.
```

On the initial interval $`t\le1.348`$ take $`a=b=0`$. Then $`L\ge d`$, $`1-\delta/B_h\ge e_0`$ and

```math
|b_h(x,s)|\ge B_h(1+\eta s),\qquad R_h/R_2\ge1+c(h-2).
```

The first inequality uses the tangent to the modulus at $`s=0`$. After division by $`B_h`$ its slope is
$`2(h-1)e^{-x}/[(2h+1)(1+(x/((2h+1)\pi))^2)]`$. The second uses the tangent to the radical at $`h=2`$, taking $`x=b`$ for a lower bound on the relative slope. Let

```math
A=\int_0^1(1+\eta s)^{-6}ds=\frac{1-(1+\eta)^{-5}}{5\eta},
 \qquad
 Q_D=1+\frac1{c^2}\left(
 \frac{v^{2-D}}{D-2}-(1-c)\frac{v^{1-D}}{D-1}\right),
 \quad v=1+c/2.
```

For $`D\ge d`$ we have $`\sum_{j\ge0}(j+1)/(1+cj)^D\le Q_D`$. After the first term use the integral bound from the midpoint rule for convex functions. Indeed $`c\gt .38`$ and $`D\ge4.5`$, so for $`j\ge1/2`$ the sign of the second derivative is determined by $`(D+1)c(j+1)-2(1+cj)\gt 0`$.

Apply (5) with $`B=B_h`$. For the length factor in the first term use $`2\pi(1-P(x))\le2\pi e^{-x}P(b)`$ and for the second use

```math
\frac{2\pi(1-P(x))}{B_h-\delta}
 \le\frac{.4e^{-x}}{e_0(1+c(h-2))}.
```

Also use $`C(L+1,e)\le C(L,e)\le C(d,e_0)`$ and $`L\sqrt{L+1}\le L^{3/2}\sqrt{1+1/d}`$. Write

```math
V_\nu(k)=\sup_{u\ge d}u^\nu k^u=l^\nu k^l,\quad
 l=\max(d,-\nu/\log k).
```

Thus (7) is at most

```math
J(x,t)=e^{-x}A\thinspace C(d,e_0)\left[
 2\pi P(b)Q_d V_{1/2}(k)
 +\frac{.4\sqrt{1+1/d}}{e_0}Q_{d+1} V_{3/2}(k)\right].
 \qquad\text{(8)}
```

On the initial interval $`k\le1.348/4.481`$, both suprema occur at $`u=d`$ and the integral is at most $`J(0,1.348)/d`$. On the other intervals each $`e^{-x}k^u`$ is the exponential of an affine function of $`\log t`$. Taking suprema and then a positive linear combination preserves convexity. The corresponding integral is at most

```math
\frac{J(a,T_{\ast}(a))+J(b,T_{\ast}(b))}{2}\log\frac{T_{\ast}(b)}{T_{\ast}(a)}.
```

Substituting the respective $`a,b`$ for each interval, the bounds on the initial interval and the next four are respectively less than

```math
.0020,\quad .0179,\quad .0177,\quad .0073,\quad .0033 .
```

Their sum is less than $`.049`$. The bounds are uniform in $`m,n`$. Restoring the original coefficients and summing nonnegative terms gives (1).

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](06-seam.md) / [Next](08-middle.md)
