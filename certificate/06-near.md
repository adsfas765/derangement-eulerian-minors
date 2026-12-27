**The eight-layer certificate route** / 6 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](05-geometry.md) / [Next](07-regions.md)

## Appendix C. The near-end integral and the constant-step kernel

We prove the near-end error bound directly from the analytic function built from the derangement poles. Here $`X`$ denotes the boundary parameter. We adapt the geometric estimates and subdivision method of an earlier Eulerian argument, deriving the derangement version afresh with a standalone rational check. We assume no total nonnegativity result from that argument.

### 1. Goal and exterior-domain inputs

Let $`p\ge10,\space K\ge1,\space N=p+K,\space 0\le J\le K-1`$ be integers. Take

```math
\Pi(t)=\prod_{\nu=1}^{J}(\rho_\nu-t)/(1+\rho_\nu),\quad
 \rho_\nu\ge0,\qquad
 G(z)=\sum_{m\ge N-2} a_m(m+2)!\thinspace z^{m+3}.
```

Repeated roots and the empty product are allowed. Suppose $`a_m\ge0`$ with at least one strict inequality, and
$`\log a_m\le-\frac12(\log\gamma)m^2+O(m\log(m+2))`$,
$`\log\gamma\gt 1/p`$, with $`\log0=-\infty`$.

Set $`P(X)=(1+e^{-X})^{-1},\space w(X)=P(X)(X+i\pi)`$. In the open upper half-plane let the curve $`w(X)`$ and the negative real axis bound the domain $`\mathcal D`$. Take a conformal bijection $`Z`$ onto the upper half-plane fixing the two endpoints, with $`Z(w)=w(1+O(|w|^{-1/2}))`$ at infinity and $`W=Z^{-1}`$. On the arc, $`t=Z(w(X))\gt 0`$ increases from zero to infinity. Write

```math
\alpha(X)=\frac\pi2+\arctan(X/\pi),\quad
 B(-X)=-\log t,\quad T=(X^2+\pi^2)/(1+e^X)+X .
```

To make the dependencies clear, we list the geometric facts used from the exterior-domain and boundary-derivative lemmas. They are entirely independent of $`a_m,\Pi,p,K`$.

1. As $`w\to0`$, with $`\xi=-\log|w|`$, we have $`-\log|Z(w)|\sim\xi^2/2`$ uniformly up to both banks.
2. For $`-1.2\le X\le1.1`$,

```math
0\lt B'(-X)\le
       \left(\frac{\pi}{\alpha(X)}+.006\alpha(X)^2\right)
       \frac{T+\pi^2/T}{X^2+\pi^2}.
```

3. For $`\zeta=-\log(-w)=\xi+iy`$ and $`H=-\log(-Z(w))`$, if
$`\alpha(X+1+e^X)\le(1+\beta)\alpha(X)`$, then
$`0\le\arg H_\zeta\le\beta y`$. Here we take $`\beta=.37`$. The angle comparison uses only the boundary values of $`v=\Im H`$, namely $`0,\pi`$, the decrease of the upper-bank height with $`\xi`$, the inequalities $`v_y,v_\xi\gt 0`$ and harmonic comparison. On the upper bank the argument of the boundary derivative is $`\alpha(X+1+e^X)-\alpha(X)`$ and on the lower bank it is zero. Section 5 verifies the necessary scalar inequality independently.

Put $`w=W(t)`$ and define in the upper half-plane

```math
f(t)=(-t)^p\Pi(t)e^{t-w}\sum_{\ell\ge0}
                        G(-1/(w+2\pi i\ell)),\qquad
 h(t)=(-t)^p\Pi(t)e^{t-w}G(-1/w).
```

Write $`L=\int_{\mathbb R}|\Re f(t)|\thinspace dt/|t|`$. At the upper-bank real parameter $`X`$, for $`y\gt 0`$ write

```math
V(y)=(-t)^p\Pi(t)e^{t-w-i y}G(-1/(w+i y)).
```

Our target near-end bound is

```math
\boxed{\quad
 \int_0^\infty|\Pi E_0|\thinspace \frac{dt}{t}\lt \frac14 L,\qquad
 \Pi E_0=\Re\sum_{\ell\ge1}
 \left(V(2\pi\ell)-{\bf1}_{X\ge-6/5}V(2\pi\ell P)\right).
 \quad} \qquad\text{(1)}
```

On the right $`\Pi E_0`$ includes the multiplier, so no quotient needs to be defined at $`\Pi(t)=0`$.

### 2. Inverse map, the endpoint at infinity and positive mass

We also give a check on the sign at infinity. Along the positive real axis write $`W(t)=w(X(t))`$ and let $`\mu`$ be the probability measure with distribution function $`P(X(t))`$. By its boundary values and sublinear growth, $`\Im(W(v)-v)`$ is the Poisson extension of $`\pi P(X(t)){\bf1}_{t\gt 0}`$. Indeed, odd reflection across the real axis makes the difference an entire harmonic function of sublinear growth, hence zero. Write the distribution function as an integral of steps. The extension of the step $`\pi{\bf1}_{t\gt s}`$ is $`-\arg(1-v/s)`$. Differentiating first in the interior, then integrating on the negative axis from zero, gives

```math
W'(v)=1+\int\frac{d\mu(s)}{s-v},\qquad
 W(v)=v-\int\log(1-v/s)\thinspace d\mu(s).
```

The derivatives are bounded by $`1/\Im v`$. The integral on the negative axis uses monotone convergence and $`W(0)=0`$, so we need no prior assumption on the logarithmic moment. The logarithm is real on the negative axis, with imaginary part in $`(-\pi,0)`$ in the interior. The integral also gives $`0\lt \Im(W(v)-v)\lt \pi`$. Put

```math
a(r)=-W(-r)=r+\omega(r),\qquad
 \omega(r)=\int\log(1+r/s)\thinspace d\mu(s),\qquad U(r)=1.98+\log(r+2).
```

Then

```math
0\lt r\omega'(r)\lt 1,\qquad \omega(r)\le U(r),\qquad
 XP(X)=\Re W(t)\ge t-\omega(t). \qquad\text{(2)}
```

The first and third assertions follow directly from the integral. For the second use $`XP(X)\ge-.28`$ since $`\log(1/.28)\lt 1.28`$. Consider the identity
$`\omega(r)=t-\Re W(t)+\int\log((r+s)/|s-t|)\thinspace d\mu(s)`$
and average it uniformly for $`t=1+\cos\theta,\space \theta\in[0,\pi]`$. The average of $`\log|s-t|`$ for $`s\le2`$ equals $`-\log 2`$, while for $`s\gt 2`$ it equals $`-\log2+\log(s-1+\sqrt{s(s-2)})`$. This follows by taking the mean log modulus of $`z^2-2(s-1)z+1`$ on the unit circle. For $`s\gt 2`$ the root $`s-1+\sqrt{s(s-2)}\ge s/2`$, so the average logarithmic ratio is at most $`\log(2(r+2))`$. The logarithmic ratio has a uniform lower bound depending on $`r`$ for the interchange of integrals. Now use $`1+.28+\log2\lt 1.98`$.

Let $`\theta(t)=\arg W'(t)=\arg(X(t)+1+e^{X(t)}+i\pi)`$ for $`t\gt 0`$. This function is nonnegative and decreasing and extends by zero on the negative half-axis. The imaginary part of $`W'`$ is positive, so the argument is bounded and harmonic. In its Poisson formula let $`v=i b,\space b\to\infty`$. We get

```math
\int_0^\infty\theta(s)\thinspace ds=\lim_{b\to\infty}\pi b\arg W'(ib)=\pi .
```

On the left use monotone convergence. On the right use $`b/(s-ib)\to i`$ and dominated convergence. Comparing imaginary parts and using $`W'(ib)\to1`$ gives

```math
\log W'(v)=\frac1\pi\int_0^\infty\frac{\theta(s)}{s-v}\thinspace ds .
```

For $`\Re v=t\gt 0`$, pair points in $`[0,2t]`$ symmetrically about $`t`$. Their contribution to the real part is nonpositive and the rest contributes at most $`1/t`$. Thus $`|W'(t)|\le e^{1/t}`$. On the arc, $`\mu`$ has a continuous density satisfying

```math
\mu'(t)=P'(X(t))\thinspace |W'(t)|/|w'(X(t))|=O(t e^{-t})\qquad(t\to\infty).
```

Here we used $`X\ge t-U(t)`$ for all sufficiently large $`t`$ and $`w'(X)\to1`$. Since $`\omega(1)\lt \infty`$, the negative logarithmic moment is finite, so $`\ell_\mu=\int\log s\thinspace d\mu(s)`$ is finite.

As we approach infinity in the closed upper half-plane, we now have the uniform estimates

```math
v-W(v)=\log(-v)-\ell_\mu+O(1/|v|),\qquad
 e^{v-W(v)}=-e^{-\ell_\mu}v\thinspace (1+O(1/|v|)). \qquad\text{(3)}
```

In the interior use $`\log(1-v/s)=\log(-v)-\log s+\log(1-s/v)`$. Write $`R=|v|`$. For $`s\le R/2`$ the last term has modulus at most $`2s/R`$. For $`s\gt R/2`$ the argument is bounded, the positive part of the log modulus is at most $`\log(1+s/R)`$, and its negative part is at most $`\log^+(R/|R-s|)`$. The density bound above then gives an exponentially small tail uniformly up to both banks.

Set $`C_\mu=e^{-\ell_\mu}\gt 0`$. The lowest power of $`G(z)`$ has degree at least $`N+1`$. Since

```math
\sum_{\ell\ge0}(w+2\pi i\ell)^{-N-1}
   =\frac{w^{-N}}{2\pi i N}+O(|w|^{-N-1}),
```

we obtain $`h(t)=O(|t|^{-1})`$ and

```math
f(t)=iL_\infty+O(\log|t|/|t|),\qquad
 L_\infty=
 {\bf1}_{p+J=N-1}\frac{C_\mu a_{N-2}(N-1)!}
                       {2\pi\thinspace \prod_\nu(1+\rho_\nu)}\ge0. \qquad\text{(4)}
```

The integral of the absolute derivative bounds the error in replacing the sum by an integral, since
$`|w+2\pi i s|^2\ge|w|^2+4\pi^2s^2`$. At the critical degree the sign factor is
$`(-1)^{p+J}(-1)(-1)^{N+1}/i=i`$. The minus sign in (3) is essential here.

At zero, completing the square gives
$`\log^+G(e^\xi)\le\xi^2/(2\log\gamma)+o(\xi^2)`$.
Since $`1/\log\gamma\lt p`$, the estimate at zero from Section 1 gives $`f,h=O(|t|^\epsilon)`$ for some $`\epsilon\gt 0`$. The sum over $`\ell\ge1`$ stays bounded there. The two endpoint estimates give $`L\lt \infty`$.

For $`a\gt 0,\space n\ge2`$, periodize $`\mathbf 1_{u\ge0}u^{n-1}e^{-au}`$ and evaluate its absolutely convergent Fourier series at zero to get

```math
2\Re\sum_{\ell\ge0}(a-2\pi i\ell)^{-n}
   =a^{-n}+\sum_{j\ge1} j^{n-1}e^{-aj}/(n-1)!\gt a^{-n}.
```

For fixed $`a`$ the ratios of shifted to unshifted moduli have a common summable majorant obtained at exponent two. Hence $`\Re f(-r)\ge h(-r)/2\gt 0`$. Integrate $`f(t)/t`$ around an upper half-annulus and take real parts. By (4),

```math
\int_0^\infty\Re f(t)\thinspace \frac{dt}{t}
     =\int_0^\infty\Re f(-r)\thinspace \frac{dr}{r}+\pi L_\infty.
```

Thus

```math
0\lt \int_0^\infty h(-r)\frac{dr}{r}\le L,\qquad
 L\le2\int_0^\infty(\Re f(t))_+\frac{dt}{t},\qquad
 |f(u)|\le\frac{|u|L}{\pi\Im u}\quad(\Im u\gt 0). \qquad\text{(5)}
```

For the last inequality apply the Cauchy formula to $`f(t)/(t(t-u))`$ in the upper half-plane and add the vanishing integral of $`\overline{f(\bar t)}/(t(t-u))`$ in the lower half-plane. From now on divide all coefficients by $`L`$, so that $`L=1`$.

### 3. Radial pointwise estimates and exponential factors

Write $`m(r)=p+\sum_\nu r/(r+\rho_\nu)`$. On the negative axis the new kernel satisfies

```math
h(-r)= r^p\Pi(-r)e^{\omega(r)}G(1/a(r))
    \le\sqrt{\frac{m(r)+1}{2\pi}}\le M m(r),\qquad M=.133. \qquad\text{(6)}
```

For the first upper bound set $`\lambda=r\omega'(r)\in(0,1)`$ and $`\kappa=r a'(r)/a(r)\in(0,1)`$. For $`v\gt 0`$, strict concavity of $`a`$ and convexity of $`u\mapsto\omega(e^u)`$ give

```math
a(rv)\le a(r)(1-\kappa+\kappa v),\qquad
 e^{\omega(rv)-\omega(r)}\ge v^\lambda.
```

Expand $`h(-r)`$ as a nonnegative linear combination of terms $`r^k e^{\omega(r)}/a(r)^n`$ with $`p\le k\le p+J`$ and $`n\ge N+1`$. Write $`b=k+\lambda\lt n`$. The integral of each term over the positive axis with respect to $`dr/r`$, divided by its value at $`r`$, is at least

```math
\int_0^\infty\frac{v^{b-1}}{(1-\kappa+\kappa v)^n}\thinspace dv
 =\frac{\Gamma(b)\Gamma(n-b)}{\Gamma(n)\kappa^b(1-\kappa)^{n-b}}
 \ge\frac{T_b T_{n-b}}{T_n}\ge\sqrt{2\pi/b},
 \qquad T_x=\Gamma(x)e^x/x^x .
```

The minimum in the first inequality occurs at $`\kappa=b/n`$. The function $`T_x`$ decreases for real $`x\gt 0`$ since Jensen's inequality for the density $`u^{x-1}e^{-u}/\Gamma(x)`$ gives $`\Gamma'(x)/\Gamma(x)\lt \log x`$. Also, $`\sqrt{x}T_x`$ decreases under $`x\mapsto x+1`$ by $`\log(1+1/x)\gt 2/(2x+1)`$, so the Stirling limit gives $`\sqrt{x}T_x\ge\sqrt{2\pi}`$. This argument allows nonintegral $`b`$. Normalize the contributions of the terms at $`r`$ to obtain weights under which the mean of $`k`$ is $`m(r)`$. Apply Jensen's inequality to $`b^{-1/2}`$, interchange nonnegative sums and integrals and use (5) to obtain (6). The final bound uses $`m\ge10`$.

Write $`b=w+i v,\space u=Z(b)=t+\delta+iY,\space r=-Z(-|b|)`$. For $`b\in\mathcal D`$ we use

```math
\mathcal F(v)=(-t)^p\Pi(t)e^{t-b}
             \sum_{j\ge0}G(-1/(b+2\pi i j)),\quad
 L_u=(t/|u|)^p\frac{|\Pi(t)|}{|\Pi(u)|},\quad
 L_r=(t/r)^p\frac{|\Pi(t)|}{\Pi(-r)} .
```

By (2), (5) and (6),

```math
|\mathcal F(v)|\le\min\left\lbrace 
 e^{-\delta}\frac{|u|}{\pi Y} L_u,\quad
 e^{\Im v}\max(1,t/r)(1+|b|/15)
        \sqrt{\frac{m(r)+1}{2\pi}}L_r\right\rbrace . \qquad\text{(7)}
```

For the first bound we have $`\mathcal F(v)=(t/u)^p\Pi(t)e^{t-u}f(u)/\Pi(u)`$. Thus even for nonreal $`v`$ the exponent in this bound is always $`-\delta`$. The second bound follows from
$`e^{t-\Re b-\omega(r)}\le e^{\Im v+\omega(t)-\omega(r)}\le e^{\Im v}\max(1,t/r)`$ and

```math
\sum_{j\ge0}\left(1+4\pi^2j^2/|b|^2\right)^{-(N+1)/2}
 \le1+\frac{|b|}{2\pi}\int_0^{\pi/2}\cos^{N-1}\theta\thinspace d\theta
 \le1+\frac{|b|}{\sqrt{8\pi(N-1)}}\le1+|b|/15 .
```

Here $`\cos\theta\le e^{-\theta^2/2}`$. When only the first $`G`$ term is retained, the radial bound needs neither the factor $`1+|b|/15`$ nor the assumption $`b\in\mathcal D`$.

### 4. Comparing individual roots and pairing shifts

If $`t/r\le1-1/p`$, then

```math
\sqrt{(m(r)+1)/(2\pi)}L_r\le M p(t/r)^p. \qquad\text{(8)}
```

Indeed, the factor $`|\rho-t|/(\rho+r)`$ for each root is at most $`1-(1-t/r)r/(r+\rho)`$, and $`m\exp(-(1-t/r)(m-p))`$ is nonincreasing for $`m\ge p`$.

Now suppose $`0\lt \delta\le Y`$ and put

```math
D=\log(|u|/t),\quad H_0=\frac{Y^2+\delta^2}{2\delta},\qquad
 q=\frac{H_0}{\delta}\log(1+(t+r)/H_0).
```

If $`d\ge1/p,\space Q\ge\max(0,d+\log(t/r))`$ and $`D\ge Q/q`$, then

```math
L_u\le e^{-p(D-Q/q)}
 \quad\text{or}\quad
 \sqrt{(m(r)+1)/(2\pi)}L_r\le M p(1+Q/2)e^{-pd}. \qquad\text{(9)}
```

The claim is immediate if some $`\rho=t`$. Otherwise write
$`A=p+\#\lbrace \rho_\nu\lt t\rbrace`$,
$`B_{\ast}=\sum_{\rho_\nu\gt t}\log((\rho_\nu+r)/(\rho_\nu-t))`$.
For $`\rho\lt t`$ we have $`|u-\rho|/(t-\rho)\ge |u|/t`$ and $`(t-\rho)/(r+\rho)\le t/r`$. For $`\rho\gt t`$ write $`b_0=\rho-t`$. If $`b_0\le H_0`$, then $`|u-\rho|\ge b_0`$. If $`b_0\gt H_0`$, then $`Y\ge\delta`$ implies

```math
\frac{|u-\rho|^2}{b_0^2}\ge 1-2\delta/b_0+2\delta^2/b_0^2\ge e^{-2\delta/b_0}.
```

For the function $`h\log(1+c/h)`$ with $`h\gt 0,c\gt 0`$, the value increases with $`h`$, so we obtain
$`q\log(b_0/|u-\rho|)\le\log((r+\rho)/b_0)`$. Hence

```math
\log L_u\le-AD+B_{\ast}/q,\quad
 \log L_r\le A\log(t/r)-B_{\ast},\qquad m(r)\le A+B_{\ast}.
```

If $`B_{\ast}\le QA`$ we have the first alternative. Otherwise $`\sqrt{A+1+B_{\ast}}\exp(-B_{\ast})`$ is bounded by its value at $`B_{\ast}=QA`$. Use
$`\sqrt{A+1+QA}\le(1+Q/2)\sqrt{A+1}`$,
$`\sqrt{A+1}\exp(-Ad)\le\sqrt{p+1}\exp(-pd)`$ and (6) to obtain the second alternative.

For $`X\lt -1.2`$ we need only $`\Re\mathcal F(2\pi)`$. For $`X\ge1.1`$ we pair shifts as follows.

```math
\Pi E_0=\Re\sum_{\ell\ge1}
 \big[\mathcal F(2\pi(\ell-1)P+2\pi)-\mathcal F(2\pi\ell P)\big]. \qquad\text{(10)}
```

Indeed, $`e^{-2\pi i}=1`$ gives $`V(y)=\mathcal F(y)-\mathcal F(y+2\pi)`$, so the same formulas account for both the actual phase and the constant-step phase. For fixed $`X`$ we have $`\mathcal F(y)=O_X(y^{-N})`$ and absolute convergence justifies rearrangement. Here $`X\gt 0`$, so the open vertical ray upwards lies in the exterior domain. Any point higher on the arc has a larger $`X`$ and hence a larger $`XP(X)`$.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](05-geometry.md) / [Next](07-regions.md)
