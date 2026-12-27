**The eight-layer certificate route** / 3 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](02-kernels.md) / [Next](04-sign.md)

## Part II. Weighted integrals and the leading coefficient of the source polynomial

Section 1 states the precise hypotheses. Sections 2 through 4 construct the integrals from the definitions. Section 5 combines explicit bounds at the two ends. Section 6 proves the decay needed to pass from the infinite kernel to the finite matrix.

### 1. Theorem

In this part $`X_m`$ denotes the derangement polynomial $`\mathcal D_{m+2}/v`$ from Part 0. Take integers

```math
p\ge10,\qquad K\ge1,\qquad N=p+K,\qquad \gamma=(2p+1)/(2p-1).
```

Suppose $`a_m\ge0`$ for $`m\ge N-2`$, with at least one strict inequality. Set $`\log0=-\infty`$ and assume

```math
\log a_m\le -\tfrac12(\log\gamma)m^2+O(m\log(m+2)).
```

If the entire function $`R`$ below is a polynomial of degree at most $`K-1`$, possibly zero, define

```math
\begin{aligned}
  R(u)&=\sum_{m\ge N-2}(-1)^m a_m X_m(u),&
  C(v)&=\tfrac12(-1)^{p+1}v^2 R(-v)=\sum_{k=1}^K c_k v^{k+1},\\
  F(u)&=\sum_{m\ge N-2}a_m u^{m+2},&
  G(u)&=\sum_{m\ge N-2}a_m(m+2)!\thinspace u^{m+3}.
 \end{aligned}
```

**Theorem.** Under these hypotheses the following hold.

1. $`c_K\gt 0`$. In particular, $`R`$ has degree exactly $`K-1`$.
2. For fixed $`K`$ and $`0\lt R_0\lt K`$, along any family of such kernels as $`p\to\infty`$ we have $`F(R_0)/c_K\to0`$ uniformly. More precisely, the bound $`O_{K,R_0}(p^{4K+2}(R_0/K)^p)`$ holds from a threshold that may depend on $`K,R_0`$.

In the second assertion the kernel itself may vary with $`p`$. The constant in the growth bound enters only in convergence for a single function. The final estimate is independent of it.

### 2. The exterior domain, the angle and the two endpoints

Here $`X`$ is a real parameter and $`Z`$ is a conformal map, distinct from the matrices in Part 0. In the open upper half-plane consider the curve

```math
P(X)=(1+e^{-X})^{-1},\quad z(X)=P(X)(X+i\pi).
```

Here $`P`$ is a real scalar function. As $`X`$ runs from $`-\infty`$ to $`+\infty`$ the modulus increases strictly and the argument decreases strictly. Monotonicity of the modulus amounts to $`T\gt 0`$ in Appendix A, Section 2, which uses only explicit real-variable formulas. On the sphere this arc and the negative real axis bound a Jordan domain containing the region at heights $`\gt \pi`$. Denote this domain by $`\mathcal D`$. By the Riemann mapping theorem and boundary extension for Jordan domains, take

```math
Z:\mathcal D\longrightarrow\mathbb H,\qquad Z(0)=0,\quad
  Z(\infty)=\infty,\qquad\Phi=-1/Z,\quad H=\log\Phi .
```

$`Z`$ is negative on the negative real axis and positive on the curve. Both open banks are regular analytic arcs, so the map admits local analytic reflection with nonzero derivative. The imaginary part of $`H`$ lies in $`(0,\pi)`$.
Write $`\zeta=-\log(-w)=\xi+i y`$, so $`y=\pi-\arg w`$. In these coordinates $`H`$ maps

```math
0\lt y\lt Y(\xi),\qquad Y(\xi(x))=\arg(x+i\pi),\quad
     \xi(x)=\log(1+e^x)-\tfrac12\log(x^2+\pi^2)
```

onto a horizontal strip. Denote its real and imaginary parts by $`V,v`$. On the lower bank $`y=0`$ we have $`v=0`$, and on the upper bank $`y=Y`$ we have $`v=\pi`$. Write

```math
A(\xi)=V(\xi,0),\qquad B(x)=V(\xi(x),Y(\xi(x))).
```

Both are strictly increasing with strictly positive derivatives.

**An angle argument independent of endpoint derivative asymptotics.** The function $`Y`$ is decreasing. Where the strip still has positive height after a reduction by $`h`$, consider the difference $`v(\xi,y+h)-v(\xi,y)`$. On the strip allowing a right shift by $`h`$, consider the difference $`v(\xi+h,y)-v(\xi,y)`$. Here $`h\gt 0`$. Both differences are bounded and nonnegative on their respective boundaries. Hence $`v_y,v_\xi\ge0`$. The strong minimum principle for harmonic functions makes both derivatives strictly positive since $`v`$ can neither be constant nor depend on $`y`$ alone. For bounded harmonic comparisons on an unbounded strip, at the vertical sections $`\xi=\pm R`$ add large constant multiples of $`\cos((y-\pi/2)/3)\exp((\pm\xi-R)/3)`$ respectively and let $`R\to\infty`$.

Thus $`\theta=\arg H_\zeta=\arg(v_y+i v_\xi)`$ is bounded and harmonic with values in $`(0,\pi/2)`$. It is zero on the lower bank and equals $`\arctan(-Y')`$ on the upper bank. At $`X=-x`$ write $`\alpha(X)=\pi/2+\arctan(X/\pi)=Y`$. On the upper bank this angle is exactly

```math
\alpha(X+1+e^X)-\alpha(X)\le0.37\alpha(X).
```

The equality follows since $`H'(z(X))z'(X)`$ is negative real and $`dw/d\zeta=-w`$. One can also subtract directly using $`Y'=-\pi/T`$. The end regimes and the 600 intermediate intervals for the scalar inequality are checked at the end of Appendix B. The maximum principle gives

```math
0\le\theta\le0.37y. \qquad\text{(1)}
```

This also gives the weaker bound $`0.4y`$ needed in Appendix A. So far we have used from Appendix A only the independent real-variable estimate in Section 2. The path in the angle comparison can be checked directly in the $`\zeta`$-plane. Fix $`x`$ and put $`\xi_0=\xi(x),\space Y_0=Y(\xi_0)`$. Starting on the upper bank and moving down, set
$`\Xi(y)=\xi_0+(\log\cos(\beta Y_0)-\log\cos(\beta y))/\beta`$ with $`\beta=0.37`$ or $`0.4`$. As $`y`$ decreases from $`Y_0`$ to 0, $`\Xi`$ decreases and the allowed height $`Y(\Xi)`$ increases. Hence the path stays in the domain and
$`dV/dy=v_y\tan(\beta y)-v_\xi\ge0`$. This gives $`B(x)\ge A(\xi(x)+\log\cos(\beta Y)/\beta)`$.

**Normalization.** As $`\xi\to-\infty`$ we have $`X=-x\to+\infty`$, hence $`\pi-Y=O(e^\xi)`$, and on the upper bank $`\theta\le\pi/T=O(e^\xi)`$. Compare $`v-y`$ and $`\theta`$ with the positive harmonic function $`C e^{\xi/2}\cos((y-\pi/2)/2)`$. Enlarge $`C`$ on a fixed right section and treat the left end as before to obtain

```math
|v-y|+\theta=O(e^{\xi/2})
```

uniformly up to both banks. Reflect $`v-y`$ oddly across the lower bank. Interior harmonic estimates with a fixed radius give $`A'(\xi)-1=O(e^{\xi/2})`$. Adjust the positive scaling factor of $`Z`$ so that $`A(\xi)=\xi+O(e^{\xi/2})`$. Since $`0\le -V_y=v_\xi=v_y\tan\theta`$, integration along vertical lines gives $`V-A=O(e^{\xi/2})`$. Consequently,

```math
Z(w)=w(1+O(|w|^{-1/2}))\qquad(|w|\to\infty). \qquad\text{(2)}
```

This is all the endpoint information needed for the inverse map representation in Appendix B.

As $`\xi\to+\infty`$ we have $`x\sim\xi`$. By (1) and (2) of Appendix A, $`A'(\xi)\sim\xi`$ and $`V=A+O(1/x)`$ uniformly up to both banks. Thus

```math
V\sim\xi^2/2,\qquad B(x)\sim x^2/2. \qquad\text{(3)}
```

### 3. Positive mass on the half-plane

First take an arbitrary real polynomial

```math
\Pi(t)=\prod_{\nu=1}^J\frac{\rho_\nu-t}{1+\rho_\nu},
        \qquad \rho_\nu\ge0,\qquad 0\le J\le K-1.
```

allowing repeated roots and the empty product. In particular, $`\Pi(-r)\gt 0`$ for $`r\gt 0`$. With $`t=Z(w),\space w=W(t)`$ define in the upper half-plane

```math
\begin{aligned}
    h(t)&=(-t)^p\Pi(t)e^{t-w}G(-1/w),\\
    f(t)&=(-t)^p\Pi(t)e^{t-w}\sum_{\ell\ge0}G\bigl(-1/(w+2\pi i\ell)\bigr).
 \end{aligned}
```

The function $`G`$ vanishes to order at least $`N+1`$ at zero. Thus the series converges normally on compact subsets of the interior and on compact subarcs of the open banks. We treat the endpoints for a given kernel, without assuming uniform rates of convergence.

* As $`t\to0`$, Gaussian decay gives $`\log^+ G(e^\xi)\le \xi^2/(2\log\gamma)+o(\xi^2)`$. First take a coefficient slightly smaller than $`\log\gamma`$ to absorb $`O(m\log(m+2))`$ and the factorial, complete the square, then let the coefficient tend back to its original value. Since $`\log\gamma=2\mathrm{arctanh}(1/(2p))\gt 1/p`$, $`|t|=e^{-V}`$ and (3) hold, we have $`f,h=O(|t|^\epsilon)`$ for some $`\epsilon\gt 0`$. The unnormalized sum over $`\ell\ge1`$ stays bounded here.

**An extra factor at infinity.** Using the probability measure $`\mu`$ and function $`\omega`$ in Appendix B, set

```math
H_0(t)=\frac{e^{t-W(t)}}{-t},\qquad
        c=\exp\big(-\int\log s\thinspace d\mu(s)\big).
```

Then $`0\lt c\lt \infty`$. At zero this follows from $`\omega(1)\lt \infty`$. At infinity, since $`\Re W(s)=X(s)P(X(s))\ge s-\omega(s)`$ for sufficiently large positive $`s`$, we have
$`1-P(X(s))\le e^{1.98}(s+2)e^{-s}`$, hence logarithmic integrability. Since $`|1-t/s|\le1+|t|/s`$, in the closed upper half-plane for $`|t|\ge1`$,

```math
|H_0(t)|\le e^{\omega(|t|)}/|t|\le 3e^{1.98}.
```

For fixed $`0\lt \phi\lt \pi`$ let $`t=R e^{i\phi}`$. Then

```math
H_0(t)=c\thinspace \exp\bigg(\int\log(1-s/t)\thinspace d\mu(s)\bigg)\longrightarrow c.
```

This follows by substituting $`\log(1-t/s)=\log(-t)-\log s+\log(1-s/t)`$ into (2) of Appendix B, with the branch continued from the negative axis. Along a fixed ray, $`|1-s/t|`$ lies between $`\sin\phi`$ and $`1+s`$ for $`R\ge1`$, so dominated convergence applies. On the negative axis $`H_0`$ is real, while on the positive axis its argument is $`\pi(1-P(X(t)))=O(te^{-t})`$.

As $`t\to\infty`$ in the closed upper half-plane, $`h=O(1/|t|)`$ and

```math
f(t)=iC_\infty H_0(t)+O(|t|^{-1/2}),\qquad
 C_\infty=
 \left\lbrace \begin{array}{ll}
   \dfrac{a_{N-2}N!}{2\pi N}\prod_\nu(1+\rho_\nu)^{-1},&p+J=N-1,\\
   0,&p+J\lt N-1.
 \end{array}\right. \qquad\text{(4)}
```

Indeed,

```math
\sum_{\ell\ge0}(w+2\pi i\ell)^{-(N+1)}
   =\frac{w^{-N}}{2\pi i N}+O(|w|^{-N-1}).
```

Replace the series by the integral from zero to infinity. The integral of the absolute first derivative bounds the error since $`|w+2\pi i y|^2\ge|w|^2+4\pi^2 y^2`$ for $`y\ge0`$. The higher terms of $`G`$ also total $`O(|w|^{-N-1})`$. Substituting $`e^{t-W(t)}=(-t)H_0(t)`$, when $`p+J=N-1`$ we have $`(-1)^{p+J+1+N+1}=-1`$, which combines with $`1/i`$ to give positive $`i`$. Now use (2). This includes $`a_{N-2}=0`$. In particular, along the real axis $`\Re f(t)=O(|t|^{-1/2})`$. On the large semicircle, boundedness and convergence along each ray give the limit of $`\Re\int f(t)\thinspace dt/t`$ as $`-\pi L_\infty`$, where $`L_\infty=cC_\infty\ge0`$. This does not require uniform ray convergence in the closed half-plane.

**The pole identity on both banks.** For integers $`n\ge2`$, real $`0\le\beta\lt 1`$ and $`z\notin2\pi i\mathbb Z`$,

```math
n!\sum_{\ell\in\mathbb Z}
 \frac{\exp(\beta(z+2\pi i\ell))}{(z+2\pi i\ell)^{n+1}}
  =\sum_{l\ge0}e^{-lz}(l+\beta)^n. \qquad\text{(5)}
```

For $`\Re z\le0`$ interpret the right-hand side by continuation as a rational function of $`e^{-z}`$. First assume $`\Re z\gt 0`$. Periodize $`s\mapsto{\mathbf1}_{s\ge0}s^ne^{-zs}`$ with period 1, evaluate the Fourier series at $`\beta`$, and multiply by $`e^{\beta z}`$. The coefficients $`n!/(z+2\pi i\ell)^{n+1}`$ are absolutely summable. For each fixed real $`\beta`$ the left-hand side converges absolutely and uniformly on compact sets away from the poles, allowing analytic continuation in $`z`$.

For $`w=-a\lt 0`$ with $`a\gt 0`$ take $`z=a,\beta=0`$. The right-hand side of (5) is strictly positive, so

```math
2\Re\sum_{\ell\ge0}(a-2\pi i\ell)^{-n-1}\gt a^{-n-1}.
```

By the nonnegative coefficients of $`G`$ and the positivity of $`e^{t-w}`$ on the negative axis, we have $`\Re f(-r)\ge h(-r)/2\gt 0`$ along that axis. For fixed $`a`$ and all $`n\ge2`$ the moduli of the ratios $`(a/|a-2\pi i\ell|)^{n+1}`$ have a summable majorant given by the corresponding squares, allowing interchange of sums.

Put

```math
L=\int_{\mathbb R}|\Re f(t)|\thinspace \frac{dt}{|t|}.
```

The endpoint estimates give $`0\lt L\lt \infty`$. Take the real part of the Cauchy integral of $`f(t)/t`$ over an upper half-annulus. The small semicircle contributes zero in the limit, while the real part on the large one tends to $`-\pi L_\infty`$. Thus

```math
\int_0^\infty\Re f(t)\frac{dt}{t}
   =\int_0^\infty\Re f(-r)\frac{dr}{r}+\pi L_\infty .
```

Hence

```math
\int_0^\infty h(-r)\frac{dr}{r}\le L,\qquad
         L\le2\int_0^\infty(\Re f(t))_+\frac{dt}{t}. \qquad\text{(6)}
```

The first assertion follows because the integral of the absolute value on the positive axis is at least the negative-axis integral. In the second the difference between the sides equals $`\pi L_\infty`$. For $`v_0\in\mathbb H`$ we have

```math
f(v_0)=\frac{v_0}{\pi i}
       \int_{\mathbb R}\frac{\Re f(t)}{t(t-v_0)}\thinspace dt,\qquad
    |f(v_0)|\le\frac{|v_0|}{\pi\Im v_0}L. \qquad\text{(7)}
```

Apply the Cauchy integral formula to $`f(t)/(t(t-v_0))`$ in the upper half-plane and add a vanishing integral over the lower half-plane with numerator $`\overline{f(\bar t)}`$. Both end arcs now contribute zero in the limit.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](02-kernels.md) / [Next](04-sign.md)
