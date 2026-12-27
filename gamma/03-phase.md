**Gamma integrals with a phase** / 3 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](02-kernels.md) / [Next](04-sign.md)

## Part II. Gamma integrals with a phase and the leading coefficient

Section 1 states the precise hypotheses. Sections 2 through 4 construct the integrals from the definitions. Section 5 combines the seam and constant-step errors. Section 6 proves the decay needed to pass from the infinite kernel back to the finite matrices.

### 1. Theorem

In this part $`X_m`$ is the derangement polynomial $`\mathcal D_{m+2}/v`$ of Part 0. Take integers

```math
p\ge2,\qquad K\ge1,\qquad N=p+K,\qquad \gamma=(2p+1)/(2p-1).
```

Suppose $`a_m\ge0`$ for $`m\ge N-2`$, with at least one strict inequality. With $`\log0=-\infty`$ assume

```math
\log a_m\le -\tfrac12(\log\gamma)m^2+O(m\log(m+2)).
```

Suppose the entire function $`R`$ below is a polynomial of degree at most $`K-1`$, possibly zero. Set

```math
\begin{aligned}
  R(u)&=\sum_{m\ge N-2}(-1)^m a_m X_m(u),&
  C(v)&=\tfrac12(-1)^{p+1}v^2 R(-v)=\sum_{k=1}^K c_k v^{k+1},\\
  F(u)&=\sum_{m\ge N-2}a_m u^{m+2},&
  G(u)&=\sum_{m\ge N-2}a_m(m+2)!\thinspace u^{m+3}.
 \end{aligned}
```

**Theorem.** Under these hypotheses the following hold.

1. We have $`c_K\gt 0`$. In particular, $`R`$ has degree exactly $`K-1`$.
2. Fix $`K`$ and $`0\lt R_0\lt K`$. Along any such family of kernels as $`p\to\infty`$, we have $`F(R_0)/c_K\to0`$ uniformly. An explicit upper bound is $`O_{K,R_0}(p^{4K+2}(R_0/K)^p)`$, with the threshold allowed to depend on $`K,R_0`$.

In the second assertion the coefficient sequence may vary with $`p`$. The constant in the growth bound only enters convergence for each individual function. The final estimate is independent of it.

For $`p=2,3`$, the two sets of explicit weights in Appendix E prove the first assertion. Sections 2 through 6 below assume $`p\ge4`$ throughout, with no upper bound on the layer.

### 2. The exterior domain, the angle and the two endpoints

In what follows $`X`$ is a real variable and $`Z`$ a conformal map, distinct from the matrices of Part 0. In the open upper half-plane take the curve

```math
P(X)=(1+e^{-X})^{-1},\quad z(X)=P(X)(X+i\pi).
```

Here $`P`$ without a subscript denotes a real scalar function. Write the boundary parametrization $`z(X)`$ also as $`w(X)`$. As $`X`$ goes from $`-\infty`$ to $`+\infty`$ along this arc, the modulus strictly increases and the argument strictly decreases. Monotonicity of the modulus is precisely the inequality $`T\gt 0`$ of Appendix A, which uses only explicit real formulas. On the sphere the region at height $`\gt \pi`$ lies in the Jordan domain $`\mathcal D`$ bounded by the arc and the negative real axis. By the Riemann mapping theorem and the boundary extension theorem for Jordan domains, choose

```math
Z:\mathcal D\longrightarrow\mathbb H,\qquad Z(0)=0,\quad
  Z(\infty)=\infty,\qquad\Phi=-1/Z,\quad H=\log\Phi .
```

The map $`Z`$ is negative on the negative real axis and positive on the curve. Both open banks are regular analytic boundaries, so local analytic reflection applies and the derivative never vanishes there. The imaginary part of $`H`$ lies in $`(0,\pi)`$.
Write $`\zeta=-\log(-w)=\xi+i y`$, so $`y=\pi-\arg w`$. In these coordinates $`H`$ maps

```math
0\lt y\lt Y(\xi),\qquad Y(\xi(x))=\arg(x+i\pi),\quad
     \xi(x)=\log(1+e^x)-\tfrac12\log(x^2+\pi^2)
```

onto a horizontal strip. Denote its real and imaginary parts by $`V,v`$. On the lower bank $`y=0`$ we have $`v=0`$, and on the upper bank $`y=Y`$ we have $`v=\pi`$. Write

```math
A(\xi)=V(\xi,0),\qquad B(x)=V(\xi(x),Y(\xi(x))).
```

Both functions are strictly increasing, with strictly positive derivatives.

**An angle argument independent of endpoint asymptotics of derivatives.** The function $`Y`$ decreases. On the nonempty part of the strip with height reduced by $`h`$ consider the difference $`v(\xi,y+h)-v(\xi,y)`$. On the region admitting a right translation by $`h`$ consider $`v(\xi+h,y)-v(\xi,y)`$, where $`h\gt 0`$. Both differences are bounded and nonnegative on the respective boundaries. Hence $`v_y,v_\xi\ge0`$, and both derivatives are strictly positive by the strong minimum principle for harmonic functions, since $`v`$ cannot be constant or depend only on $`y`$. For comparison of bounded harmonic functions on an unbounded strip, on the vertical cuts $`\xi=\pm R`$ add a large constant times $`\cos((y-\pi/2)/3)\exp((\pm\xi-R)/3)`$ and let $`R\to\infty`$.

Thus $`\theta=\arg H_\zeta=\arg(v_y+i v_\xi)`$ is a bounded harmonic function taking values in $`(0,\pi/2)`$. Its value is zero on the lower bank and $`\arctan(-Y')`$ on the upper bank. With $`X=-x`$ write $`\alpha(X)=\pi/2+\arctan(X/\pi)=Y`$. The angle on the upper bank is exactly

```math
\alpha(X+1+e^X)-\alpha(X)\le0.37\alpha(X).
```

This equality follows because $`H'(z(X))z'(X)`$ is negative real and $`dw/d\zeta=-w`$. One can also subtract the angles directly using $`Y'=-\pi/T`$. See Appendix A, Section 1 for the scalar inequality. The maximum principle gives

```math
0\le\theta\le0.37y. \qquad\text{(1)}
```

Given a point $`(\xi_{\ast},y_{\ast})`$ in the interior or on the upper bank, put $`\beta=.37`$ and set

```math
\xi(y)=\xi_{\ast}+\big(\log\cos(\beta y_{\ast})-\log\cos(\beta y)\big)/\beta,
 \qquad 0\le y\le y_{\ast}.
```

On descending, $`\xi`$ decreases while $`Y(\xi)`$ increases, so the path stays in the domain. Along it, $`dV/dy=v_y\tan(\beta y)-v_\xi\ge0`$, giving

```math
V(\xi_{\ast},y_{\ast})\ge A\big(\xi_{\ast}+\log\cos(\beta y_{\ast})/\beta\big).
```

At an upper bank point we obtain $`B(x)\ge A(\xi(x)+\log\cos(\beta Y)/\beta)`$. At a point on the seam we get the comparison needed for Appendix C.

**Normalization.** As $`\xi\to-\infty`$ we have $`X=-x\to+\infty`$. Hence $`\pi-Y=O(e^\xi)`$ and on the upper bank $`\theta\le\pi/T=O(e^\xi)`$. Compare $`v-y`$ and $`\theta`$ with the positive harmonic function $`C e^{\xi/2}\cos((y-\pi/2)/2)`$. Increasing $`C`$ on a fixed right cross section and treating the left end as before gives

```math
|v-y|+\theta=O(e^{\xi/2})
```

uniformly up to both banks. Reflect $`v-y`$ oddly across the lower bank. Interior estimates for harmonic functions on disks of fixed radius give $`A'(\xi)-1=O(e^{\xi/2})`$. Adjust the positive scale factor of $`Z`$ so that $`A(\xi)=\xi+O(e^{\xi/2})`$. Integrating $`0\le -V_y=v_\xi=v_y\tan\theta`$ along vertical lines gives $`V-A=O(e^{\xi/2})`$. Thus

```math
Z(w)=w(1+O(|w|^{-1/2}))\qquad(|w|\to\infty). \qquad\text{(2)}
```

This is the only endpoint estimate needed for the representation of the inverse map in Appendix B.

As $`\xi\to+\infty`$ we have $`x\sim\xi`$ and $`\pi/Y(\xi)\sim \xi`$. Given $`0\lt \epsilon\lt 1`$, take a half-strip sufficiently far to the right and use the harmonic functions

```math
((1-\epsilon)\xi-C)y,\qquad ((1+\epsilon)\xi+C)y
```

as lower and upper bounds, respectively, for $`v`$. Comparison on the two banks is immediate. On the fixed left cross section take $`C`$ sufficiently large, since $`v/y`$ has a finite limit at the lower bank. Both comparison functions are bounded in this half-strip, so the same vertical barriers apply. Taking derivatives at the lower bank gives $`A'(\xi)=v_y(\xi,0)\sim\xi`$. Integrating $`0\le -V_y\le v_y\tan(.37Y)`$ along vertical lines gives $`V=A+O(Y)`$ uniformly up to both banks. Thus

```math
V\sim\xi^2/2,\qquad B(x)\sim x^2/2. \qquad\text{(3)}
```

### 3. Positive mass in the half-plane

First take an arbitrary real polynomial

```math
\Pi(t)=\prod_{\nu=1}^J\frac{\rho_\nu-t}{1+\rho_\nu},
        \qquad \rho_\nu\ge0,\qquad 0\le J\le K-1.
```

Repeated roots and empty products are allowed. Write $`G(u)=\sum_{n\ge N+1}G_nu^n`$, with $`G_n=(n-1)!a_{n-3}\ge0`$. Put $`W=Z^{-1}`$ and define

```math
h(t)=(-t)^p\Pi(t)e^{t-w}G(-1/w),\qquad t=Z(w).
```

On the negative bank $`h(-r)\gt 0`$. Below, $`R`$ locally denotes a radius and $`z`$ the complex variable in a local inversion, distinct from the polynomial $`R(u)`$ and the boundary parametrization $`z(X)`$.

Put $`a=\pi/2`$ and $`w=-R e^{-iy}`$, so $`y=\pi-\arg w`$ and $`\xi=-\log R`$. Divide the upper $`t`$-half-plane into inner and outer regions along $`\Gamma=Z(\lbrace |w|=a\rbrace \cap\mathcal D)`$, where $`t=Z(w)`$. Its endpoints are $`-r_0=Z(-a)`$ and $`t_0=Z(ia)`$. Parametrize the arc by $`y\in[0,a]`$. Along it $`|t|`$ increases with $`y`$, so $`|t|\le t_0`$. Indeed, $`d\log|t|/dy=v_\xi\gt 0`$ on the open arc. At the negative-axis endpoint $`y=0`$ this derivative is zero.

**Local inversion**

Since the boundary curve has strictly increasing modulus, for $`R\le a`$ we have $`0\le y\le a`$ on the entire closed inner region. Excluding $`w=0`$, there is an analytic branch

```math
z+w=w e^z,\qquad \Im z\lt 0 ,
```

On the positive bank $`w=(-x+i\pi)/(1+e^x),\space x\ge0`$ it takes exactly the value $`z=x-i\pi`$.

To prove this write $`q=z+w`$ and solve

```math
q-\log q=w-\log w,\qquad
 b=\pi-y-R\sin y\ge0,\qquad q=(b+\theta)(\cot\theta-i),\quad 0\lt \theta\lt \pi.
```

Take the argument in the logarithm of $`w`$ from above and that of $`q`$ to be $`-\theta`$. The required real-part equation is

```math
F_b(\theta):=(b+\theta)\cot\theta-\log\frac{b+\theta}{\sin\theta}
 =-R\cos y-\log R .
```

Its derivative is

```math
F_b'=-\frac{((b+\theta)\cot\theta-1)^2}{b+\theta}-(b+\theta)\lt 0 .
```

For $`b\gt 0`$ the endpoint limits are positive and negative infinity. The case $`b=0`$ occurs only at $`R=y=a`$. The limit at zero is then 1, also above the required real part. Thus the solution is unique with the two specified logarithm branches and $`\Im q\lt 0`$. Uniqueness under $`\Im z\lt 0`$ alone is not asserted. Since $`q\ne1`$ we have local analyticity. Uniqueness makes the branches compatible and $`-\Im z=\pi-y+\theta`$. On the positive bank substitute $`q=-e^x w`$, with argument $`-y`$, so $`\log q-\log w=x-i\pi=q-w`$. Near zero $`|q|=O(1+|\log R|)`$, since $`|\Im q|\le2\pi`$, $`|q|\ge b\ge1`$ for sufficiently small $`R`$, and $`\Re q=-R\cos y-\log R+\log|q|`$.

**Gamma kernel with a phase.** For $`n\ge2`$ put $`p_n(u)=u^{n-1}e^{-u}/(n-1)!`$. When $`\Im s\lt 0`$ and $`\vartheta`$ is real,

```math
V_n(s,\vartheta)=
 \sum_{\ell\ge0} e^{i\ell\vartheta}
         \left(\frac{s}{s-2\pi i\ell}\right)^n
 =\int_0^\infty\frac{p_n(u)}{1-\exp(i\vartheta+2\pi i u/s)}\thinspace du,
 \qquad \Re V_n(s,\vartheta)\gt \frac12 . \qquad\text{(G1)}
```

Termwise integration gives the identity by the Gamma integral. The exchange follows from integrability of $`p_n(u)/(1-e^{-d u})`$, where $`d=2\pi|\Im s|/|s|^2\gt 0`$. The real-part bound follows since for $`|\zeta|\lt 1`$ we have $`\Re(1-\zeta)^{-1}\gt 1/2`$. When $`\Im s=0,\space s\ne0`$ the weak inequality follows by continuity of the series, since on bounded sets the terms with $`\ell\ge1`$ are bounded uniformly by a constant times $`\ell^{-2}`$.

Put $`A_0=-w`$, a local quantity distinct from the real function $`A(\xi)`$, and $`\lambda=-2\pi i/z`$, so $`\Re\lambda\gt 0`$. The exact phase is $`-2\pi A_0/z`$. Although $`A_0/z`$ is real on the positive bank, its imaginary part is strictly positive on the negative bank. Directly extending the phased series there would give exponential growth overwhelming power decay. The terms would not even tend to zero. We continue only the **integral** in (G1), defining

```math
\begin{aligned}
 T_n(w)&=\int_0^\infty\frac{p_n(u)}{1-\exp(-\lambda(u-A_0))}\thinspace du,\\
 f_{\mathrm{in}}(t)&=(-t)^p\Pi(t)e^{t-w}
              \sum_{n\ge N+1} G_n(-1/w)^n T_n(w),\\
 f_{\mathrm{out}}(t)&=(-t)^p\Pi(t)e^{t-w}
              \sum_{n\ge N+1} G_n(-1/w)^n V_n(-w,0)\\
 &=(-t)^p\Pi(t)e^{t-w}
              \sum_{\ell\ge0}G(-1/(w+2\pi i\ell)).
 \end{aligned} \qquad\text{(G2)}
```

Denote the piecewise function by $`f`$. The inner piece uses $`R\lt a`$ and the outer piece $`R\gt a`$. The poles of the first integrand are $`u=A_0+kz,\space k\in\mathbb Z`$. In the inner region with $`0\lt y\le Y(\xi)`$ the poles for $`k\ge0`$ are strictly below the real axis and those for $`k\le-1`$ are strictly above it, since $`\Im(A_0-z)=b+\theta\gt 0`$. On compact subsets the denominator is bounded away from zero and it tends to 1 uniformly for large $`u`$, giving analyticity. At the negative bank only $`u=A_0`$ approaches the positive half-axis from below. Bending the path locally upward there gives analytic continuation from this side. On compact arcs away from zero these deformations increase the bound on $`T_n`$ by at most a fixed constant to the power $`n`$. Since $`G`$ is entire the series on each piece converges locally normally up to the open banks and the seam. The outer identity follows directly since $`G`$ has nonnegative coefficients supported on $`n\ge N+1`$.

**Half-residue and sign on the negative bank.** At $`w=-R,\space 0\lt R\le a`$ take the limit $`A_0=R-i0`$. The kernel at $`u=R`$ has residue $`1/\lambda=i z/(2\pi)`$. The small upper semicircle runs clockwise from left to right and gives

```math
T_n(-R)=\mathrm{PV}\int_0^\infty
       \frac{p_n(u)}{1-e^{-\lambda(u-R)}}du+\frac z2 p_n(R).
```

Here $`\Re z=\log(|q|/R)\gt 0`$, since $`|q|\ge b+\theta\gt \pi`$. After subtracting $`1/2`$, the real part of the kernel is an odd function of $`u-R`$ and is strictly positive for $`u\gt R`$. Also for $`0\lt v\lt R`$ we have

```math
\log\frac{p_n(R+v)}{p_n(R-v)}
 = (n-1)\log\frac{1+v/R}{1-v/R}-2v
 \ge 2v\big((n-1)/R-1\big)\gt 0
```

because $`n\ge p+K+1\ge6`$. Pairing $`R\pm v`$ in the principal value therefore leaves a strictly positive integrable remainder. The density difference is $`O(v)`$, canceling the simple singularity. The part with $`u\gt 2R`$ is positive too. Thus $`\Re T_n(-R)\gt 1/2`$. This argument accounts for the pole encountered in passing from the real phase to the negative bank. For the outer piece take the real-axis limit of (G1). In sum, on both pieces of the negative axis,

```math
\Re f(-r)\ge h(-r)/2\gt 0 . \qquad\text{(G3)}
```

**At zero.** As $`R\to0`$ the inversion estimate gives $`\Re z\to+\infty`$ and $`|z|=O(1+|\log R|)`$. In (G2) turn the positive real integration ray counterclockwise to $`\arg u=\pi/4`$. The poles for $`k\le-1`$ are in the left half-plane and those for $`k\ge0`$ below the axis, with an upper detour understood for $`y=0`$, so the deformation crosses no poles. Since $`\arg\lambda\in(-\pi/2,0)`$, we have exponential decay on the large arc, justifying the deformation. On the ray write $`u=v e^{i\pi/4}`$. Then $`|u-A_0|\ge v/\sqrt2`$. For $`v\ge4R`$,
$`\Re(\lambda(u-A_0))\ge(1/\sqrt2-1/4)|\lambda|v`$ and the reciprocal denominator is bounded by $`C(1+|z|/v)`$. For $`v\lt 4R`$ use $`|1-e^{-u'}|\ge |u'|/2`$ for sufficiently small $`u'=\lambda(u-A_0)`$ to get the same bound. Thus

```math
|T_n(w)|\le C(\sqrt2)^n(1+|\log R|).
```

By Gaussian decay,
$`\log^+ G(\sqrt2 e^\xi)\le\xi^2/(2\log\gamma)+o(\xi^2)`$. Use a coefficient slightly below $`\log\gamma`$ to absorb $`O(m\log(m+2))`$ and the factorial, complete the square and let the coefficient tend back to its original value. By $`\log\gamma=2\mathrm{arctanh}(1/(2p))\gt 1/p`$, $`|t|=e^{-V}`$ and (3) we have $`f,h=O(|t|^\epsilon)`$ for some $`\epsilon\gt 0`$. Here uniformity up to the banks is needed only for each individual kernel.

**Extra factor at infinity.** With the probability measure $`\mu`$ and function $`\omega`$ of Appendix B, put

```math
H_0(t)=\frac{e^{t-W(t)}}{-t},\qquad
        c=\exp\big(-\int\log s\thinspace d\mu(s)\big).
```

Then $`0\lt c\lt \infty`$. At zero this follows from $`\omega(1)\lt \infty`$. At infinity, since $`\Re W(s)=X(s)P(X(s))\ge s-\omega(s)`$ for all sufficiently large positive $`s`$, we get
$`1-P(X(s))\le e^{1.553}(s+1)e^{-s}`$, giving logarithmic integrability. Since $`|1-t/s|\le1+|t|/s`$, in the closed upper half-plane for $`|t|\ge1`$ we have

```math
|H_0(t)|\le e^{\omega(|t|)}/|t|\le 3e^{1.553}.
```

Fix $`0\lt \phi\lt \pi`$ and let $`t=R e^{i\phi}`$. Then

```math
H_0(t)=c\thinspace \exp\bigg(\int\log(1-s/t)\thinspace d\mu(s)\bigg)\longrightarrow c.
```

Indeed, substitute $`\log(1-t/s)=\log(-t)-\log s+\log(1-s/t)`$ in Appendix B (2), continuing the branches from the negative axis. On a fixed ray $`|1-s/t|`$ lies between $`\sin\phi`$ and $`1+s`$ for $`R\ge1`$, so dominated convergence applies. On the negative axis $`H_0`$ is real. On the positive axis its phase is $`\pi(1-P(X(t)))=O(te^{-t})`$.

In the closed upper half-plane as $`t\to\infty`$ we have $`h=O(1/|t|)`$ and

```math
f_{\mathrm{out}}(t)=iC_\infty H_0(t)+O(|t|^{-1/2}),\qquad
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

Replace the series by the integral from zero to infinity. The absolute integral of the first derivative controls the error, since $`|w+2\pi i y|^2\ge|w|^2+4\pi^2 y^2`$ for $`y\ge0`$. The higher terms of $`G`$ together are also $`O(|w|^{-N-1})`$. Substitute $`e^{t-W(t)}=(-t)H_0(t)`$. For $`p+J=N-1`$ the sign $`(-1)^{p+J+1+N+1}=-1`$ combines with $`1/i`$ to give positive $`i`$, and we use (2). This covers $`a_{N-2}=0`$ as well. In particular, on the real axis $`\Re f(t)=O(|t|^{-1/2})`$. By boundedness and raywise convergence on the large semicircle, the limit of $`\Re\int f(t)\thinspace dt/t`$ is $`-\pi L_\infty`$ with $`L_\infty=cC_\infty\ge0`$. Uniform raywise convergence over the closed half-plane is unnecessary.

**Piecewise Cauchy formula.** Write

```math
L=\int_{\mathbb R}|\Re f(t)|\frac{dt}{|t|},\quad
 J_{\ast}=\int_\Gamma |f_{\mathrm{in}}-f_{\mathrm{out}}|\thinspace \frac{|dt|}{|t|},
 \quad M=L+J_{\ast},\quad H_{\ast}=\int_0^\infty h(-r)\thinspace \frac{dr}{r},\quad
 P_{\ast}=\int_0^\infty(\Re f(t))_+\thinspace \frac{dt}{t}.
```

Apply the truncated Cauchy integral to $`f(\zeta)/\zeta`$ on each piece and take real parts. The small inner arc gives a vanishing contribution. The large outer arc contributes $`-\pi L_\infty`$ in the limit. The real axis contributes $`2P_{\ast}-L`$ and the difference of the two traces integrated along the arc has absolute value at most $`J_{\ast}`$. If $`B_-`$ denotes the integral of the real part on the negative bank and $`A_+`$ the integral of its absolute value on the positive bank, then

```math
2P_{\ast}-L=\pi L_\infty+\epsilon,\quad |\epsilon|\le J_{\ast},
 \qquad B_-\le A_++J_{\ast} .
```

By (G3) and $`L=A_++B_-`$ we have $`H_{\ast}\le 2B_-\le M`$. Also $`L\le2P_{\ast}+J_{\ast}`$, so

```math
0\lt M\le2(P_{\ast}+J_{\ast}). \qquad\text{(5)}
```

Integrate $`f(\zeta)/(\zeta(\zeta-u))`$ over the partitioned upper half-plane and add the reflected integral over the lower half-plane, changing only the numerator to $`\overline{f(\bar\zeta)}`$. The denominator retains the parameter $`u`$, so there is no pole at $`u`$ in the lower half-plane. If $`u`$ lies in the upper half-plane outside the arc, the only residue comes from $`u`$. The large and small arcs of both half-annuli give vanishing contributions. Since the two real boundaries have the same direction, we obtain

```math
\frac{f_{\mathrm{out}}(u)}u=\frac1{\pi i}\int_{\mathbb R}
       \frac{\Re f(t)}{t(t-u)}\thinspace dt+\mathcal J(u). \qquad\text{(6)}
```

Here $`\mathcal J`$ is the sum of the two oriented seam integrals. On each arc the integrand is the difference of the two traces times $`d\zeta/(2\pi i\thinspace \zeta(\zeta-u))`$, with reflection for the lower arc. Thus, if $`d_\pm`$ denote the distances from $`u`$ to the upper and lower arcs, for $`j=0,1`$ we have

```math
|\mathcal J^{(j)}(u)|\le\frac{J_{\ast}}{2\pi}
             (d_+^{-1-j}+d_-^{-1-j}) .
```

Orient the upper contour positively and the lower one negatively to get the same direction on the real axis. Both seams stay away from zero. At their endpoints the two branches are separately bounded, so small detours give no extra residues.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](02-kernels.md) / [Next](04-sign.md)
