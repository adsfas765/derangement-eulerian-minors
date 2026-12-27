**Gamma integrals with a phase** / 5 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](04-sign.md) / [Next](06-seam.md)

## Appendix A. Boundary angles and harmonic comparison on a transverse arc

In the coordinates of Part II put

```math
\begin{gathered}
 D=x^2+\pi^2,\quad \sigma=(1+e^{-x})^{-1},\quad T=D\sigma-x,\qquad
 \xi=\xi(x)=\log(1+e^x)-\tfrac12\log D,\quad \xi_x=T/D,\\
 Y=Y(\xi)=\arg(x+i\pi),\qquad q=q(\xi)=\pi/Y .
 \end{gathered}
```

Only in this section does $`q`$ denote this geometric quantity. The subscript $`x`$ indicates differentiation with respect to $`x`$. Primes on $`A,Y,q`$ denote differentiation with respect to $`\xi`$, and primes on $`B`$ with respect to $`x`$. Write $`\zeta=-\log(-w)=\xi+i y`$, $`H=V+iv=\log\Phi(w)`$, $`0\le y\le Y(\xi)`$, with the negative real axis as the lower bank. Thus

```math
V(\xi,0)=A(\xi),\quad V(\xi,Y)=B(x),\quad
             v(\xi,0)=0,\quad v(\xi,Y)=\pi.
```

First consider the real variables alone. For $`x\lt 0`$ we clearly have $`T\gt 0`$. For $`x\ge0`$ the inequality $`e^x\ge1+x`$ gives

```math
\sigma-\tfrac12\ge x/(4+2x)\ge x/D,\qquad
 \tfrac12\le\xi_x\lt 1,\qquad |Y'|=\pi/T\le 2/\pi .
```

### 1. A one-variable comparison of boundary angles

For every real $`X`$ we have

```math
\alpha(X+1+e^X)\lt c\thinspace \alpha(X),\qquad
 \alpha(X)=\pi/2+\arctan(X/\pi),\quad c=1.37 .
```

Only one minimum needs to be located. Let $`f`$ be the right side minus the left and put $`B_0=1+e^X`$. Since $`\alpha'(X)=\pi/(X^2+\pi^2)`$, the sign of $`f'`$ is that of

```math
g(X)=c B_0(B_0+2X)+(X^2+\pi^2)(c-1-e^X)
```

On the nonnegative half-line, $`g(0)\lt 0`$ and all Taylor coefficients of positive degree are positive. Expand directly for the linear and quadratic terms. For $`k\ge3`$,

```math
g^{(k)}(0)=c(2^k+2+2k)-\pi^2-k(k-1)\gt 0
```

The successive differences on the right are $`c(2^k+2)-2k\gt 0`$. Hence $`g`$ is strictly increasing on this half-line with a unique zero $`X_{\ast}`$.

On the negative half-line set $`H(s)=-e^s g(-s)`$. Its expansion is

```math
H(s)=s^2+\pi^2+2c(s-1)-c e^{-s}
       -e^s\lbrace (c-1)(s^2+\pi^2)+c(1-2s)\rbrace .
```

The coefficients of degrees zero through two are positive. For $`k\ge3`$,

```math
-H^{(k)}(0)=(c-1)(k(k-1)+\pi^2)+c(1-2k+(-1)^k).
```

The right side is negative for $`k=3,4,5`$, positive for $`k=6,7`$ and thereafter increasing within each parity class. Hence $`H(s)/s^5`$ decreases strictly on $`s\gt 0`$ from positive infinity to negative infinity. Thus $`f`$ first increases and then decreases on the negative half-line, with $`f(-\infty)=0`$. It suffices to prove $`f(X_{\ast})\gt 0`$.

Substitution of $`3.14159\lt \pi\lt 3.14160`$, $`1.4918\lt e^{0.4}\lt 1.4919`$ and $`1.5068\lt e^{0.41}\lt 1.5069`$ gives $`g(0.4)\lt -0.01`$ and $`g(0.41)\gt 0.01`$. By monotonicity of $`\alpha`$,

```math
f(X_{\ast})\ge c\thinspace \alpha(0.4)-\alpha(1.41+e^{0.41})\gt 2.325-2.320\gt 0 .
```

For the first term use $`\arctan z\ge z-z^3/3`$. For the second use $`\arctan z=\pi/4+\arctan((z-1)/(z+1))`$ and $`\arctan(-u)\le -u+u^3/3`$ for $`u\ge0`$. The two exponential bounds follow from the Taylor polynomials of degree eight with geometric bounds on the tails.

### 2. An upper bound on the transverse arc

Let $`\xi_0=-\log(\pi/2)`$. On $`\xi=\xi_0`$ we need $`v\le2.6y`$. Throughout the strip we have

```math
v\le y+3.2e^{(\xi-\xi_0)/2}\sin(y/2).
```

Both sides are harmonic and their difference, left minus right, is bounded above. The barriers on the cross sections from Part II thus reduce the check to the upper bank. Write $`d=\sqrt{x^2+\pi^2}`$. After squaring, the required upper-bank inequality is exactly

```math
4d^2(\pi-Y)^2\le 3.2^2\pi(1+e^x)(d-x).
```

For $`x\le0`$ use $`\pi-Y\le(\pi/2)\sin Y=\pi^2/(2d)`$ and $`d-x\ge\pi`$. For $`x\ge0`$ use $`\pi-Y\le\pi/2+x/\pi`$, $`d-x=\pi^2/(d+x)`$ and $`d\le\pi+x^2/(2\pi)`$. It suffices to show

```math
\frac4{\pi^3}(\pi/2+x/\pi)^2(x^2+\pi^2)(\pi+x+x^2/(2\pi))
              \le 3.2^2(1+e^x).
```

By direct expansion the ratios of the coefficients of degrees 0 through 6 on the left to the corresponding coefficients of $`1+e^x`$ are less than $`5,7.2,6.4,6.4,5.8,4.1,1.6`$, respectively. On the transverse arc use $`\sin(y/2)\le y/2`$ to conclude.

## Appendix B. Integral representation of the inverse map and radial comparison

### 1. The inverse map and two one-dimensional bounds

Retain the boundary parameters from Part II,

```math
P=P(X)=(1+e^{-X})^{-1},\quad w=z(X)=P(X)(X+i\pi),\qquad t=Z(w)\gt 0. \qquad\text{(1)}
```

Put $`W=Z^{-1}`$. Along the positive real axis $`W(t)=z(X(t))`$, with $`X(t)`$ increasing strictly from $`-\infty`$ to $`+\infty`$. Let $`\mu`$ be the probability measure on $`(0,\infty)`$ with distribution function $`P(X(t))`$. Then

```math
W(v)=v-\int_0^\infty\log(1-v/s)\thinspace d\mu(s),\qquad
 W'(v)=1+\int_0^\infty\frac{d\mu(s)}{s-v}\quad(\Im v\gt 0), \qquad\text{(2)}
```

The logarithm is real for negative real $`v`$. Indeed, $`\Im(W(v)-v)`$ has boundary value $`\pi P(X(t))`$ on the positive half-line and zero on the negative half-line. By (2) of Part II it is $`O(|v|^{1/2})`$ at infinity. It is therefore the Poisson integral of these bounded boundary values. After subtraction of the integral, odd reflection across the real axis gives an entire harmonic function of sublinear growth, hence a constant. Writing the boundary values as $`\int\pi{\mathbf{1}}_{t\gt s}d\mu(s)`$, we have $`-\arg(1-v/s)`$ for the harmonic extension of each step. Differentiation at interior points with the derivative bounded by $`1/\Im v`$ gives the second formula in (2). Integrate along the negative axis from $`-a`$ to $`-r`$ and let $`a\downarrow0`$. Monotone convergence and $`W(0)=0`$ give

```math
-W(-r)=r+\omega(r),\qquad
                \omega(r)=\int\log(1+r/s)d\mu(s)\lt \infty .
```

Analytic continuation gives the first formula. The real part has boundary values on the positive half-line as well, since $`\mu`$ has a continuous bounded density on every compact subinterval.

**Radial bounds.** For $`r\gt 0`$,

```math
\omega(r)\le 1.553+\log(r+1),\qquad
       \Re W(t)\ge t-\omega(t)\quad(t\gt 0). \qquad\text{(3)}
```

The latter follows from $`|1-t/s|\le1+t/s`$. The next section proves the former.

### 2. Simultaneous improvements on both banks by beta averaging

Retain $`W,\mu,\omega`$ from Appendix B. Put $`P_+(t)=\mu(0,t)`$, so

```math
A_+(t)=\Re W(t)=P_+(t)\log\frac{P_+(t)}{1-P_+(t)}
 = t-\int\log|1-t/s|\thinspace d\mu(s).
```

In this section $`P`$ without an argument means $`P_+(t)`$. We need only the following tangent inequality

```math
A_+(t)\ge\alpha P_+(t)-.91,\qquad\alpha=\pi/\sqrt3.
```

Indeed, the function $`v\log(v/(1-v))`$ is strictly convex. Its tangent of slope $`\alpha`$ has intercept $`-b`$, where $`b+\log b=\alpha-1`$. Substitution of $`.91`$ shows that $`b\lt .91`$.

Put

```math
C_0(u)=-\log|1-u|+\tfrac12\log(1+u+u^2)
 -\sqrt3\left(\arctan\frac{2u+1}{\sqrt3}-\frac\pi6\right).
```

Then for $`r\gt 0`$ and any $`u\gt 1`$,

```math
\boxed{\space \omega(r)\le1.553+\log(r+1),\qquad
 t\le u\lbrace A_+(t)+.91+P_+(t)C_0(u)\rbrace .\space }
```

The right side of the second bound is known explicitly, since the positive-bank parameter $`X`$ gives $`A_+(t)=XP,\space P=(1+e^{-X})^{-1}`$ without requiring inversion for $`t`$.

**Proof.** For $`R\gt 0`$ let

```math
d\lambda(x)=\frac{\sqrt3}{2\pi}\frac{dx}{x^{2/3}(R-x)^{1/3}},
 \qquad 0\lt x\lt R .
```

This is a probability measure. Its Cauchy transform is $`H(z)=\int(z-x)^{-1}d\lambda(x)=z^{-2/3}(z-R)^{-1/3}`$, with the branch asymptotic to $`1/z`$ at infinity. For real $`z\gt R`$ substitute $`x=Ry/(1+y)`$ and continue analytically. In particular on $`(0,R)`$ we have $`\Re H(x+i0)=\alpha\lambda'(x)`$.

For a real exterior point $`b\notin[0,R]`$ put $`d=1/H(b)`$ and take $`\mathrm d\lambda_b(x)=d\thinspace \mathrm d\lambda(x)/(b-x)`$ as a new probability measure. Its mean is $`b-d`$ and its transform is $`(1-dH(z))/(z-b)`$. Let

```math
J_b(s)=\log|b-s|-\int\log|x-s|\thinspace d\lambda_b(x)
            -\alpha\thinspace \lambda_b([s,R]).
```

This is constant on $`0\lt s\lt R`$. The principal value derivative of the logarithmic potential is the real part of the new Cauchy transform and cancels the other two terms. Near an interior point subtract the value of the density at that point before differentiating. The density of $`\lambda_b`$ belongs to $`L^{4/3}(0,R)`$, and translations of the logarithmic kernel on finite intervals are continuous in $`L^4`$. Holder's inequality gives continuity at both endpoints and a uniform bound for the integral of the absolute value. On $`s\gt R,\space s\ne b`$,

```math
J_b'(s)=\frac{d H(s)}{s-b},\qquad J_b(+\infty)=0.
```

Write $`v=(b/(b-R))^{1/3}\gt 0`$. Since $`d=b/v`$, integration gives

```math
J_b(R)=-\mathrm{PV}\!\int_R^\infty \frac{d H(s)}{s-b}\thinspace ds
       =\mathrm{PV}\!\int_0^v \frac{3y}{1-y^3}\thinspace dy=C_0(v),
```

Here we use $`y=v(1-R/s)^{1/3}`$. For $`b\gt R`$ the logarithmic singular parts agree on both sides of $`b`$, justifying the principal value above.

Average the positive-bank real-part formula in $`x`$ against $`\lambda_b`$ and bound below by the tangent to obtain

```math
\int\log|1-b/s|\thinspace d\mu(s)
       \le b-d+.91+\int J_b(s)\thinspace d\mu(s).
```

Interchanging integrals is legitimate since $`\omega(1)\lt \infty`$, the logarithmic potential is continuous and bounded on finite intervals, and for $`s\gt 2R`$ the function $`\log|1-x/s|`$ is uniformly bounded.

For $`b=-r`$ take $`R=3`$. Then $`d=-r/v`$ and $`J_b`$ decreases for $`s\gt R`$. Thus

```math
\omega(r)\le .91+r/v-r+C_0(v),\qquad v=(r/(r+3))^{1/3}.
```

The derivative of the right side with respect to $`r`$ is $`(1+3/r)^{1/3}-1\ge1/(1+r)`$. Hence after subtracting $`\log(1+r)`$ the difference increases to $`.91+1+\tfrac12\log 3-\pi/(2\sqrt3)\lt 1.553`$.

For $`b=t`$ take $`R=t(1-u^{-3})`$. On $`R\lt s\lt t`$ the function $`J_b`$ decreases and on $`s\gt t`$ it increases to zero. Its integral against $`\mu`$ is therefore at most $`P_+(t)C_0(u)`$. Substitution of $`d=t/u`$ makes the left side $`t-A_+(t)`$ and gives the second formula. This completes the proof.

**Angle bound for the inverse map.** For $`a,b\gt 0`$,

```math
0\lt \arg W'(a+ib)\le \pi/a . \qquad\text{(4)}
```

By (2), $`W'`$ has positive imaginary part, so its argument is bounded and harmonic. The boundary value vanishes on the negative half-line. On the positive half-line the function

```math
\theta(t)=\arg z'(X(t))=\arg(X(t)+1+e^{X(t)}+i\pi)
```

decreases strictly to zero. By the Poisson formula for bounded harmonic functions and monotone convergence,

```math
\int_0^\infty\theta(t)dt
   =\lim_{b\to\infty}\pi b\arg W'(ib)=\pi .
```

The last step uses $`b/(s-ib)\to i`$ in (2) and dominated convergence. Decompose $`\theta`$ by superlevel sets as an integral of indicators of intervals $`(0,L)`$. For fixed $`a,b`$,

```math
\int_0^L\frac{b\thinspace ds}{(s-a)^2+b^2}\le\frac{\pi L}{a}.
```

For $`L\ge a`$ extend the integral to the whole line. For $`L\le a`$ the left side as a function of $`L`$ is convex on $`[0,a]`$ and vanishes at zero. Another application of the Poisson formula gives (4).

**Angle comparison.** For $`A,v\gt 0`$,

```math
\arg W'(A+iv)\le\min\left\lbrace \frac{\pi}{A+v},\frac1v\right\rbrace . \qquad\text{(C2)}
```

The second bound follows since the integral of the boundary argument is $`\pi`$, so it suffices to consider $`v\le A/(\pi-1)`$. With the same superlevel decomposition of the boundary argument it suffices to prove

```math
\int_0^L \frac{v\thinspace dh}{(h-A)^2+v^2}\le \frac{\pi L}{A+v}.
```

For $`0\lt L\le A`$ the integral is convex in $`L`$ and at most $`\pi L/(2A)`$. For $`L=A+u,\space u\ge0`$ it is at most $`\pi-\arctan(v/u)\le\pi-v/(u+v)`$. This suffices since
$`v(A+v)\ge\pi v^2\ge\pi(v-u)(v+u)`$.

### 3. A radial lower bound at the far end

We use this only for $`t\ge12`$. Put $`U(t)=1.553+\log(1+t)`$. By (3), $`X\ge XP\ge t-U(t)\gt 7.8`$, so $`P\gt .999`$. For $`y\ge2\pi P`$ let $`r_{\ast}=-Z(-|w+iy|)`$. Then $`r_{\ast}\gt .6t`$. Indeed, evaluating at $`t=12`$ and comparing derivatives gives

```math
XP\ge t-U(t)\gt .92t-3.2,\qquad .6t+U(.6t)\lt .674t+2.78.
```

Hence

```math
|w+iy|^2\ge(XP)^2+(3\pi P)^2\gt 
 (.92t-3.2)^2+9.4^2\gt (.674t+2.78)^2 .
```

The last comparison expands to a quadratic with positive leading coefficient and negative discriminant. The result follows from $`-W(-.6t)\le .6t+U(.6t)`$.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](04-sign.md) / [Next](06-seam.md)
