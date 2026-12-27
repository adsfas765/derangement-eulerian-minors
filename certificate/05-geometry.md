**The eight-layer certificate route** / 5 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](04-sign.md) / [Next](06-near.md)

## Appendix A. Global derivative estimates and explicit cusp bounds

In the coordinates of Part II, put

```math
\begin{gathered}
 D=x^2+\pi^2,\quad \sigma=(1+e^{-x})^{-1},\quad T=D\sigma-x,\qquad
 \xi=\xi(x)=\log(1+e^x)-\tfrac12\log D,\quad \xi_x=T/D,\\
 Y=Y(\xi)=\arg(x+i\pi),\qquad q=q(\xi)=\pi/Y .
 \end{gathered}
```

We use $`q`$ here only as a geometric quantity. A subscript $`x`$ denotes differentiation in $`x`$. Primes on $`A,Y,q`$ indicate differentiation in $`\xi`$, while a prime on $`B`$ indicates differentiation in $`x`$. Write $`\zeta=-\log(-w)=\xi+i y`$, $`H=V+iv=\log\Phi(w)`$, $`0\le y\le Y(\xi)`$, with the negative real axis as the lower bank. Thus

```math
V(\xi,0)=A(\xi),\quad V(\xi,Y)=B(x),\quad
             v(\xi,0)=0,\quad v(\xi,Y)=\pi.
```

### 1. Statements

On the entire real axis,

```math
\begin{gathered}
  1\le A',\qquad q-0.003Y^2\le A'\le q+\min(1,Y^2/8),\\
  0\lt B'(x)\le (q+0.006Y^2)\frac{T}{D}\Big(1+\frac{\pi^2}{T^2}\Big),
      \qquad |A''|\le 1.2+0.9Y\lt 5, \qquad\text{(1)}\\
  0\le A(\xi(x))-B(x)\le\pi\tan(0.4Y),\\
      B(x)\ge A(\xi(x)+2.5\log\cos(0.4Y)).
 \end{gathered}
```

and when $`x\ge100`$,

```math
x\le A'(\xi(x))\le x+4/x,\quad
       |A'(\xi(x))-q|\le 1/q^2,\quad |A''(\xi(x))|\le1.3,
       \qquad 0\le A(\xi(x))-B(x)\le5/x. \qquad\text{(2)}
```

These derivative bounds are independent of the kernel and the multiplier.

### 2. Scalar inequalities on the curve

Differentiate directly and write $`T_x=2x\sigma+D\sigma(1-\sigma)-1`$. Then

```math
Y'=-\pi/T,\quad q'=q^2/T,\quad
 q''=\frac{q^2}{T^3}(2qT-DT_x),\qquad
 U=6-(Y^2)''=6-\frac{2\pi^2}{T^2}\left(1+\frac{DT_x}{qT}\right).
```

The inequalities needed are

```math
\begin{gathered}
  T\gt 3.4,\quad 0\lt q'\lt 1.2,\quad |q''|\lt 0.8,\quad
  U\gt 0,\quad -0.003 U\lt q''\lt U/8,\quad
  q''\lt 6q^2/\pi^2,\quad (q^2)''\gt 0 . \qquad\text{(3)}
 \end{gathered}
```

For $`x\le-16`$ write $`z=-x`$. From $`\sigma\le e^{-z}`$ we get $`T\ge z`$, $`-1\lt T_x\lt 0`$ and $`1\lt q\lt 1.07`$. The last bound uses $`\arctan(\pi/z)\lt \pi/z`$. Hence $`0\lt q''\lt 1.15(2.14/z^2+1.04/z)\lt 0.09`$ and $`U\gt 6-20/z^2`$, proving (3).

For $`x\ge32`$ we have

```math
x\lt q\le x+4/x,\quad 0.968 D\lt T\lt D,\quad 0\lt T_x\lt 2.01x .
```

The first bound follows from $`\arctan v\ge v-v^3/3`$ and the others use $`1-\sigma\le e^{-x}`$. The key cancellation removes two high powers,

```math
2qT-DT_x=2(q-x)T+D-2x^2-D^2\sigma(1-\sigma).
```

with right-hand side between $`-1.01D`$ and 0. Thus $`0.98\lt q'\lt 1.05`$, $`-1.2/x^2\lt q''\lt 0`$ and $`U\gt 5.9`$, giving (3) here as well.

On the closed interval $`[-16,32]`$ we supply an [integer-only interval verification with outward rounding](../checks/Main/cusp.py). Run `python -I -B -S checks/Main/cusp.py`. The entire output is

~~~
Verified [-16,32], (leaves, max depth) = (244, 11)
~~~

Every interval endpoint is an integer multiple of $`10^{-13}`$. Round the four basic operations down or up as appropriate, first checking strict positivity of the denominator for division. Since $`q,\sigma`$ are increasing, use the endpoints of each subinterval to bound them. For the exponential, divide the nonpositive argument by 32, evaluate the Taylor polynomial of degree 18 and enlarge the interval by one grid unit. The remainder is at most $`1/19!`$. Then square five times. For $`\arctan`$ use reciprocation or subtraction of $`\pi/4`$ to bring the argument within $`1/2`$ in absolute value. After 22 terms the remainder is at most $`2^{-45}/45`$, so again enlarge by one unit. Use Machin's formula for $`\pi`$. Evaluate the preceding formulas on the whole subinterval, accepting only if every test in (3) passes and otherwise bisecting. In the code $`q'\gt 0`$ follows from $`T\gt 3.4`$ and $`q\gt 0`$, and the test for $`(q^2)''`$ uses half its value. A depth limit of 25 triggers an error on failure. The verification covers the entire continuous interval.

### 3. Boundary derivatives

Compare the harmonic function $`v`$ with

```math
qy-c\thinspace y(Y^2-y^2),\qquad qy+C\thinspace y(Y^2-y^2)
      \qquad (c=0.003,\space C=1/8).
```

These agree on both boundaries and have Laplacians $`(q''+cU)y\ge0`$ and $`(q''-CU)y\le0`$, respectively. Thus

```math
-c y(Y^2-y^2)\le v-qy\le C y(Y^2-y^2). \qquad\text{(4)}
```

In each unbounded-domain comparison one can use the two vertical sections and the positive harmonic barriers $`C_0\cos((y-\pi/2)/3)\exp(\pm(\xi\mp R)/3)`$. Enlarge the constants at $`\xi=\pm R`$ and let $`R\to\infty`$, since the comparison functions are bounded in the domain. We also have $`y\le v`$ since $`Y\le\pi`$. Moreover,

```math
v\le q y + y(1-q^2 y^2/\pi^2).
```

The right-hand side of the second estimate again agrees on both banks, with Laplacian $`(q''-6q^2/\pi^2)y-(q^2)''y^3/\pi^2\le0`$. One-sided derivatives at the lower bank yield all the bounds for $`A'=v_y(\xi,0)`$ in (1). On the upper bank $`v_\xi=-Y'v_y`$, so $`B'=\xi_x(1+(Y')^2)v_y(\xi,Y)`$. Taking downward difference quotients at the upper bank in the lower bound of (4) yields the estimate for $`B'`$ in (1).

By (1) in Part II, $`0\le\arg H_\zeta\le0.4 y`$. Thus along a vertical segment

```math
0\le -V_y=v_\xi\le v_y\tan(0.4Y).
```

Integration along the segment gives the bound on $`A-B`$. The radial path in Part II works for every $`X=-x`$, and its endpoint on the negative real axis has modulus $`e^{-\xi}\cos(0.4Y)^{-5/2}`$. Since $`V`$ does not increase along the path, the last estimate in (1) follows.

### 4. Second derivatives and sharper bounds at the far end

Fix $`\xi`$ and put $`Y_0=Y(\xi)`$. Since $`|Y'|\lt 1`$, odd reflection across the lower bank extends $`v`$ to the closed disk centered at $`(\xi,0)`$ with radius $`R=Y_0/2`$. The harmonic remainder

```math
E(h,y)=v(\xi+h,y)-(q(\xi)+q'(\xi)h)y
```

satisfies, by (3) and (4),

```math
|E(h,y)|\le |y|\bigl((Y_0+|h|)^2/8+0.4h^2\bigr).
```

Its mixed derivative is $`E_{hy}(0,0)=A''-q'`$. Use the $`\sin 2\theta`$ coefficient in the Fourier expansion on the circle, substituting $`h=R\cos\theta,\space y=R\sin\theta`$, to get

```math
\begin{aligned}
 |A''-q'| &\le \frac{2}{\pi R^2}\int_0^{2\pi}
                      |E(h,y)\sin 2\theta|\thinspace d\theta\\
 &\le\frac{16}{\pi R}\left(
     \frac{Y_0^2}{24}+\frac{\pi Y_0R}{64}
             +\frac{2R^2}{15}(1/8+0.4)\right)\lt 0.9Y_0.
 \end{aligned}
```

The three integrals in the first quadrant are $`\int\sin^2\theta\cos^j\theta\thinspace d\theta=1/3,\pi/16,2/15`$ for $`j=1,2,3`$, respectively. This gives the remaining bound in (1).

For $`x\ge32`$ we already have $`q''\lt 0`$, so $`v-qy`$ is subharmonic. With left endpoint $`\xi_{32}=\xi(32)`$ use $`e^{-(\xi-\xi_{32})}\sin y`$ as a majorant. The comparison on the left follows from $`0\le y\le Y(\xi_{32})\lt 0.1`$ and (4). It is immediate on the banks, and the argument at infinity is as before. Thus

```math
-0.003Y^2\le A'-q\le e^{-(\xi-\xi_{32})}.
```

Since $`\xi_x\gt 0.968`$, for $`x\ge100`$ we have $`e^{-0.968(x-32)}(x+4/x)^2\lt 1`$, whose left-hand side decreases on this interval. Also,
$`v-v^3/3\le\arctan v\le v-v^3/3+v^5/5`$ applied at $`v=\pi/x`$ gives $`x+3/x\le q\le x+3.4/x`$. These bounds and (1) yield (2), using $`\tan(0.4Y)\le 0.41Y`$ for $`Y\le\pi/100`$ directly from $`\sin u\le u,\space \cos u\ge1-u^2/2`$. $`\square`$

## Appendix B. Integral representation of the inverse map and angle bounds

### 1. Two one-dimensional bounds for the inverse map

In the notation of Part II, let $`w=z(X)=P(X)(X+i\pi)`$, $`t=Z(w)`$, $`P(X)=(1+e^{-X})^{-1}`$. We refer to these definitions as (1) in this appendix.

Write $`W=Z^{-1}`$. On the positive real axis $`W(t)=z(X(t))`$, where $`X(t)`$ increases strictly from $`-\infty`$ to $`+\infty`$. Let $`\mu`$ be the probability measure on $`(0,\infty)`$ with distribution function $`P(X(t))`$. Then

```math
W(v)=v-\int_0^\infty\log(1-v/s)\thinspace d\mu(s),\qquad
 W'(v)=1+\int_0^\infty\frac{d\mu(s)}{s-v}\quad(\Im v\gt 0), \qquad\text{(2)}
```

The logarithm is real for negative real $`v`$. Indeed, $`\Im(W(v)-v)`$ has boundary values $`\pi P(X(t))`$ on the positive half-axis and zero on the negative half-axis. By (2) in Part II it is $`O(|v|^{1/2})`$ at infinity. Thus it is the Poisson integral of these bounded boundary data. After subtracting this integral, the difference extends continuously to zero on the whole real axis including $`v=0`$, hence admits odd reflection in the real axis. An entire harmonic function of sublinear growth is constant. Writing the boundary data as $`\int\pi{\mathbf{1}}_{t\gt s}d\mu(s)`$, the harmonic extension of each step is $`-\arg(1-v/s)`$. Differentiate the harmonic extensions of the steps in the interior first, then use the Cauchy-Riemann equations. This requires no prior finiteness assumption on the logarithmic moment. The derivative bound $`1/\Im v`$ gives the second formula of (2). Integrate along the negative axis from $`-a`$ to $`-r`$ and let $`a\downarrow0`$. Monotone convergence and $`W(0)=0`$ give

```math
-W(-r)=r+\omega(r),\qquad
                \omega(r)=\int\log(1+r/s)d\mu(s)\lt \infty .
```

Analytic continuation gives the first formula. We can also take boundary values of the real part on the positive half-axis since $`\mu`$ has a bounded continuous density on every compact subinterval there.

**Radial bounds.** For $`r\gt 0`$,

```math
\omega(r)\le 1.98+\log(r+2),\qquad
       \Re W(t)\ge t-\omega(t)\quad(t\gt 0). \qquad\text{(3)}
```

The second bound follows from $`|1-t/s|\le1+t/s`$. For the first, use $`a(t)=\Re W(t)=X(t)P(X(t))\ge-0.28`$ since the maximum of $`u-0.28(1+e^u)`$ on $`u\ge0`$ is $`\log(1/0.28)-1.28\lt 0`$. Thus

```math
\omega(r)=t-a(t)+
                \int\log\frac{r+s}{|s-t|}\thinspace d\mu(s) .
```

For $`t=1+\cos\theta`$ average uniformly over $`\theta\in[0,\pi]`$. For fixed $`s`$,

```math
\frac1\pi\int_0^\pi \log|s-1-\cos\theta|\thinspace d\theta
 =-\log2+
 \left\lbrace \begin{array}{ll}
 0,&0\le s\le2,\\
 \log(s-1+\sqrt{s(s-2)}),&s\gt 2 .
 \end{array}\right.
```

Factor $`z^2-2(s-1)z+1`$ on the unit circle using its two roots and use the fact that the circular mean of $`\log|z-b|`$ equals $`\log^+|b|`$. For $`s\gt 2`$ the argument of the logarithm on the second line is at least $`s/2`$, so the averaged logarithmic ratio is at most $`\log(2(r+2))`$. On $`0\le t\le2`$ the original kernel is bounded below by a constant depending on $`r`$, so we can add a constant and interchange the integrals. Now $`1+0.28+\log 2\lt 1.98`$ gives (3).

**Angle bound.** For $`a,b\gt 0`$,

```math
0\lt \arg W'(a+ib)\le \pi/a . \qquad\text{(4)}
```

Since (2) gives a positive imaginary part for $`W'`$, its argument is bounded and harmonic, with zero boundary value on the negative half-axis. On the positive half-axis,

```math
\theta(t)=\arg z'(X(t))=\arg(X(t)+1+e^{X(t)}+i\pi)
```

which decreases strictly to zero. By the Poisson formula for bounded harmonic functions and monotone convergence,

```math
\int_0^\infty\theta(t)dt
   =\lim_{b\to\infty}\pi b\arg W'(ib)=\pi .
```

The last step uses $`b/(s-ib)\to i`$ in (2) and dominated convergence. Write $`\theta`$ as an integral of indicators of its superlevel intervals $`(0,L)`$. For fixed $`a,b`$ we have

```math
\int_0^L\frac{b\thinspace ds}{(s-a)^2+b^2}\le\frac{\pi L}{a}.
```

For $`L\ge a`$ simply extend to the entire axis. For $`L\le a`$ the left-hand side as a function of $`L`$ is convex on $`[0,a]`$ and vanishes at zero. Another application of the Poisson formula gives (4).

### 2. Rational verification of the upper-bank angle

We now prove the angle bound used in Part II,

```math
\alpha(X+1+e^X)\le1.37\alpha(X),\qquad
           \alpha(X)=\pi/2+\arctan(X/\pi).
```

For $`X=-s\le-3`$, since $`1+e^{-s}\le c=1.05`$ and $`\alpha(-s)\ge\sin\alpha(-s)`$,

```math
\frac{\alpha(X+1+e^X)-\alpha(X)}{\alpha(X)}
     \le\frac{c\sqrt{s^2+\pi^2}}{(s-c)^2+\pi^2}\lt 0.37 .
```

The last fraction satisfies the bound at $`s=3`$ and its derivative has the sign of
$`-s^3+(c^2-\pi^2)s+2c\pi^2\lt 0`$. For $`X\ge3`$ use $`1.37\alpha(3)\gt \pi`$. Divide the middle range into 600 intervals, using a lower bound on $`\alpha`$ at the left endpoint and an upper bound on $`\alpha(X+1+e^X)`$ at the right endpoint on a grid of step $`1/100`$. Thus in Part II, Section 2 we may take $`\beta=.37`$. The path comparison there gives

```math
t\le -Z(-R),\qquad
       R=|w|\cos(\beta\alpha(X))^{-1/\beta}.
```

Since $`t`$ increases with $`X`$, on $`X\le-1.2`$ it suffices to check at $`X=-1.2`$ that $`R\lt 1.1`$ in order to obtain $`t\lt 1.1`$. Here we use $`-W(-s)\ge s`$.

The function **initial_checks** in [near_check.py](../checks/D/near_check.py) verifies these finite comparisons with rational arithmetic. For the exponential with $`0\le x\le16`$ take a Taylor sum through degree 20 at $`x/16`$, add twice the term of degree 21 for the upper bound, then raise to the sixteenth power. Use reciprocals for negative arguments. Reduce the arctangent argument by sign change, reciprocation and subtraction of $`\pi/4`$ to absolute value at most $`1/2`$. After 17 terms the next term bounds the remainder. Use Machin's formula for pi and a Taylor polynomial of degree 6 for the cosine lower bound. Compare integer powers to handle fractional powers. The geometry from Appendix A up to this point uses only one explicit curve and assumes no signs for the minors of the derangement or Eulerian matrix.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](04-sign.md) / [Next](06-near.md)
