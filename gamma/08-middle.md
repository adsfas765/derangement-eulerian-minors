**Gamma integrals with a phase** / 8 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](07-translates.md) / [Next](09-tail.md)

## Appendix D (continued)

### 3. Middle range for the first pair of shifts

Retain the notation of (5), (6) and (8) of Part II and Appendices B and C. Assume $`p\ge4`$. In this section and the next we normalize $`M`$ to 1 and use only $`H_{\ast}\le1`$ and $`J_{\ast}\le .2H_{\ast}`$. We shall prove

```math
\int_3^{12}|\mathcal F(2\pi)-\mathcal F(2\pi P)|\thinspace \frac{dt}{t}\lt .075.
```

The key is to fix $`t`$ and compare the effects of each root of the multiplier on the negative-bank and interior formulas simultaneously. On the first two intervals compare the endpoints directly. On the remaining intervals also exploit the short distance between shifts.

#### 1. The two banks and interior points

Write $`P=P(X),\space w=P\cdot(X+i\pi),\space t=Z(w)`$. Let

```math
b=w+iy,\quad u=Z(b)=t+\delta+iY,\quad D=\log(|u|/t),\quad s=\delta/Y.
```

For $`t\ge3`$ we have $`X\gt 0`$. Indeed, by the path comparison after (1) in Part II, at $`X=0`$ we have

```math
t_0+\omega(t_0)\le(\pi/2)\cos(.37\pi/2)^{-1/.37},\qquad
 2t_0\le t_0+\omega(t_0),
```

where $`t_0=Z(i\pi/2)`$ and the second inequality uses (3) of Appendix B. Thus $`t_0\lt 1.28`$. On the transverse arc the maximum of $`|Z|`$ is $`t_0`$ since $`V_y=-v_\xi\lt 0`$. The vertical ray $`y\gt 0`$ stays in the domain because the real part on the upper bank increases strictly for $`X\gt 0`$ and is nonpositive for $`X\le0`$. By $`du/dy=i/W'(u)`$, the function $`\Re Z`$ increases strictly. By (4) of Appendix B we then have $`\arg W'(u)\le\pi/t\lt \pi/2`$, so $`Y`$ also increases.

Let $`F_0(u)=f_{\mathrm{out}}(u)/u`$. For $`j=0,1`$, (6) of Part II gives

```math
|F_0^{(j)}(u)|\le\frac{1.024}{\pi Y^{1+j}}.
```

The distance to the lower arc is at least $`Y`$ and to the upper arc at least $`\sqrt{t^2+Y^2}-1.28\ge Y\sqrt{1-(1.28/t)^2}`$. Since $`L+J_{\ast}=1`$, the correction factor for the two arcs is at most $`1+.1((1-(1.28/3)^2)^{-1}-1)\lt 1.024`$.

Fix any negative-bank radius $`r\gt 0`$. A root at $`t`$ makes the entire pair of shifts zero, so we exclude this case. Count roots with multiplicity and put

```math
a=p+\#\lbrace \rho_\nu\lt t\rbrace ,\quad B_{\ast}=\sum_{\rho_\nu\gt t}\log\frac{\rho_\nu+r}{\rho_\nu-t},
 \quad m(r)=p+\sum_\nu\frac{r}{r+\rho_\nu},
```

```math
L_u=(t/|u|)^p|\Pi(t)/\Pi(u)|,\qquad L_r=(t/r)^p|\Pi(t)|/\Pi(-r).
```

For $`0\lt s\lt 1`$,

```math
m(r)\le a+B_{\ast},\quad \log L_r\le-a\log(r/t)-B_{\ast},
 \quad \log L_u\le-aD+B_{\ast}\phi,\quad
 \phi=\frac{\delta}{t+r}+\frac{s^2}{4(1-s^2)}. \qquad\text{(D3.1)}
```

For the first two bounds use $`\log(1+x)\ge x/(1+x)`$ and $`(t-\rho)/(r+\rho)\le t/r`$ root by root. For small roots in the third bound use $`|u-\rho|/(t-\rho)\ge |u|/t`$. For $`\rho\gt t`$ put $`h=\rho-t,\space x=\delta/h,\space b'=\delta/(t+r),\space c=(1-s^2)/s^2`$. It suffices to consider

```math
1\gt T=|u-\rho|^2/h^2=1-2x+(2+c)x^2\ge e^{-2x}+cx^2.
```

Hence $`\log T+2x\ge T-e^{-2x}\ge cx^2`$. Also using $`\log(1+x/b')\ge2x/(2b'+x)`$ gives

```math
\frac{\log(h/|u-\rho|)}{\log(1+(t+r)/h)}
 \le (1-cx/2)(b'+x/2)\le b'+1/(4c).
```

This proves (D3.1).

The identity including the phase is

```math
\mathcal F(y)=
 \frac{(-t)^p\Pi(t)}{(-u)^p\Pi(u)}\thinspace  e^{t-u}uF_0(u).
```

Also $`\Re W'(u)\ge1-1/(2Y)`$ by taking real parts termwise in (2) of Appendix B. Thus for $`Y\gt 1/2`$,

```math
\begin{aligned}
 |\mathcal F(y)|&\le \frac{1.024}{\pi Y}\thinspace t e^{-\delta+D}L_u,\\
 |\mathcal F'(y)|&\le\frac{1.024}{\pi(Y-.5)}\thinspace t e^{-\delta+D}L_u
 \left(\frac1Y+\left|1+\frac{p-1}{u}\right|
             +\sum_\nu\frac1{|u-\rho_\nu|}\right).
 \end{aligned} \qquad\text{(D3.2)}
```

Here differentiating $`e^{t-u}`$ contributes the 1 inside the absolute value. For any $`\rho\gt t`$,

```math
\frac{1}{|u-\rho|\log(1+(t+r)/(\rho-t))}
 \le \sqrt{\left(\frac1{2Y}+\frac{s}{t+r}\right)^2+\frac1{(t+r)^2}}. \qquad\text{(D3.3)}
```

Use $`\log(1+x)\ge 2x/(2+x)`$, substitute $`\rho-t=(\rho-t-\delta)+\delta`$ and apply Cauchy-Schwarz.

#### 2. Negative-bank tangents and derivatives

Retain $`D_{mn},c_{mn}`$ from (C4) of Appendix C and write $`I_{mn}=\int_0^\infty D_{mn}(v)\thinspace dv/v`$. Put $`b_{\ast}=W_-(r)`$, $`\lambda=r\omega'(r)\in(0,1)`$, $`e=(r+\lambda)/b_{\ast}\in(0,1)`$ and $`k=m+\lambda`$. The two tangents give

```math
\frac{D_{mn}(r)}{I_{mn}}\le
 P_{k,n}:=\frac{e^k(1-e)^{n-k}}{\mathrm B(k,n-k)}
 \le\sqrt{\frac{k(1-k/n)}{2\pi}}\le\sqrt{\frac{m+1}{2\pi}}.
```

Here $`e`$ is the tangent parameter. For the real-parameter bound put
$`T(x)=\Gamma(x)\exp(x)x^{1/2-x}`$. By Stirling's formula and the recurrence,

```math
\log[T(x)/\sqrt{2\pi}]
 =\sum_{j\ge0}\left[(x+j+1/2)\log(1+1/(x+j))-1\right].
```

The terms are positive and decreasing by $`\log(1+1/v)\gt 2/(2v+1)`$ and $`\log(1+1/v)\lt (1/v+1/(v+1))/2`$, respectively, the latter being the trapezoidal upper bound. Thus $`T(n)/(T(k)T(n-k))\le 1/\sqrt{2\pi}`$. Maximizing $`P_{k,n}`$ at $`e=k/n`$ gives the bound used here and proves (C4) as well. By the beta recurrence,

```math
\frac{nD_{mn}(r)}{b_{\ast} I_{mn}}\le\frac{k}{r+\lambda}P_{k+1,n+1}
 \le \frac{(m+1)\sqrt{m+2}}{r\sqrt{2\pi}} .
```

Suppose $`|b+2\pi i j|\ge b_{\ast}L_j,\space L_j\ge1`$ and write $`\sigma=\sum_{j\ge0} L_j^{-6}`$. Since $`n\ge p+K+1\ge6`$, the sum of the moduli costs only a factor $`\sigma`$. Also

```math
\exp(t-XP-\omega(r))\le \exp(\omega(t)-\omega(r))\le\max(1,t/r).
```

Writing $`A_r(m)=\sqrt{m+1}+(m+1)\sqrt{m+2}/r`$, we have

```math
\begin{aligned}
 |\mathcal F(y)| &\le \frac{\sigma\max(1,t/r)}{\sqrt{2\pi}}L_r\sqrt{m(r)+1},\\
 |\mathcal F'(y)|&\le \frac{\sigma\max(1,t/r)}{\sqrt{2\pi}}L_r A_r(m(r)).
 \end{aligned} \qquad\text{(D3.4)}
```

Indeed, termwise differentiation introduces a factor bounded by $`1+n/|b+2\pi i j|`$. Rewrite each of the two single-term bounds as a lower bound on $`I_{mn}`$. Normalize $`c_{mn}D_{mn}(r)`$ and $`nc_{mn}D_{mn}(r)`$ separately to probability distributions. Since $`c_{mn}`$ is a product of two coefficients, $`m`$ has mean $`m(r)`$ under both distributions. Apply Jensen's inequality to the convex functions $`1/\sqrt{m+1}`$ and $`1/((m+1)\sqrt{m+2})`$, then use $`\sum c_{mn} I_{mn}=H_{\ast}\le1`$. Alternatively, first use $`|\Pi(t)|\le\Pi(-t)`$ and compare integrals termwise. In the derivative bound we may then replace $`L_r A_r(m(r))`$ by $`\sup_{m\in\mathbb Z,\space m\ge4}(t/r)^m A_r(m)`$.

#### 3. Geometric lower bounds in the middle range

For $`t\in[A,B]`$ and $`2\pi P\le y\le2\pi`$ use the following table. The last column bounds the integral over the whole interval.

|$`A`$|$`B`$|$`x_0`$|$`r_0`$|$`Y_{\ast}`$|$`d`$|$`Q`$|Upper bound|
|---:|---:|---:|---:|---:|---:|---:|---:|
|3|3.5|1.09|3.94|4.53|.43|.8|.0116|
|3.5|4|1.40|4.40|5.07|.45|.8|.0103|
|4|5|1.71|4.80|5.47|.39|.9|.0228|
|5|6|2.35|5.45|6.10|.37|.9|.0122|
|6|8|3.03|5.95|6.42|.26|1|.0120|
|8|10|4.56|6.75|6.71|.19|1|.0038|
|10|12|6.26|7.58|6.73|.14|1|.0009|

Write $`U(v)=1.553+\log(1+v)`$, $`u_{\ast}=1+1/(A-1.5)`$ and

```math
P_0=P(x_0),\quad b_0=P_0\sqrt{x_0^2+9\pi^2},\quad
 h_0=2\pi(1-P_0),\quad H=\pi(3P_0-1),\quad R=r_0/B,\quad z=Y_{\ast}/B.
```

The entries satisfy

```math
u_{\ast}\lbrace P_0(x_0+C_0(u_{\ast}))+.91\rbrace \lt A,\qquad r_0+U(r_0)\lt b_0.
```

The bounds for the two banks in Appendix B, Section 2 and monotonicity of $`t(X)`$ give $`X\gt x_0`$ and $`r=-Z(-b_0)\gt r_0`$. Use this $`r`$ in (D3.1) and (D3.4) throughout the interval.

By (2) of Appendix B, $`\Im(W(u)-u)`$ is the integral of $`-\arg(1-u/v)`$ against $`d\mu(v)`$. The integrand is at most $`\pi-\arg u`$ and for $`v\lt t`$ at least $`\pi/2`$. Thus

```math
3.8\lt H\le H+\arctan\frac{Y}{t+\delta}\le Y
 \le \pi(P+2)-\pi P/2\le5\pi/2.
```

On the upper bank $`\theta(v)=\arg W'(v)`$ decreases and has integral $`\pi`$, as shown in Appendix B, Section 2. For $`c\ge t\gt 0`$ and $`v\gt 0`$,

```math
\arg W'(c+iv)\le\min\left(\frac1v,\frac{\pi/t+\theta(t)}2\right).
```

The first bound follows from the upper bound for the Poisson kernel. For the second, on $`(0,t)`$ the Poisson kernel increases while $`\theta`$ decreases, so the weighted average there is at most the uniform average $`\le\pi/t`$. Its mass is at most $`1/2`$, and on the remainder the argument is at most $`\theta(t)\le\pi/t`$.

Let

```math
\alpha=\frac12\left(\frac\pi A+\arctan\frac{\pi}{x_0+1+e^{x_0}}\right),\qquad
 \ell_0=\left\lbrace \begin{array}{ll}1.5&A\lt 4,\\2&4\le A\lt 6,\\3&A\ge6,\end{array}\right.
 \quad L(v)=\ell_0\tan\alpha+\log(v/\ell_0)+.28/\ell_0^2 .
```

Along the vertical ray $`d\Re Z/dY=\tan\arg W'(u)`$. From 0 to $`\ell_0`$ use $`\alpha\lt 1`$. Beyond that point use $`\tan(1/v)\le1/v+.56/v^3`$, which follows from positivity of the power series coefficients of the tangent and $`\tan1\lt 1.56`$. Thus $`\delta\le L(Y)`$. The table entries satisfy

```math
Y_{\ast}\lt H+\arctan\frac{Y_{\ast}}{B+L(Y_{\ast})},\qquad L(Y_{\ast})\gt 1.
```

As a function of $`Y_{\ast}`$ on $`[H,5\pi/2]`$, the right side has derivative at most $`1/B`$. Combining this with the lower bound for $`Y`$ above gives $`Y\gt Y_{\ast}`$. Also $`L(v)/v`$ decreases for $`v\ge Y_{\ast}`$, so

```math
s\le S:=L(Y_{\ast})/Y_{\ast}\lt .63,\qquad \delta\le L(5\pi/2).
```

The phase factor $`e^{-\delta}`$ requires a lower bound on $`\delta`$ as well. Comparing real parts in (2) of Appendix B,

```math
\delta=\int\log\frac{|u-v|}{|t-v|}\thinspace d\mu(v).
```

For $`v\lt t`$ the integrand is at least $`D`$. For $`t\lt v\le t+2`$ it is at least $`\log(Y/2)\gt \log2`$. It can be negative only for $`v-t\gt (\delta^2+Y^2)/(2\delta)\ge Y`$, in which case it is at least $`-\delta/(v-t)\gt -1`$ by $`Y\gt \delta`$ and $`1-2x+2x^2\ge e^{-2x}`$. For $`v\ge A+2`$, (3) of Appendix B gives $`X(v)\ge v-U(v)\gt 0`$. Thus if we set

```math
p_1=P(A+2-U(A+2)),\quad \epsilon=\exp(U(A+Y_{\ast})-A-Y_{\ast}),\qquad
 D_0(v)=\tfrac12\log((1+v)^2+z^2),
```

then $`\delta\ge p_1\min(\log2,D_0(\delta/B))-\epsilon`$. The values of $`d`$ in the table satisfy

```math
d\lt p_1\min(\log2,D_0(d/B))-\epsilon .
```

As $`d`$ increases the right side has slope at most $`1/B`$, so $`\delta\gt d`$.

#### 4. Integration over an entire interval

On the first two intervals bound the difference by the sum of the endpoint moduli. On the five intervals with $`A\ge4`$ use the derivative and the spacing bound

```math
2\pi(1-P)\le h_0\exp[-c(t-A)],\qquad
 c=\left\lbrace \begin{array}{ll}.48&4\le A\lt 6,\\ .66&A\ge6.\end{array}\right.
```

Indeed, put $`C=C_0(u_{\ast}),\space x_1=\max(x_0,2-C)`$. For $`X\ge x_0`$ we have $`X+C\gt 1`$, so the derivative of $`P(X)(X+C)`$ is at most $`1+e^{-X}(X+C-1)\le1+e^{-x_1}(x_1+C-1)`$. Hence

```math
t-A\le u_{\ast}[1+e^{-x_1}(x_1+C-1)](X-x_0),\qquad
 c\lt \frac{P_0}{u_{\ast}[1+e^{-x_1}(x_1+C-1)]}.
```

Now use $`(\log(1-P))'=-P\le-P_0`$. For a uniform formula take $`c=0`$ on the first two intervals. Put $`\gamma=1`$ for $`A\lt 8`$ and $`\gamma=0`$ for $`A\ge8`$.

**Interior estimate.** If $`B_{\ast}\le Qa`$ then $`Q\phi\le f\thinspace \delta/t`$, where

```math
f=Q\left(\frac1{1+R}+\frac{S}{4z(1-S^2)}\right),\qquad
 \kappa=\sqrt{\left(\frac1{2Y_{\ast}}+\frac{S}{A+r_0}\right)^2+\frac1{(A+r_0)^2}} .
```

The bracket in the derivative bound (D3.2) is at most

```math
T(a)=\sqrt{1+\frac2{\sqrt{1+Y_{\ast}^2}-1}}+\frac{a-2}{Y_{\ast}}+\kappa Qa .
```

Here $`|1+2/u|^2=1+4(\Re u+1)/|u|^2`$. Maximization over $`\Re u`$ gives the radical. For the remaining $`(p-3)/|u|`$ and the small roots use $`1/Y_{\ast}`$, and for the large roots use (D3.3).

Take $`v_0=d/B,\space v_1=L(5\pi/2)/A`$, so that $`v=\delta/t\in[v_0,v_1]`$. Using

```math
\beta=\min_{j=0,1}\frac{1+v_j}{(1+v_j)^2+z^2},\qquad
 g=D_0(v_0)-fv_0-(f-\beta)_+(v_1-v_0)
```

gives $`D-Q\phi\ge D_0(v)-fv\ge g`$, since $`D_0'`$ takes its minimum at an endpoint. On every interval of the table,

```math
g\gt \frac{1/Y_{\ast}+\kappa Q}{T(4)},\qquad 4f\lt A .
```

Thus $`T(a)e^{-(a-4)g}\le T(4)`$. In the function bound we may also take $`a=4`$ directly. By (D3.1),

```math
e^{-\delta+D} L_u
 \le e^{-(a-4)g}\exp[-\delta-3D+4f\delta/t]
 \le e^{-(a-4)g}\thinspace \mathcal B(t),
```

```math
\mathcal B(t)=\exp(-d+4fd/t)
 \left(\frac{t^2}{(t+d)^2+Y_{\ast}^2}\right)^{3/2}.
```

In the last step $`4f\lt t`$, so substituting $`\delta=d,\space Y=Y_{\ast}`$ gives an upper bound. Direct differentiation gives

```math
\frac{d\log\mathcal B(t)}{d\log t}
 \ge\frac{3(Y_{\ast}^2+d(A+d))}{(B+d)^2+Y_{\ast}^2}-\frac{4fd}{A}\gt \gamma .
```

Hence by (D3.2) the modulus of the difference for the full pair of shifts is at most $`(t/B)^{1+\gamma}e^{-c(t-A)}U_C`$, where

```math
U_C=\frac{1.024B}{\pi}\exp[-d-3D_0(v_0)+4fv_0]
 \left\lbrace \begin{array}{ll}
  2/Y_{\ast} & A\lt 4,\\
  h_0T(4)/(Y_{\ast}-.5)& A\ge4 .
 \end{array}\right.
```

**Negative-bank estimate.** If $`B_{\ast}\gt Qa`$ then $`|b+2\pi ij|\ge P_0\sqrt{x_0^2+(3+2j)^2\pi^2}`$. Taking the tangent to the radical at $`j=0`$ gives

```math
\frac{|b+2\pi ij|}{b_0}\ge1+\frac{6\pi^2j}{x_0^2+9\pi^2}\ge1+.46j .
```

The integral bound from the midpoint rule for convex functions gives $`\sigma\le1+(1+.46/2)^{-5}/(5\cdot .46)\lt 1.16`$. Substitute (D3.1) into (D3.4). First use $`m(r)\le a+B_{\ast}`$. Then $`A_{r_0}(a+B_{\ast})e^{-B_{\ast}}`$ decreases with $`B_{\ast}`$, allowing us to replace $`B_{\ast}`$ by $`Qa`$. The same argument applies to the term containing only $`\sqrt{m(r)+1}`$. Set $`q=Q+\log R\gt .5`$. Then

```math
(t/r)^a e^{-Qa}\le (t/B)^a e^{-qa}.
```

Since $`A_{r_0}((1+Q)a)/a^{3/2}`$ and $`a^{3/2}e^{-qa}`$ both decrease for $`a\ge4`$, we may take $`a=4`$. Also $`4\ge1+\gamma`$, so the modulus of the difference is at most $`(t/B)^{1+\gamma}e^{-c(t-A)}U_R`$, where $`m_{\ast}=4(1+Q)`$ and we take

```math
U_R=\frac{1.16\max(1,1/R)}{\sqrt{2\pi}}e^{-4q}
 \left\lbrace \begin{array}{ll}
 2\sqrt{m_{\ast}+1}& A\lt 4,\\
 h_0 A_{r_0}(m_{\ast})& A\ge4 .
 \end{array}\right.
```

**Combination.** Since $`(t/B)^\gamma`$ and $`e^{-c(t-A)}`$ are monotone in opposite directions, the uniform average of their product is at most the product of their averages. The integral over the entire interval is therefore at most

```math
\mathcal W\max(U_C,U_R),\qquad \mathcal W=\frac{1-(A/B)^{1+\gamma}}{1+\gamma}\thinspace 
 \frac{1-e^{-c(B-A)}}{c(B-A)},
```

Take the last factor to be 1 at $`c=0`$. Substitution row by row gives the last column of the table, with sum $`.0736\lt .075`$.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](07-translates.md) / [Next](09-tail.md)
