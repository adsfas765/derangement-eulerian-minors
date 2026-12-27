**Gamma integrals with a phase** / 6 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](05-geometry.md) / [Next](07-translates.md)

## Appendix C. The seam integral

Retain the local notation $`a=\pi/2,\space w=-R e^{-iy},\space z=z(w)`$ of Part II, Section 3. Here $`R=a,\space 0\le y\le a`$. Also write $`W_-(r)=-W(-r)=r+\omega(r)`$.

### 1. Real bounds for two parameters on the arc

Let $`\tau=y/a,\space h_0=1-\tau`$ and write $`z=\chi-i\eta`$. On $`R=a`$ we have

```math
0\le\chi\le a\cos y,\qquad
 \pi-y+a\le\eta\le a(3.147-\tau).
```

Indeed,

```math
F_b(a)+a\cos y+\log a=a\sin(ah_0)-\log(2+h_0-\cos(ah_0)).
```

Since $`\sin(ah_0)\ge h_0`$ and $`1-\cos(ah_0)\le a^2h_0^2/2`$, the first three terms of the exponential show that this difference is nonnegative. Thus $`\theta\ge a`$, $`\Re q\le0`$ and $`e^\chi=|q|/a\ge(b+a)/a\ge1`$.

Next use $`1-\cos(ah_0)\ge h_0^2`$ by the chord bound for sine, together with

```math
\log(1+h_0+h_0^2)\ge h_0+h_0^2/2-2h_0^3/3,\quad
 a\sin(ah_0)\le a^2h_0-(a^4/6-a^6/120)h_0^3
```

The first follows by differentiation and the second by Taylor expansion. These bounds make the difference above less than $`.23a(1+h_0+h_0^2)`$. Here $`a^4/6-a^6/120\gt 2/3`$, leaving only $`.361-1.107 h_0+.861h_0^2\gt 0`$ to check. Since $`-F_b'(\theta)\ge b+a\ge a(1+h_0+h_0^2)`$ for $`\theta\ge a`$, we have $`\theta\lt a+.23`$, giving the stated bound for $`\eta=\pi-y+\theta`$.

We also need

```math
\log(3-\tau-\sin y)\le\chi
 \le\min\lbrace a\cos y,\space \log((3.147-\tau-\sin y)/\cos(.23))\rbrace . \qquad\text{(C1)}
```

This follows by substituting $`\theta\in[a,a+.23]`$ directly in $`e^\chi=(b+\theta)/(a\sin\theta)`$.

### 2. Ray bounds for the phase kernel

This section concerns the seam alone. Retain $`A_0=-w=a e^{-iy}`$ and $`\lambda=-2\pi i/z`$. Put

```math
l=\eta/a,\qquad c=\chi/\eta,\qquad
 B_0=\Re(\lambda A_0)=\frac{2\pi(\cos y-c\sin y)}{l(1+c^2)},\quad
 \phi_0=-\Im(\lambda A_0)=\frac{2\pi(\sin y+c\cos y)}{l(1+c^2)} .
```

Here $`0\le c\le\cos y/l`$ and $`l\ge2`$, so $`B_0\ge0`$ and $`0\le\phi_0\le\pi`$. Take

```math
h=\tan\psi=
 \left\lbrace \begin{array}{ll}
  .38,&0\le\tau\le.3,\\
  c,& .3\le\tau\le1,
 \end{array}\right.
 \quad
 \delta=\frac{h-c}{1+hc},\quad
 \Theta=\phi_0+\delta B_0=\frac{2\pi(\sin y+h\cos y)}{l(1+hc)}.
```

Either choice is available at a shared endpoint. Rotate the contour for $`T_n-1`$ in (G2) to $`u=e^{i\psi}v,\space v\gt 0`$. Since $`\Im z=-\eta`$ and $`\chi\ge0`$, each upper pole $`A_0-k z,\space k\ge1`$ has imaginary part at least $`a`$ and real part at most $`a`$. The angle of rotation is less than $`\pi/4`$, so the contour meets none of these poles and sweeps across no lower pole either. For $`y=0`$ the original contour passes above $`u=A_0`$. During rotation both $`\Re u`$ and $`\Re(\lambda u)`$ tend uniformly to infinity with $`|u|`$, allowing passage to the limit in truncated sectors.

Write $`X=\Re(\lambda(u-A_0))`$. Then $`\Im(\lambda(u-A_0))=\Theta+\delta X`$ and $`X\ge-B_0`$. For $`\tau\ge.3`$ with $`h=c`$ this phase is identically $`\phi_0`$. The distance from 1 to the corresponding ray gives

```math
|1-e^{-\lambda(u-A_0)}|^{-1}\le[\sin\min(\phi_0,\pi/2)]^{-1}.
```

For $`\tau\le.3`$ with $`h=.38`$, Section 4 below gives

```math
0\le\delta\lt .2,\qquad 2\arctan\delta\le\phi_0\le\Theta\le1.8 .
```

For $`-B_0\le X\le0`$, writing $`\varphi=\Theta+\delta X`$, we have
$`\cos\varphi+\delta\sin\varphi\le1`$, so

```math
\frac{d}{dX}|1-e^{-X-i\varphi}|^2
 =2e^{-X}(\cos\varphi+\delta\sin\varphi-e^{-X})\le0 .
```

For $`0\le X\le5`$ we have $`\Theta\le\varphi\lt \pi`$. The ray distance and the modulus bound for $`X\ge5`$ give, along the whole contour,

```math
|1-e^{-\lambda(u-A_0)}|^{-1}
 \le C:=\max\big\lbrace [\sin\min(\Theta,\pi/2)]^{-1},(1-e^{-5})^{-1}\big\rbrace .
```

For $`h=c`$ let $`C`$ be the corresponding first term alone, as the second is unnecessary.

Subtracting 1 from $`T_n`$ introduces an extra factor $`e^{-\lambda(u-A_0)}`$ in the numerator. Take absolute values along the new ray and use another Gamma integral to obtain

```math
\left|T_n(w)-1\right|\le C e^{B_0}D^{-n},\qquad
 D=\cos\psi+\Re(\lambda e^{i\psi})
   =\frac{1+4(1+hc)/(l(1+c^2))}{\sqrt{1+h^2}} . \qquad\text{(C2)}
```

In particular, for $`h=c`$ we have $`D=(1+4/l)/\sqrt{1+c^2}`$. On the outer piece the series in (G1) and the lower bound on the imaginary part give directly

```math
|V_n(-w,0)-1|
  \le\sum_{\ell\ge1}(4\ell+\sin y)^{-n}
  \le(4+\sin y)^{-n}\left(1+\frac{4+\sin y}{4(n-1)}\right). \qquad\text{(C3)}
```

### 3. Normalization on the negative bank

Expand on the negative bank,

```math
\begin{gathered}
 h(-r)=\sum_{m,n} c_{mn}D_{mn}(r),\quad
 D_{mn}(r)=e^{\omega(r)}r^m W_-(r)^{-n},\\
 c_{mn}=[r^m]\lbrace r^p\Pi(-r)\rbrace \cdot G_n\ge0,\quad
 m\ge p,\quad n\ge p+K+1\ge m+2 .
 \end{gathered}
```

For any $`s\gt 0`$ write $`e=s W_-'(s)/W_-(s)`$ and $`\nu=s\omega'(s)`$. Then $`0\lt e,\nu\lt 1`$. The function $`W_-`$ is strictly concave and $`\omega`$ is convex in $`\log r`$, as seen term by term from the integral representation. Using the two tangents and putting $`L_0=m+\nu\lt n`$ gives

```math
\frac{\int_0^\infty D_{mn}(r)dr/r}{D_{mn}(s)}
 \ge\int_0^\infty\frac{u^{L_0-1}}{(1-e+eu)^n}du
 =\frac{\mathrm B(L_0,n-L_0)}{e^{L_0}(1-e)^{n-L_0}}.
```

First maximize the reciprocal of the right side at $`e=L_0/n`$. Then apply the real-parameter Stirling bound, whose remainder is proved in the single-term estimate in Appendix D, to obtain

```math
D_{mn}(s)\le\sqrt{\frac{L_0(1-L_0/n)}{2\pi}}\int D_{mn}(r)\frac{dr}{r}
             \le\sqrt{\frac{n}{8\pi}}\int D_{mn}(r)\frac{dr}{r}. \qquad\text{(C4)}
```

Let $`S=\sec(.37y),\space F=S^{1/.37}`$ and choose $`s`$ with $`W_-(s)=aF`$. Descending from the seam to the negative bank along the path used for the angle comparison in Part II gives $`|t|\le s`$. Also, by (2) of Appendix B,

```math
|e^{t-w}|\le e^{\omega(|t|)}\le e^{\omega(s)},\quad
 |t|^m a^{-n}|e^{t-w}|\le F^n D_{mn}(s).
```

Since $`d v/dy=v_y\gt 0`$, the angle bound gives $`|dt|/|t|\le S\thinspace dv`$. The constant terms 1 on the two pieces cancel. Compare term by term using (C2) through (C4) and $`|\Pi(t)|\le\Pi(-|t|)`$, then sum with the original coefficients to obtain

```math
\begin{aligned}
 \frac{J_{\ast}}{H_{\ast}}&\le
      \int_0^\pi\sup_{n\ge6} I_n(\tau)\thinspace dv,\\
 I_n&=S\sqrt{\frac n{8\pi}}\left\lbrace 
       C e^{B_0}(F/D)^n+
       \left(\frac F{4+\sin y}\right)^n
         \left(1+\frac{4+\sin y}{4(n-1)}\right)\right\rbrace .
 \end{aligned} \qquad\text{(C5)}
```

Here $`\tau`$ increases strictly with $`v`$. Tonelli's theorem permits interchange of the sum and integral of the nonnegative bounds.

### 4. Common bounds on ten real intervals

Only endpoint comparisons of one-variable functions remain. For $`[\alpha,\beta]=[i/10,(i+1)/10]`$ write $`s_0=\sin(a\alpha),s_1=\sin(a\beta),\space u_0=\cos(a\alpha),u_1=\cos(a\beta)`$. By (C1),

```math
\begin{aligned}
 l_-&=3-\beta,\quad l_+=3.147-\alpha,\\
 c_-&=\frac{\log(3-\beta-s_1)}{a l_+},\qquad
 c_+=\frac{\min\lbrace a u_0,\log((3.147-\alpha-s_0)/\cos(.23))\rbrace }{a l_-},\\
 B_+&=\frac{2\pi(u_0-c_-s_0)}{l_-(1+c_-^2)},\qquad
 b_-=\frac{2\pi(s_0+c_-u_1)}{l_+(1+c_+^2)} .
 \end{aligned}
```

Minus and plus subscripts denote lower and upper bounds on the actual quantities. In particular $`B_0\le B_+`$, $`\phi_0\ge b_-`$ and $`c_-\le c\le c_+`$.

Take $`h=.38`$ on the first three intervals. Then

```math
\begin{gathered}
 \delta\le\delta_+=\frac{h-c_-}{1+hc_-},\quad
 \Theta_-=\frac{2\pi(s_0+hu_0)}{l_+(1+hc_+)}\le\Theta\le
 \frac{2\pi(s_1+hu_0)}{l_-(1+hc_-)}=\Theta_+,\\
 D\ge D_-=\min_{c'\in\lbrace c_-,c_+\rbrace }
       \frac{1+4(1+h c')/(l_+(1+c'^2))}{\sqrt{1+h^2}} .
 \end{gathered}
```

Here $`\sin y+h\cos y`$ increases on the intervals in question and $`(1+hc')/(1+c'^2)`$ has no interior minimum. On the first three intervals $`c_+\lt .26`$, the values of $`\delta_+`$ are respectively less than $`.164,.177,.193`$, those of $`b_-`$ are respectively greater than $`.377,.656,.939`$, and in all three cases $`\Theta_+\lt 1.8`$. Thus the phase conditions of Section 2 hold. Substituting $`\Theta_-`$ into the formula for $`C`$ in Section 2 gives an upper bound.

On the remaining intervals take $`h=c`$ and $`D_-=(1+4/l_+)/\sqrt{1+c_+^2}`$ and use $`b_-`$ in place of $`\phi_0`$. On every interval evaluate $`S,F`$ at the right endpoint and the sum bound in (C3) at the left endpoint, since the latter decreases as a whole in $`4+\sin y`$. This gives $`F/D\lt .60`$ and $`F/(4+\sin y)\lt .41`$, so $`\sqrt{(n+1)/n}\le\sqrt{7/6}`$ implies that (C5) decreases termwise in $`n`$. It suffices to substitute $`n=6`$. The endpoint expressions above give

| $`i`$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Upper bound on $`I_6`$ | .063 | .046 | .040 | .035 | .033 | .033 | .033 | .035 | .037 | .040 |

Check all comparisons with $`\pi\in(3.14159,3.14160)`$, alternating expansions of sine and cosine through degree 16, the inverse hyperbolic tangent series for logarithms and Taylor sums for exponentials. For fractional powers take logarithms first and then exponentiate. No conclusion is drawn from samples in the interior of an interval.

Finally relax the bounds to $`.065`$ on the first interval, $`.048`$ on the second and $`.041`$ on the others. By Appendix A, Section 2 we have $`v\le 2.6 y=1.3\pi\tau`$. Hence

```math
\frac{J_{\ast}}{H_{\ast}}
 \le\pi\big(.041+.13(.065-.048)+.26(.048-.041)\big)\lt .145.
```

No common upper bound on $`dv/dy`$ over the whole interval is required. $`\square`$

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](05-geometry.md) / [Next](07-translates.md)
