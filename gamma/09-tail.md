**Gamma integrals with a phase** / 9 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](08-middle.md) / [Next](10-weights.md)

## Appendix D (continued)

### 4. All shifts at the far end

This section proves

```math
\int_{12}^\infty|\mathcal E(t)|\thinspace \frac{dt}{t}\lt .008 .
```

For $`t\ge12,\space y\ge2\pi P`$ retain $`b,u,Y,\delta,s`$ from the previous section. By Appendix B, Section 3 and the angle bound,

```math
P\gt .999,\quad r=-Z(-|b|)\gt .6t,\quad |b|=r+\omega(r)\lt 1.52r,\qquad
 Y\ge\pi(3P-1)\gt 6,\quad s\le\tan(\pi/t)\le3.25/t .
```

Use this $`r`$ in (D3.1) and (D3.4) throughout this section. By $`|b+2\pi ij|^2\ge |b|^2+4\pi^2j^2`$ we may use

```math
\sigma\le 1+\frac{|b|}{2\pi}\int_0^\infty(1+x^2)^{-5/2}\thinspace dx
 =1+\frac{|b|}{3\pi}\lt 1+\frac{|b|}{9}.
```

**Case $`r\ge5t/4`$.** Here $`r\ge15`$, so $`\sigma/\sqrt{2\pi}\lt .095r`$. For integral $`m\ge4`$,

```math
\sqrt{m+1}(.8)^{m-4}\le2.24,\qquad
 (m+1)\sqrt{m+2}(.8)^{m-4}\le13 .
```

Both successive ratios decrease. The first term decreases from $`m=4`$ onward and the second from $`m=5`$ onward, so it suffices to substitute 4 and 5. The termwise bound following (D3.4) gives

```math
|\mathcal F'(y)|\le .095r(2.24+13/15)(t/r)^4
 \lt .30t(t/r)^3 . \qquad\text{(D4.1)}
```

**Case $`.6t\lt r\lt 5t/4`$.** Take $`Q=.4+\max(0,\log(t/r))\lt 1`$. If $`B_{\ast}\gt Qa`$ then

```math
\frac{\sigma\max(1,t/r)}{\sqrt{2\pi}}
 \le\frac{(1/7.2+1.52/9)\cdot1.25t}{\sqrt{2\pi}}\lt .2t .
```

As in the negative-bank estimate of the previous section, first replace $`B_{\ast}`$ by $`Qa`$ and use $`Q+\log(r/t)\ge.4`$ to obtain

```math
L_r A_r(m(r))\le e^{-.4a}\left[\sqrt{2a+1}+
 \frac{(2a+1)\sqrt{2a+2}}{7.2}\right]\lt 2.
```

The last step uses only $`a\ge4`$, $`\sqrt a\thinspace e^{-.4a}\lt .53`$ and $`a^{3/2}e^{-.4a}\lt 1.63`$, with both maxima attained at 4. Thus $`|\mathcal F'(y)|\lt .4t`$.

If $`B_{\ast}\le Qa`$ put $`v=Y/t,\space z=\delta/t`$. Then $`v\le|b|/t\le5/4+U(5t/4)/t\lt 1.8`$ and $`z\le(3.25/t)v\lt .5`$. By (D3.1),

```math
\phi\le z\left(\frac1{1.6}+\frac{3.25}{24(1-(3.25/12)^2)}\right)\lt .8z,
 \qquad D=\log(1+z)+\frac12\log\left(1+\frac{v^2}{(1+z)^2}\right)
 \ge .8z+\frac{v^2}{8}.
```

For the first inequality use $`s^2/z=st/Y\le3.25/6`$. For the second use $`\log(1+z)\ge2z/(2+z)`$ and take the chord of $`\log(1+v^2/2.25)`$ as a function of $`v^2`$ on $`[0,1.8^2]`$. Hence $`L_u\le e^{-av^2/8}`$. Here

```math
\sqrt{\left(\tfrac12+\frac{\delta}{t+r}\right)^2+
             \left(\frac{Y}{t+r}\right)^2}\lt 1.5,\qquad
 |u|\lt 2.4t,\quad |u|/Y\le\sqrt{(t/6+3.25/t)^2+1}\lt .22t .
```

By (D3.3) the bracket in (D3.2) is at most
$`1+(1+p-1+a-p+1.5B_{\ast})/Y\le1+2.5a/Y`$. Using $`ae^{-av^2/8}\le8/(\exp(1)v^2)`$ gives

```math
|\mathcal F'(y)|\le\frac{1.024}{5.5\pi}
 \left(2.4t+.22t\cdot2.5\cdot\frac{8t^2}{36\exp(1)}\right)
 \lt \frac{t^3}{250} .
```

This bound also covers the two preceding cases.

**Summation.** For $`\ell\le t/4`$ use the uniform derivative bound. If $`\ell\gt t/4`$ then $`\ell\ge4`$ and throughout the interval for pair $`\ell`$ we have

```math
|b|\ge(2\ell+1)\pi P\gt 5\ell+U(5\ell)
```

by substitution at 4 followed by comparison of derivatives. Hence $`r\gt 5\ell\gt 5t/4`$ and (D4.1) applies. Since $`\sum_{\ell\gt t/4}\ell^{-3}\le1/(2(t/4-1)^2)\le18/t^2`$ and the separation in each pair is at most $`2\pi e^{-X}`$,

```math
|\mathcal E(t)|\le2\pi e^{-X}(t^4/1000+.0432t^2).
```

By $`e^{-X}\le e^{U(t)-t}\le5.2te^{-t}`$ the required integral is at most

```math
10.4\pi e^{-12}(29688/1000+.0432\cdot170)\lt .008 .
```

Restoring the normalization, the combined middle and far ranges contribute less than $`.083M`$. $`\square`$

#### Checking the seven-row table by hand

The following intermediate values are rounded in the unfavorable direction. Let $`d_X,d_r,d_Y,d_\delta`$ denote the right side minus the left side of the strict inequalities checking $`x_0,r_0,Y_{\ast},d`$, respectively, and let $`\Lambda=3(Y_{\ast}^2+d(A+d))/((B+d)^2+Y_{\ast}^2)-4fd/A`$. On all seven intervals $`H\gt 3.8,\alpha\lt 1,\space L(Y_{\ast})\gt 1,\space S\lt .63,\space 4f\lt A,\space q\gt .5`$.

|$`A`$|$`10^4 d_X\gt`$|$`10^4d_r\gt`$|$`10^4d_Y\gt`$|$`10^4d_\delta\gt`$|$`g\gt`$|$`T'(4)/T(4)\lt`$|$`\Lambda\gt`$| $`\mathcal W U_C\lt`$| $`\mathcal W U_R\lt`$|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|3|20|99|67|5|.292|.169|1.53|.01121|.00893|
|3.5|97|39|79|57|.379|.160|1.56|.00998|.00865|
|4|116|6|80|27|.293|.156|1.38|.02232|.01811|
|5|75|5|85|15|.311|.147|1.34|.01182|.01062|
|6|101|18|86|42|.210|.144|1.05|.01169|.01020|
|8|97|108|44|84|.176|.138|.87|.00347|.00316|
|10|90|103|29|55|.137|.135|.68|.00076|.00064|

Treat terminating decimal inputs as rational numbers. For logarithms first extract an integral power of 2. For the remaining $`1\le x\le2`$ take $`v=(x-1)/(x+1)`$ and use $`2\sum_{j=0}^{m-1}v^{2j+1}/(2j+1)`$ with remainder at most $`2v^{2m+1}/((2m+1)(1-v^2))`$. Reduce the argument of the exponential to modulus at most $`1/2`$, bound the Taylor remainder by twice the absolute value of the first omitted term and undo the reduction by squaring. Use alternating series for sine and cosine. For the arctangent use the reciprocal and subtraction of $`\pi/4`$ to reduce the argument to modulus at most $`1/2`$ and then use the alternating series. Take $`\pi=16\arctan(1/5)-4\arctan(1/239)`$. Compare square roots by squaring. Only the seven sets of scalar substitutions above are needed, independently of the matrix order.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](08-middle.md) / [Next](10-weights.md)
