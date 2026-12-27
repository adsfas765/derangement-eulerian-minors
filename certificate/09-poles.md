**The eight-layer certificate route** / 9 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](08-lambert.md) / [Next](10-eight.md)

## Appendix E. A bound for the sum over actual poles at the right end

We assume only (6) and (12) of Part II, namely

```math
\int_{\mathbb R} D(\lambda)A'(\lambda)\thinspace d\lambda\le L,\qquad
 \lambda\ge4b_{\ast}(\lambda)\space \Longrightarrow\space D(\lambda)\le L e^{-\lambda/4}.
```

where $`D=h(-r)=r^p\Pi(-r)e^{\omega(r)}G(e^\lambda)`$, $`r=e^{-A(\lambda)}`$ and $`b_{\ast}(\lambda)=p+\sum_\nu r/(r+\rho_\nu)`$. In this appendix we prove that for all $`p\ge10`$ and all admissible $`K,J,\Pi`$ we have

```math
\|\Pi E_1\|_1\lt .18L. \qquad\text{(1)}
```

We use neither the sign of $`C`$ nor the conclusion of Part II.

### 1. General bounds

Throughout, $`x\ge6/5,\space \ell=1,2,\ldots`$. Use

```math
\begin{aligned}
 \xi&=\log(1+e^x)-\tfrac12\log(x^2+\pi^2),&
 \lambda_\ell&=\log(1+e^x)-\tfrac12\log(x^2+(2\ell+1)^2\pi^2),\\
 g_\ell&=\xi-\lambda_\ell
    =\tfrac12\log(1+4\pi^2\ell(\ell+1)/(x^2+\pi^2)),&
 \tau&=-2.5\log\cos(0.4\arg(x+i\pi)),\\
 d_\ell&=B(x)-A(\lambda_\ell),&
 b&=b_{\ast}(\lambda_\ell)\ge p .
 \end{aligned}
```

Write $`\lambda=\lambda_\ell`$. By (1) of Appendix A,

```math
\begin{aligned}
  & A'(s)\ge\max(1,s),\qquad
     d_\ell\ge A(\xi-\tau)-A(\lambda),\\
  & \tau\le\min(0.35,2.5/x^2),\qquad
             \lambda_\ell'=\sigma(x)-\frac{x}{x^2+(2\ell+1)^2\pi^2}\gt 0.69 .
 \end{aligned} \qquad\text{(2)}
```

Indeed, for $`s\ge1`$ write $`s=\xi(z)`$. Then $`z\gt 0`$ and $`z\ge s+\log(\pi/2)`$, so $`A'(s)\ge z-0.003\pi^2\gt s`$. Also $`Y=\arg(x+i\pi)\le1.21`$, as follows at $`x=1.2`$ by taking the first two terms in the lower bound for $`\arctan(1.2/\pi)`$. Hence
$`\tau\le0.2Y^2/(1-0.08Y^2)`$, and we use $`Y\le\pi/x`$. The lower bound for $`\lambda_\ell'`$ follows from $`\sigma(1.2)\gt 0.75`$ and $`1/(6\pi)\lt 0.06`$.

For $`d=d_\ell\gt 0`$ set $`t=e^{-B(x)},\space r=e^{-A(\lambda)}`$. By (3) of Appendix B,

```math
t-\Re w_\ell=t-\Re W(t)\le\omega(t)\le\omega(r)
```

since $`0\lt t\lt r`$ and $`\omega`$ is increasing. This accounts for the additional exponential factor in the derangement kernel. Since $`G`$ has nonnegative coefficients and $`|w_\ell|^{-1}=e^\lambda`$, the modulus of the $`\ell`$-th actual term multiplied by the normalized weight is at most

```math
(t/r)^p\frac{|\Pi(t)|}{\Pi(-r)}D(\lambda)
       \le \exp\lbrace -b\min(d,1)-p(d-1)_+\rbrace D(\lambda). \qquad\text{(3)}
```

Here $`D`$ is the radial value from Part II. For each factor set $`\mu=r/(\rho+r)`$. Then $`|1-(1+e^{-d})\mu|\le e^{-\mu\min(d,1)}`$. When the expression inside the absolute value is nonnegative, bound it by $`1-\mu`$. Otherwise bound its modulus by $`e^{-d}\mu`$. This proves (3). By (6) of Part II, $`\int_\mathbb R D(s)A'(s)ds\le L`$. Thus for any measurable set $`I\subset\lbrace x\ge6/5:d_\ell(x)\gt 0\rbrace`$ the integral of this term over $`I`$ is at most

```math
L\sup_{x\in I}\frac{B'(x)}{A'(\lambda)\lambda_\ell'(x)}
                      \exp\lbrace -b\min(d,1)-p(d-1)_+\rbrace . \qquad\text{(4)}
```

The change of variables is strictly monotone and $`I`$ may depend on $`\ell`$. We can add the bounds for the regions below directly without taking a uniform limit over an infinite sequence.

### 2. The bounded interval $`6/5\le x\le32`$

Write $`\lambda_\ell=\log(1+e^x)-\tfrac12\log(x^2+(2\ell+1)^2\pi^2)`$, $`g_\ell=\xi-\lambda_\ell`$ and $`d_\ell=B(x)-A(\lambda_\ell)`$. We use

```math
d_\ell\ge A(\xi-\tau)-A(\lambda_\ell),\quad
 \tau=-2.5\log\cos(.4Y)\le
       \min\lbrace .35,\space 2.5/x^2,\space .2Y^2/(1-.08Y^2)\rbrace ,
 \quad Y=\arg(x+i\pi).
```

We also use $`A'(s)\ge\max(1,s)`$. For the three intervals the table gives bounds $`d_1\gt \delta`$, $`B'/(A'(\lambda_\ell)\lambda_\ell')\lt C`$ and $`\sqrt{x^2+9\pi^2}/(2\pi)\lt z`$.

| $`x`$ | $`\delta`$ | $`C`$ | $`z`$ |
| --- | ---: | ---: | ---: |
| $`[1.2,4]`$ | .55 | 9 | 1.7 |
| $`[4,8]`$ | .72 | 15 | 2 |
| $`[8,32]`$ | .91 | 56 | 5.4 |

Consider the last two columns first. We have $`T=(x^2+\pi^2)\sigma-x\gt .75(x^2+\pi^2)-x\gt 7.26`$, hence $`1+\pi^2/T^2\lt 1.19`$. The increasing function $`q=\pi/Y`$ is less than $`5,\space 8.5,\space 32.125`$ at the respective right endpoints. Combine this with the bound for $`B'`$ in (1) of Appendix A and $`\lambda_\ell'\gt .69`$. Check $`z`$ directly at the right endpoints.

For $`\delta`$ use the following bound on $`[u,v]`$,

```math
d_1\ge \max(1,\lambda_1(u))\big(g_1(v)-\tau(u)\big)
```

provided the expression in parentheses on the right is positive. Here $`g_1=\tfrac12\log(1+8\pi^2/(x^2+\pi^2))`$ decreases while $`\lambda_1`$ increases.

* On $`[1.2,2]`$, $`[2,3]`$ and $`[3,4]`$, the values of $`g_1(v)`$ exceed $`.95,.82,.699`$, respectively, while those of $`\tau(u)`$ are less than $`.35,.23,.14`$, respectively. For the last two use $`Y(2)\lt 1.01,\space Y(3)\lt .81`$.
* On $`[4,5]`$, $`[5,6]`$ and $`[6,8]`$, the values of $`g_1(v)`$ exceed $`.59,.5,.36`$, respectively. Also $`\tau(u)\le2.5/u^2`$ and the values of $`\lambda_1(u)`$ exceed $`1.67,2.6,3.5`$, respectively.
* On $`[8,16]`$, $`[16,24]`$ and $`[24,32]`$ use $`\lambda_1(x)\ge x-\log\sqrt{x^2+9\pi^2}\ge c x`$, taking $`c`$ equal to $`.68,.81,.86`$, respectively. First bound the square root above by $`x\sqrt{1+9\pi^2/u^2}`$, then use the decrease of $`\log(c_0 x)/x`$. By $`\log(1+w)\ge2w/(2+w)`$,

```math
d_1\ge c\left(\frac{4\pi^2 v}{v^2+5\pi^2}-\frac{2.5}{u}\right)
              \gt .91 ,
```

since $`x/(x^2+5\pi^2)`$ decreases for $`x\ge8`$.

Since $`A'\ge1`$ we also have

```math
d_\ell\ge d_1+\lambda_1-\lambda_\ell
   \ge\delta+\max(0,\log((\ell+.5)/z)).
```

For the $`\log`$ term we use only that the square root in the numerator is at least $`(2\ell+1)\pi`$. By (4) of this appendix and $`b_{\ast}\ge p`$, the sum of the integrals in this region divided by $`L`$ is at most

```math
M(p)=\sum_{\text{three intervals}} C e^{-p\delta}
   \left[m-1+\left(\frac{z}{m+.5}\right)^p
                  \left(1+\frac{m+.5}{p-1}\right)\right], \qquad\text{(5)}
```

The values of $`m`$ for the three intervals are $`2,2,5`$, respectively. For $`\ell\lt m`$ simply use 1. For $`\ell\ge m`$ use the first term plus the integral.

### 3. The unbounded interval $`x\ge32`$

Here $`B'\le1.01x`$ and $`\lambda_\ell'\gt 0.96`$. For the first bound use (1) of Appendix A and $`q\le x+4/x,\space T\gt 0.968(x^2+\pi^2)`$ from Section 2. For the second use $`\sigma(x)-1/x`$. If $`\ell\gt x`$,

```math
g_\ell-\tau\gt 1.7+\log(\ell/x),\qquad \xi-\tau-1\gt 0.8x .
```

Indeed $`g_\ell\ge\log(2\pi\ell/\sqrt{x^2+\pi^2})`$, $`\tau\le2.5/x^2`$ and $`\xi\ge x-\log(1.01x)`$. In the integral representing $`A(\xi-\tau)-A(\lambda)`$ use $`A'\gt 0.8x`$ over the last unit of length and $`A'\ge1`$ over the rest to get

```math
d_\ell\ge0.8x+\log(\ell/x).
```

For $`x\ge32,\space \ell\gt x`$ this gives $`d_\ell\ge.8 x+\log(\ell/x)`$. Since $`p\ge10`$, we have $`p d_\ell\ge x+6\log\ell`$, as it suffices to check $`6.2x\gt 6\log x`$. The derivative ratio is at most $`2x`$, so the sum of the integrals divided by $`L`$ is less than $`64e^{-32}\sum_{\ell\ge1}\ell^{-6}\lt 10^{-8}`$.

For $`1\le\ell\le x`$ write $`\lambda=\lambda_\ell,\space b=b_{\ast}(\lambda)`$. Since $`\sqrt{x^2+(2\ell+1)^2\pi^2}\le x\sqrt{1+(2+1/32)^2\pi^2}\lt 7x`$, we have $`\lambda\ge x-\log(7x)\gt .8x`$, where the last step follows by a check at 32 and differentiation. The derivative ratio is less than $`1.01/(.8\cdot.96)\lt 1.4`$. The three bounds below ensure that $`g_\ell-\tau\gt 0`$, so $`A^\prime\gt .8x`$ along the interval of integration in (2), giving $`d_\ell\ge.8x(g_\ell-\tau)`$. First suppose $`\lambda\le6.4b`$, hence $`b\gt .125x`$.

The following lower bounds show explicitly that the right side stays positive throughout.

1. $`g_1\ge 4\pi^2/(x^2+5\pi^2)\gt 37/x^2`$.
2. For $`2\le\ell\le6`$ we have $`u=4\pi^2\ell(\ell+1)/(x^2+\pi^2)\lt 2`$, hence $`\log(1+u)\ge u/2`$, giving $`g_\ell\ge9.7\ell(\ell+1)/x^2`$.
3. For $`\ell\ge7`$ we have $`g_\ell\ge\tfrac12\log(1+39\ell^2/x^2)\ge1.8\ell^2/x^2`$ by concavity of the logarithm.

* If $`d_\ell\gt 1`$, the exponent in (4) of this appendix is reduced by at least $`b\ge\max(p,.125\ell)`$. Bounding the sum by the integral starting at zero gives a total of at most $`(p+1)e^{-p}/.125`$ for the exponential terms.
* If $`d_\ell\le1`$, then $`b d_\ell\ge.1(x^2 g_\ell-2.5)`$. For $`\ell=1`$, $`2\le\ell\le6`$ and $`\ell\ge7`$ the three bounds above give lower bounds $`3.45,\space 5.57,\space 1.2\ell`$, respectively.

Finally suppose $`\lambda\gt 6.4b`$. Then $`x\gt \lambda\gt 6.4p\ge64`$ and $`\lambda\ge x-\log(7x)\gt .9x`$ since $`\log(448)\lt 6.4`$. By (12), $`D(\lambda)\le L e^{-.225x}`$. The exponential factor in (3) of this appendix is at most 1, $`B'(x)\le1.01 x`$, and at each $`x`$ there are at most $`x`$ terms. Write $`c=.225`$. The total for this region divided by $`L`$ is at most

```math
U=1.01\int_{64}^\infty x^2 e^{-cx}dx
 =1.01 e^{-64c}\big(64^2/c+128/c^2+2/c^3\big).
```

Thus the left side of (1) divided by $`L`$ is at most

```math
M(10)+10^{-8}+U
   +1.4\left(\frac{11 e^{-10}}{.125}
      +e^{-3.45}+5e^{-5.57}+\frac{e^{-8.4}}{1-e^{-1.2}}\right)
 \lt .173 .
```

Every term of (5), as well as $`(p+1)e^{-p}`$, decreases for $`p\ge10`$. This proves (1). $`\square`$

### 4. Rational checks

Run **python -I -B -S checks/Main/right.py**. The program uses $`3.14159\lt \pi\lt 3.14160`$ (the Machin formula check in Appendix A). For positive $`u\le40`$ it bounds $`\exp(u)`$ below by the degree 128 Taylor sum and bounds the remainder by a geometric series starting with the term of degree 129. It reduces all logarithmic comparisons to exponential comparisons. For $`Y(2),Y(3)`$ use $`\arctan(\pi/x)\le\pi/4+(\pi-x)/(\pi+x)`$. For $`q(4)`$ use $`\arctan(\pi/4)\ge\pi/4-(4-\pi)/(4+\pi)`$ and for the last two intervals use $`\arctan v\ge v-v^3/3`$. The program compares the bounds on all intervals and their sum exactly.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](08-lambert.md) / [Next](10-eight.md)
