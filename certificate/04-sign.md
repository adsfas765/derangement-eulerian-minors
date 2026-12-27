**The eight-layer certificate route** / 4 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](03-mass.md) / [Next](05-geometry.md)

## Part II (continued)

### 4. Two summation identities for derangements

At $`w=z(-x)`$, $`t=Z(w)=e^{-B(x)}\gt 0`$, the actual poles are

```math
w_\ell=(-x+(2\ell+1)i\pi)/(1+e^x),\qquad \ell\in\mathbb Z .
```

By (0.1), $`\mathcal D_n(v)=(1-v)\sum_{l\ge0}v^l(l(1-v)-v)^n`$, still interpreted as a rational function for $`|v|\ge1`$. Now for each real $`x`$ in (5) take $`z=-x+i\pi`$, $`v=e^{-z}=-e^x`$ and $`\beta=-v/(1-v)\in(0,1)`$. Since $`e^{\beta(z+2\pi i\ell)}=e^{-w_\ell}/v`$, scaling gives

```math
n!\sum_{\ell\in\mathbb Z} e^{-w_\ell}w_\ell^{-n-1}
                  =v\mathcal D_n(v)=v^2 X_{n-2}(v).
```

Here continuation is first carried out with $`\beta`$ fixed, and then we substitute the real parameter. No Fourier series with nonreal $`\beta`$ is used. For $`n=m+2`$ we have $`(-1)^{n+1}=-(-1)^m`$. Conjugate pairing gives

```math
2\Re\sum_{\ell\ge0}e^{-w_\ell}G(-1/w_\ell)=-e^{2x}R(-e^x).
```

At fixed $`x`$ the coefficients of $`G`$ are nonnegative. Taking absolute values before summing over $`m,\ell`$ gives $`e^{-\Re w}\sum_{\ell\in\mathbb Z}G(1/|w_\ell|)\lt \infty`$, since $`G`$ is entire and the distant poles admit the bound $`O_x(|w_\ell|^{-N-1})`$. Put

```math
\begin{aligned}
 V_x(y)&=(-t)^p\Pi(t)e^{t-w-iy}G(-1/(w+iy)),\\
 S(x)&=\Pi(t)t^p e^t C(e^x),\\
 \Pi E_0&=\Re\sum_{\ell\ge1}\big(V_x(2\pi\ell)-
            {\mathbf1}_{x\le6/5} V_x(2\pi\ell P(-x))\big),\\
 \Pi E_1&={\mathbf1}_{x\gt 6/5}\Re\sum_{\ell\ge1} V_x(2\pi\ell P(-x)).
 \end{aligned}
```

We use $`\Pi E_i`$ for the whole expression with its multiplier included, without dividing by $`\Pi`$ at its zeros. The actual pole sum and the constant-step sum have the same term at $`\ell=0`$, and $`e^{-2\pi i\ell}=1`$. Thus

```math
\Re f(t)=S(x)+\Pi E_0-\Pi E_1 . \qquad\text{(8)}
```

Integrate on the positive axis against $`dt/t`$. Changing to real $`x`$ gives $`B'(x)dx`$ with the limits reversed.

Independently, for $`u\gt 2,\space x=\log(u-1)`$ use reciprocity to replace $`1-u`$ by its inverse and then expand $`\mathcal D_n`$. This gives

```math
\sum_{l\ge0}(-1)^{l+1}e^{-lx}F(lu+1)
                       =\frac{(u-1)^2}{u}R(1-u). \qquad\text{(9)}
```

Appendix D, Sections 3 and 4 justify the interchange and control the $`l=0`$ term. Note the extra shift by one and the term $`-F(1)`$.

### 5. Determining the sign of the leading coefficient, including a vanishing top term

Suppose $`c_K\le0`$. If $`C=0`$ take $`\Pi=1`$. Otherwise take all the sign changes of $`C(e^x)`$ on the real axis, at $`x_i`$, with one root $`\rho_i=e^{-B(x_i)}`$ for each distinct location. If $`C(e^x)`$ is eventually positive at the right end, append a zero root. The number of sign changes is at most $`\deg C-2`$ since $`v^2`$ divides $`C`$. An extra zero root is needed only if $`c_K=0`$ and $`\deg C\le K`$. Thus $`J\le K-1`$ and

```math
\Pi(t)C(e^x)\le0,\qquad S(x)\le0\quad(x\in\mathbb R). \qquad\text{(10)}
```

Indeed, $`t`$ decreases strictly, so the multiplier cancels each sign change starting at the right end. Even-multiplicity zeros need no factor.

We state the three quantitative lemmas and their exact dependencies.

1. **Near end.** Appendix C proves $`\|\Pi E_0\|_1\lt L/4`$ for every such $`\Pi`$ without using (10). It uses (6), (7), the exterior geometry, and the nonnegative coefficients and order at zero of $`G`$. In particular, it handles the phase of $`e^{t-w-iy}`$ on the arc and retains the difference of adjacent shifts.

2. **Distant peaks.** Let

```math
\begin{gathered}
   r=e^{-A(\lambda)},\qquad b_{\ast}(\lambda)=p+\sum_\nu\frac{r}{r+\rho_\nu},\\
   D_0(\lambda)=r^p\Pi(-r)G(e^\lambda),\quad
   D(\lambda)=h(-r)=e^{\omega(r)}D_0(\lambda).
 \end{gathered}
```

Here $`e^{-\lambda}=-W(-r)=r+\omega(r)`$. We have $`\int D(\lambda)A'(\lambda)d\lambda\le L`$ by a change of variables in (6). Using (9), (10) and the derivative estimates of Appendix A, Appendix D proves that starting at $`\lambda_0=2.9b_{\ast}(\lambda_0)`$ we have

```math
D_0(\lambda)\le 2 b_{\ast}(\lambda_0)L \exp[-.9p(\lambda-\lambda_0)]
                        \quad(\lambda\ge\lambda_0). \qquad\text{(11)}
```

Otherwise, at the relevant maximum the discrete distribution from the coefficients of $`G`$ has small variance, so the distance from $`b_{\ast}`$ to an integer $`a`$ is less than $`.034`$. At a suitable real $`x`$, term $`a`$ of (9) then strictly dominates all terms of opposite sign, contradicting (10). Appendix D, Section 5 derives from (11) that

```math
\lambda\ge 4 b_{\ast}(\lambda)\space \Longrightarrow\
                           D(\lambda)\le L e^{-\lambda/4}. \qquad\text{(12)}
```

3. **Right end.** Using (6), (12) and Appendices A and B, Appendix E compares the modulus of each actual shift with $`D`$ and sums to get $`\|\Pi E_1\|_1\lt .18 L`$. There is no further restriction on $`K,J`$.

Combining (6), (8) and (10) gives

```math
0\lt L\le2\int_0^\infty(\Re f(t))_+\thinspace \frac{dt}t
             \le 2(\|\Pi E_0\|_1+\|\Pi E_1\|_1)\lt .86L,
```

This contradiction proves $`c_K\gt 0`$. The same proof rules out $`R=0`$ and nonzero polynomials of lower degree.

### 6. Return to fixed degree

Now (10) is no longer available. Choose the multiplier anew for $`C(v)-c_K v^{K+1}`$. After division by $`v^2`$, the remaining polynomial has degree at most $`K-2`$. If it vanishes take the empty product. Otherwise choose the roots by the rule in Section 5, adding a zero root if needed. We still have $`J\le K-1`$. For $`K=1`$ the remainder always vanishes. Redefining $`f,h,L`$ and the other quantities with the new multiplier gives

```math
S(x)\le c_K|\Pi(t)|t^p e^{t+(K+1)x}. \qquad\text{(13)}
```

Fix $`K`$. When $`p`$ is sufficiently large and $`L\ge c_K`$, Appendix D, Section 6 reestablishes (11) and (12) from the multiplier condition (13) without using (10). At the peak the margin in (9), at least $`.19`$ times the dominant term, exceeds the only positive contribution allowed. Thus the same end estimates together with (6) and (8) give

```math
.14L\le 2c_K\int_{\mathbb R}|\Pi(t)|t^p e^{t+(K+1)x}\thinspace dB(x).
```

At the negative $`x`$ end the required bound follows from $`-x=X\ge XP(X)=\Re W(t)\ge t-\omega(t)`$. At the positive $`x`$ end use (3). Appendix D, Section 6 combines this with the case $`L\lt c_K`$ to obtain

```math
L\le C_K c_K p^{2K}\Gamma(p)K^{-p},\qquad
 \frac{F(R_0)}{c_K}=O_{K,R_0}\big(p^{4K+2}(R_0/K)^p\big).
```

Here $`C_K`$ depends only on $`K`$. For $`0\lt R_0\lt K`$ the right-hand side tends to zero. This proves the theorem in Part II. $`\square`$

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](03-mass.md) / [Next](05-geometry.md)
