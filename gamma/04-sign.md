**Gamma integrals with a phase** / 4 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](03-phase.md) / [Next](05-geometry.md)

## Part II (continued)

### 4. The pole identity with phase and constant-step differences

**Rectangular residue calculation.** On the positive bank take $`w=z(-x)`$ and $`t=Z(w)=e^{-B(x)}\gt 0`$. Fix $`v=-e^x\lt 0`$ and write $`b=1-v`$. By (0.1) the exponential generating function for derangements and all its poles are

```math
\mathscr D(\zeta)=\frac{b\thinspace e^{-v\zeta}}{1-v e^{b\zeta}},\qquad
 w_\ell=\frac{-x+(2\ell+1)i\pi}{1+e^x},\qquad \ell\in\mathbb Z .
```

The first pole in the upper half-plane is $`w_0=w`$. Each pole is simple with residue
$`-e^{-v w_\ell}=-e^{-w_\ell}/v`$ since $`e^{b w_\ell}=1/v`$. For integers $`n\ge2`$,

```math
n!\sum_{\ell\in\mathbb Z} e^{-w_\ell}w_\ell^{-n-1}
          =v\mathcal D_n(v)=v^2 X_{n-2}(v). \qquad\text{(7)}
```

Indeed, integrate $`\mathscr D(\zeta)/\zeta^{n+1}`$ around the positively oriented boundary of the square $`|\Re\zeta|,|\Im\zeta|\le R_L`$ with $`R_L=2\pi L/b,\space L`$ a positive integer tending to infinity. On the two horizontal sides write $`u=\Re\zeta`$. Then

```math
|\mathscr D(\zeta)|=b\thinspace \frac{e^{|v|u}}{1+|v|e^{bu}}
 \le b\max(1,1/|v|).
```

On the left vertical side the denominator has modulus at least $`1/2`$ eventually and on the right at least $`|v|e^{bR_L}/2`$, so the function is uniformly bounded on these sides too. The contour integral is $`O_v(R_L^{-n})`$ and tends to zero. The residue at zero is $`\mathcal D_n(v)/n!`$. The other residues are absolutely summable. This proves (7) without extending a Fourier series to complex phases. Keep the factor $`1/v`$, whose omission would change both the sign and the power.

In (7) $`n`$ counts letters, and the corresponding power in $`G`$ is $`n+1`$. For $`n=m+2`$ we have $`(-1)^{n+1}=-(-1)^m`$. Since $`w_{-\ell-1}=\overline{w_\ell}`$, pairing conjugates gives

```math
2\Re\sum_{\ell\ge0}e^{-w_\ell}G(-1/w_\ell)=-e^{2x}R(-e^x).
```

For fixed $`x`$, by nonnegativity of the coefficients of $`G`$, taking absolute values termwise in $`m,\ell`$ and summing gives $`e^{-\Re w}\sum_{\ell\in\mathbb Z}G(1/|w_\ell|)\lt \infty`$. Indeed, $`G`$ is entire and the distant poles allow the bound $`O_x(|w_\ell|^{-N-1})`$. Hence

```math
\Re\left\lbrace (-t)^p\Pi(t)e^t\sum_{\ell\ge0}e^{-w_\ell}G(-1/w_\ell)\right\rbrace 
      =S(x),\qquad S(x):=t^p\Pi(t)e^t C(e^x).
```

For $`x\gt 0`$ we have $`|w|\lt \pi/2`$ and the inner variable $`z=x-i\pi`$ satisfies

```math
w(1-2\pi i\ell/z)=(-x+(2\ell+1)i\pi)/(1+e^x)=w_\ell .
```

Also $`A_0/z=1/(1+e^x)=P(-x)`$. By (G1), $`T_n(w)=V_n(z,-2\pi P(-x))`$, where the phase contributes $`e^{-2\pi i\ell P(-x)}=e^{w-w_\ell}`$, exactly changing $`e^{t-w}`$ to $`e^{t-w_\ell}`$.
Thus $`\Re f(t)=S(x)`$ holds exactly. For $`X=-x\gt 0`$ the outer constant-step sum and the sum over the actual poles have the same first term. Put

```math
\mathcal F(y)=(-t)^p\Pi(t)e^{t-w-iy}\sum_{k\ge0}G\!\left(\frac{-1}{w+iy+2\pi i k}\right).
```

Since $`\mathcal F(y)-\mathcal F(y+2\pi)`$ leaves just the first term, shifting gives

```math
\Re f(t)=S(x)+\mathcal E(t),\quad
 \mathcal E(t)=\Re\sum_{\ell\ge1}
 [\mathcal F(2\pi(\ell-1)P+2\pi)-\mathcal F(2\pi\ell P)]. \qquad\text{(8)}
```

Appendix D uses $`E_\ell`$ for the negative of the bracketed expression, always in absolute value. Specifically, expand $`\mathcal F(0)`$ as its first term plus $`\mathcal F(2\pi)`$, then subtract $`\mathcal F(2\pi\ell P)-\mathcal F(2\pi\ell P+2\pi)`$ in succession to get (8). Here $`P=P(X)`$ and for $`x\gt 0`$ set $`\mathcal E=0`$. Absolute convergence follows from $`n\ge N+1\ge6`$. The separation in each pair is $`2\pi(1-P)`$, independent of $`\ell`$. Thus the far-tail estimate needs no coefficient growing from term to term.

### 5. Uniform error bounds and the sign

Here and below the integrals with $`dt/t`$ use positive measure in the increasing direction. Appendices C and D give the following strict upper bounds for every admissible multiplier when $`p\ge4`$, with no sign hypothesis on the polynomial.

| Quantity | Upper bound |
|---|---:|
| Seam $`J_{\ast}`$ | $`.145H_{\ast}`$ |
| Sum of integrated errors for $`X\ge0`$ with $`t\le3`$ for the first pair and $`t\le12`$ for the remaining pairs | $`(.144+.049)H_{\ast} = .193H_{\ast}`$ |
| Sum of integrated errors for the first pair on $`3\le t\le12`$ and all shifts on $`t\ge12`$ | $`(.075+.008)M = .083M`$ |

Since $`H_{\ast}\le M`$,

```math
J_{\ast}+\int_0^\infty|\mathcal E(t)|\frac{dt}{t}\lt .421M. \qquad\text{(9)}
```

Suppose $`c_K\le0`$. For $`C=0`$ take $`\Pi=1`$. Otherwise, for each distinct sign change of $`C(e^x)`$ on the real axis, at $`x_i`$, take one root $`\rho_i=e^{-B(x_i)}`$. If $`C(e^x)`$ is eventually positive on the right, include a zero root. There are at most $`\deg C-2`$ sign changes since $`v^2`$ divides $`C(v)`$. Adding a zero root can be necessary only when $`c_K=0`$ and $`\deg C\le K`$. Thus $`J\le K-1`$ and

```math
\Pi(t)C(e^x)\le0,\qquad S(x)\le0\quad(x\in\mathbb R). \qquad\text{(10)}
```

Indeed, $`t`$ is strictly decreasing and the multiplier cancels every sign change starting at the right. Roots of even multiplicity require no factor.

By (5), (8) and (9),

```math
0\lt M\le 2(P_{\ast}+J_{\ast})\le2\left(J_{\ast}+\int_0^\infty|\mathcal E(t)|\frac{dt}t\right)\lt .842M .
```

a contradiction. Thus $`c_K\gt 0`$. This excludes $`R\equiv0`$ and any nonzero polynomial of lower degree.

### 6. Back substitution at fixed degree

Choose the multiplier afresh for $`C(v)-c_K v^{K+1}`$. After division by $`v^2`$ the remaining polynomial has degree at most $`K-2`$. If it vanishes take the empty product. Otherwise choose the roots as in Section 5, adding a zero root if needed, still with $`J\le K-1`$. For $`K=1`$ the remainder always vanishes. Redefine $`f,h,L,J_{\ast},M`$ and related quantities with this multiplier. Then

```math
S(x)\le c_K|\Pi(t)|t^p e^{t+(K+1)x}.
```

By (5), (8) and (9) directly,

```math
.158M\le 2c_K\int_{\mathbb R}|\Pi(t)|t^p e^{t+(K+1)x}\thinspace dB(x). \qquad\text{(11)}
```

Fix $`K`$. On $`x\ge0`$, (3) gives $`\sup t e^{(K+1)x}\lt \infty`$. Use $`dB=-dt/t`$ to integrate on $`(0,t_0]`$ the remaining factor $`t^{p-2}`$ times factors bounded independently of $`p`$. This part is therefore at most $`O_K((1+t_0)^{p+K})`$. For $`x\le0`$, write $`X=-x`$. Appendix B (3) gives $`X\ge XP(X)\ge t-1.553-\log(t+1)`$. Since $`|\Pi(t)|\le(1+t)^{K-1}`$, this part is bounded by

```math
e^{1.553(K+1)}\int_0^\infty (1+t)^{2K} t^{p-1} e^{-Kt}dt
                   \le C_K p^{2K}\Gamma(p) K^{-p}.
```

The last bound follows by binomial expansion and the Gamma recurrence. It eventually exceeds every fixed positive base raised to $`p`$. Thus

```math
M\le C'_K c_K p^{2K}\Gamma(p)K^{-p}. \qquad\text{(12)}
```

Fix $`0\lt R_0\lt K`$. Put $`a_0=p/R_0,\space r=-Z(-a_0)`$. By Appendix B, $`a_0=r+\omega(r)`$ and $`0\le\omega(r)\le1.553+\log(r+1)`$. Thus for sufficiently large $`p`$ we have $`r\ge a_0/2\ge1`$, $`\Pi(-r)\ge1`$ and $`p\log(a_0/r)\le2R_0\omega(r)\le2K\log p+O_{K,R_0}(1)`$. For $`0\lt s\lt r`$ we have $`h(-s)\ge(s/r)^{p+J+1}h(-r)`$, since every power of $`s^p\Pi(-s)`$ has degree at most $`p+J`$, $`d\omega/d\log r\le1`$ and $`G`$ has nonnegative coefficients. Integrating yields $`h(-r)\le(p+K)H_{\ast}`$. Use $`(a_0 R_0)^j/j!\le e^p`$ to compare term by term, obtaining

```math
F(R_0)\le a_0 e^{p}G(1/a_0)\le a_0 e^p(p+K) M r^{-p}.
```

Substituting (12) and $`r^{-p}\le C_{K,R_0}p^{2K}a_0^{-p}`$, then using $`\Gamma(p)\le C p^{p-1/2}e^{-p}`$, gives

```math
F(R_0)/c_K=O_{K,R_0}\big(p^{4K+2}(R_0/K)^p\big)\longrightarrow0 .
```

This back substitution is needed only for fixed $`K,R_0`$ in the strict range $`R_0\lt K`$. This proves the theorem in Part II. $`\square`$

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Gamma.pdf) / [Previous](03-phase.md) / [Next](05-geometry.md)
