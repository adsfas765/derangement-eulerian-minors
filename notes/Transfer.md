**Additional results and checks** / 3 of 6 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Wronskian.md) / [Next](Center.md)

# Checking phases and signs in the passage from Eulerian numbers to derangements

**Scope.** A check on conventions and hypotheses. Its discussion of the constant-step alternative refers to the certificate manuscript.

This note compares the Gamma argument for the Eulerian matrix with its adaptation to derangements. The former uses nested kernels and band matrices in Part I, piecewise integration in Part II, and estimates for the geometry, inverse map, seam and outer region in Appendices A through D. Here we identify the assertions needed for derangements. The argument assumes neither Conjecture 2.12 nor the numerical estimates or finite certificates from that approach.

## 1. Which derangement matrix?

On $`n`$ letters, count permutations without fixed points by excedances and denote the row polynomial by $`\mathcal D_n(v)`$. Deleting fixed points preserves the excedance count, so the exponential generating function is the ordinary Eulerian exponential generating function multiplied by $`e^{-z}`$. The statistic matters here. For example, the two derangements on three letters, 231 and 312, have two and one excedances respectively, but both have one descent.

Passing to $`X_m=\mathcal D_{m+2}/v`$ deletes rows zero and one and column zero from the derangement matrix. Row one of the full matrix is zero, so the simple feasibility criterion for strict positivity applies directly to $`X`$. To recover the criterion for the full matrix, first discard as zero every minor containing row one or exactly one of row zero and column zero. If row zero and column zero both occur, remove them together. In all remaining cases subtract two from the row indices and one from the column indices, then compare them componentwise. The empty determinant is one.

The scaling exponent $`m+1`$ from the Eulerian argument in Part I becomes $`m+2`$. The main term for the actual derangement kernel is $`(j+1)^{m+2}`$. Its error includes both lower Eulerian terms and the loss from excluding fixed points. See (0.3) in Part 0. With $`d=p-1,\space j=K-1`$, the tail starts at $`m=j+d=p+K-2`$. The lowest allowed degree of $`G`$ is $`p+K+1`$. The multiplier may have $`K-1`$ roots, leaving an exponent gap of at least two in every monomial.

## 2. The real phase and its range of validity

For $`\Im s\lt 0`$, set $`\lambda=-2\pi i/s`$, so $`\Re\lambda\gt 0`$. Suppose first that the order is an integer at least two. If $`\vartheta`$ is real and the $`\Gamma(n,1)`$ density is $`p_n`$, then

```math
\sum_{\ell\ge0} e^{i\ell\vartheta}
 \left(\frac{s}{s-2\pi i\ell}\right)^n
 =\int_0^\infty\frac{p_n(u)}{1-e^{i\vartheta-\lambda u}}\thinspace du .
```

The absolute interchange is bounded by $`\int p_n(u)/(1-e^{-u\Re\lambda})\thinspace du`$. Near the origin it suffices that $`n\gt 1`$. Using principal powers, the proof works also for real $`n\gt 1`$, since $`1+\ell\lambda`$ lies in the right half-plane. For $`u\gt 0`$ put $`b=e^{i\vartheta-\lambda u}`$. Then

```math
\Re(1-b)^{-1}-\tfrac12=\frac{1-|b|^2}{2|1-b|^2}\gt 0 .
```

This proves the real-phase estimate. Only the weak inequality is needed at nonzero real boundary values.

For any fixed $`\Im\vartheta\lt 0`$, however, the magnitude of the summand grows as $`e^{-\ell\Im\vartheta}`$ times a term of order $`\ell^{-n}`$. This obstruction occurs for the actual derangement phase on the negative bank. On the specified branch of $`z+w=we^z`$ in the main manuscript, $`A_0=-w`$ and the phase is $`-2\pi A_0/z`$. On the positive bank of the inner sheet, $`A_0/z=1/(1+e^x)`$. On the negative bank, where $`w=-R`$, we have $`\Im(A_0/z)\gt 0`$. The analytic integral in (G2) or an independent continuation argument is therefore essential.

## 3. Three checks of the overall sign

**Residues.** With $`v=-e^x,\space b=1-v`$, the function $`\mathscr D(\zeta)=b e^{-v\zeta}/(1-v e^{b\zeta})`$ has residue at $`w_\ell=(-x+(2\ell+1)i\pi)/b`$ equal to $`-e^{-w_\ell}/v`$. For at least two letters the square contour argument in Part II, (7), gives

```math
n!\sum_{\ell\in\mathbb Z}e^{-w_\ell}w_\ell^{-n-1}
          =v\mathcal D_n(v)=v^2X_{n-2}(v).
```

Here $`n`$ counts letters. The degree in $`G`$ is $`n+1=m+3`$, so evaluating $`G`$ at $`-1/w_\ell`$ contributes $`-(-1)^m`$. Taking the half-sum and including $`(-t)^p`$ gives $`C(v)=(-1)^{p+1}v^2R(-v)/2`$. Dropping $`e^{-w_\ell}`$, $`1/v`$ or the minus sign would spoil the identity $`2c_K=g_d[j]`$.

**Fourier series.** The alternative derivation in Part II, (5), of the finite-certificate version first periodizes and continues analytically for fixed real $`\beta\in[0,1)`$, then substitutes $`z=-x+i\pi,\space \beta=-v/(1-v)`$. The transformation factor $`e^{\beta(z+2\pi i\ell)}=e^{-w_\ell}/v`$ gives the same identity. This provides a separate check on the residue calculation above.

**A nonvanishing boundary example.** When $`x=0,\space v=-1`$, the derangement recurrence gives
$`\mathcal D_6(v)=v+51v^2+161v^3+51v^4+v^5`$, hence $`v\mathcal D_6(v)=61`$. Here $`w_\ell=i(2\ell+1)\pi/2`$, and the left side above is

```math
2\cdot 6!\left(\frac2\pi\right)^7
       \sum_{\ell\ge0}\frac{(-1)^\ell}{(2\ell+1)^7}\gt 0 .
```

Omitting the phase gives a zero bilateral sum. Reversing the overall sign makes the result strictly negative. Restricting the test to odd numbers of letters would mask an overall sign error because palindromicity forces a zero at $`-1`$.

### An independent boundary identity that avoids evaluating complex exponentials

Use the notation for the real-phase series from (G1) of the main manuscript. For this identity let the exponent be an integer $`n\ge2`$ and put $`z=x-i\pi,\space P=(1+e^x)^{-1},\thinspace  A_0=Pz`$. Then

```math
\begin{aligned}
 \Re\lbrace e^{A_0}A_0^{-n} V_n(z,-2\pi P)\rbrace 
   =\Re\left\lbrace A_0^{-n}\left(
   \sum_{h=0}^{n-2}\frac{A_0^h}{h!}V_{n-h}(z,0)
    +\frac{A_0^{n-1}(z-A_0)}{2(n-1)!}\right)\right\rbrace .
 \end{aligned}
```

Extend $`u\mapsto e^{-zu}/(1-e^{-z})`$ from $`0\lt u\lt 1`$ with period one. Its Fourier coefficient of index $`\ell`$ is $`(z+2\pi i\ell)^{-1}`$. Differentiate with respect to $`z`$ a total of $`n-1`$ times. Since the original jump is identically one, the derivatives join continuously and the new coefficients are absolutely summable. Evaluate at $`u=P`$ and multiply by $`(-1)^{n-1}e^{Pz}/(n-1)!`$. Apply the Leibniz rule. For the remaining positive-order derivatives use their Fourier sums at $`u=0`$, keeping the original one-sided function value $`1/(1-e^{-z})=1-P`$ in the term of order zero. This gives

```math
\sum_{\ell\in\mathbb Z}\frac{e^{P(z+2\pi i\ell)}}{(z+2\pi i\ell)^n}
  =\sum_{h=0}^{n-2}\frac{P^h}{h!}
       \sum_{\ell\in\mathbb Z}(z+2\pi i\ell)^{h-n}
       +\frac{P^{n-1}(1-P)}{(n-1)!}.
```

Pair conjugate terms, take the half-sum and multiply by $`P^{-n}`$ to obtain the stated real-part identity. This check applies only on the positive bank. It establishes neither a global analytic identity between the two sides nor positivity on the negative bank.

### Testing the phase using rational intervals

A [finite check](../checks/Main/poles.py) covers $`v=-1/3,-1/2,-1,-2,-3`$ and $`2\le n\le32`$. See the [recorded output](../checks/Main/poles.txt). The right side uses the Eulerian recurrence and inclusion-exclusion on fixed points. For the left side put $`u=-v,\space P=1/(1+u)`$ and write

```math
e^{-w_\ell}=u^P e^{-(2\ell+1)\pi iP}.
```

These five values of $`P`$ have denominators two, three or four, so square roots suffice for the roots of unity. Integer powers give comparisons for $`u^P`$. Take the terms $`\ell=0,\ldots,L-1`$ with $`L=96`$ and pair them with their conjugates. By $`|w_\ell|\ge(2\ell+1)P\pi`$ and the midpoint integral comparison for a convex function, the two-sided tail after multiplication by $`n!`$ has modulus at most

```math
\frac{n!\thinspace u^P}{n(2L)^n(P\pi)^{n+1}} .
```

The program rounds outwards on a grid of spacing $`10^{-72}`$. It computes $`\pi`$ by Machin's formula with 66 terms for each arctangent. It computes $`\log u`$ by the first 128 terms of the odd-power series in $`z=(u-1)/(u+1)`$, with $`|z|\le1/2`$. The truncation errors in both procedures are below one grid unit. Every interval including its tail bound contains the rational inclusion-exclusion target and has width below $`.00015`$ times the target lattice spacing. Such an enclosure can expose a wrong formula. Containment alone does not prove the identity.

Replacing the residue weights by one gives strictly disjoint intervals in 154 of 155 cases. The sole exception is $`v=-1/3,n=3`$. Removing the weights gives $`v A_n(v)`$, as follows by integrating $`\mathscr D(\zeta)e^\zeta/\zeta^{n+1}`$ on the same contour. The numerator and denominator have the same growth order on the right vertical side, so the quotient stays bounded. Since $`A_3(v)-\mathcal D_3(v)=1+3v`$, the two values agree at this point.

## 4. Estimates requiring new arguments

|Location|Change for derangements|
|---|---|
|Part II, Section 1|Recompute the first-layer weight ratios from derangements. The second layer uses eventually geometric weight ratios, with the leftmost weight in the chosen suffix multiplied by $`3/4`$. One integral kernel covers all higher layers.|
|Part II, Sections 2 and 3|Prove uniqueness of the inverse on the two specified logarithmic branches. The inner negative bank is approached with $`A_0=R-i0`$. Passing above the pole contributes $`+zp_n(R)/2`$. Pair $`R\pm u`$ in the principal value so that the density difference cancels the singularity of the odd part of the kernel.|
|Part II, Section 3, at infinity|The extra factor $`e^{t-W(t)}`$ contributes one power of $`-t`$ at infinity, while the order of $`G`$ increases by one. The large arc contributes $`-\pi c C_\infty`$, including the case of a vanishing first allowed coefficient. Use the raywise limits only in a bounded convergence argument.|
|Part II, Section 4|Retain $`e^{t-w-iy}`$ and use periodicity to subtract after an index shift by $`2\pi`$ in the imaginary coordinate. Every pair has separation exactly $`2\pi(1-P)`$.|
|Part II, Sections 5 and 6|The factor $`C`$ contains $`v^2`$, so an extra root at zero may be needed. Recompute all masses after choosing a new multiplier. Keep only $`K`$ fixed and let $`p`$ tend to infinity.|
|Appendices A and B|The curves and angles still apply. On the truncated arc prove the cumulative parameter bound $`v\le2.6y`$. Check the logarithmic potential, branches and integrability for the beta average of the inverse map.|
|Appendix C|Rotate the ray of Gamma integration and compare termwise. On the negative axis the beta parameter for a monomial becomes $`m+r\omega'(r)`$, which is real. Cancel the two constant terms of value one before bounding the difference.|
|Appendix D|Differentiating the exponential introduces an additional one. Keep $`e^{t-u}`$ in the interior estimate. On the negative bank apply Jensen's inequality separately to the weights with and without $`n`$. In the far tail differentiate for a fixed offset before choosing the radius for the estimate.|

## 5. Suggested checks

- Check the inverse, angles and seam against the geometry in Appendices A through C. Reconstruct the endpoints and the two integrals before comparing the residue formula with the Fourier calculation.
- Test the sign of the half-residue by reversing it, or drop the phase and compare against the exact polynomial. These tests can reveal sign errors.
- Recompute the outer integral bounds in Appendix D. The [alternative middle-range estimate](Center.md) offers a separate comparison.
- Check the real kernel and the first two layers directly. The main manuscript supplies the sign argument for all layers. Finite recomputations have a diagnostic role.

Part 0 derives Conjecture 2.13 from the derangement theorem, which is argued in Parts I and II and the appendices of the same manuscript. This derivation does not assume the positivity asserted in Conjecture 2.12.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Wronskian.md) / [Next](Center.md)
