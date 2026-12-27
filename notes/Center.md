**Additional results and checks** / 4 of 6 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Transfer.md) / [Next](Handoff.md)

# A shorter middle-range estimate using a Cauchy integral of total mass zero

**Scope.** An optional replacement estimate. The main Gamma argument uses its own middle-range bound.

This is an alternative argument for Section 3 of Appendix D in the Gamma manuscript. It replaces only the geometric lower bounds and integration in the middle range. Retain Sections 1, 2 and 4 and equations (D3.1) through (D3.4) in Section 3. The estimates of Section 1 below can also be used separately to improve the Cauchy constants, with the corresponding normalization.

Use the new normalizing quantity $`M'=L+J_{\ast}+\pi L_\infty`$. The signed contour identity in Part II, $`2P_{\ast}-L=\pi L_\infty+\epsilon`$ with $`|\epsilon|\le J_{\ast}`$, gives immediately

```math
0\lt H_{\ast}\le M\le M'\le2(P_{\ast}+J_{\ast}).
```

**The change of normalization is essential.** The upper bound on $`M'`$ still suffices for the contradiction below.

## 1. Adding an atom at infinity

Put $`F_0(u)=f_{\mathrm{out}}(u)/u`$. By Part II, (6), at an interior point of the outer sheet in the upper half-plane we can write

```math
\pi i F_0(u)=\int\frac{d\nu(\zeta)}{\zeta-u}.
```

On the real axis take $`d\nu=\Re f(t)\thinspace dt/t`$. On the upper seam use $`(f_{\mathrm{in}}-f_{\mathrm{out}})\thinspace d\zeta/(2\zeta)`$ with the positive orientation of the inner sheet, and on the lower seam take the corresponding complex measure by conjugate reflection. Each arc has total variation $`J_{\ast}/2`$ and the real axis has total variation $`L`$. Put $`u=iR`$, multiply both sides by $`-u`$ and let $`R\to\infty`$. The kernel on the real axis satisfies $`|-u/(\zeta-u)|\le1`$, and the seams are bounded. Part II, (4), gives $`f_{\mathrm{out}}(iR)\to i L_\infty`$. Hence

```math
\nu(\mathbb C)=\pi L_\infty,\qquad
 \nu_0=\nu-\pi L_\infty\delta_\infty,\qquad
 \nu_0(\widehat{\mathbb C})=0,\qquad \|\nu_0\|\le M'.
```

Both the original Cauchy kernel and its first derivative vanish at infinity. Thus both representations can use $`\nu_0`$, and we can subtract an arbitrary constant from each kernel.

Let $`u=t+\delta+iY`$, with $`t\ge3,\delta\ge0,Y\gt 3.8`$. Set $`k=Y/(\zeta-u)`$, taking the value zero at infinity. Direct expansion gives

```math
|k-i/2|^2=\tfrac14+\frac{Y\Im\zeta}{|\zeta-u|^2}.
```

Off the upper seam the right side is at most $`1/4`$. On that seam $`|\zeta|\le1.28`$ and $`|\zeta-u|\ge Y\sqrt{d_0}`$, where $`d_0=1-(1.28/3)^2`$. Indeed, $`|u|-1.28\ge Y\sqrt{1-1.28^2/(t+\delta)^2}`$ follows since the difference of the squares of the two sides is a perfect square. The variation on the upper arc is at most $`\lambda M'`$, with $`\lambda=.145/2`$. Subtracting the center $`i/2`$ gives

```math
\pi Y|F_0(u)|\le\left(\tfrac{1-\lambda}2+
 \lambda\sqrt{\tfrac14+\tfrac{1.28}{3.8 d_0}}\right)M'\lt .53 M'. \qquad\text{(1)}
```

The derivative bound also improves. Differentiate the original analytic kernel first, then at fixed $`u`$ estimate $`k^2`$. There is no need to differentiate $`Y`$. In the disk $`|k-i/2|\le1/2`$ we have $`|k^2+3/8|\le3\sqrt3/8`$. By the maximum modulus principle it suffices to check the boundary. Writing $`v=\Im k=|k|^2`$ there gives the squared modulus $`9/64+3v/4-v^2/2`$, with maximum $`27/64`$. On the upper arc use $`|k|^2\le1/d_0`$ to obtain

```math
\pi Y^2|F_0'(u)|\le
 \left((1-\lambda)\frac{3\sqrt3}8+\lambda(1/d_0+3/8)\right)M'\lt .72 M'. \qquad\text{(2)}
```

In the derivative argument below, even replacing $`.72`$ by the original $`1.024`$ would suffice.

## 2. Geometry common to the five intervals

Normalize $`M'=1`$. Use the notation $`P=P(X),w,t,b=w+iy,u=Z(b),s=\delta/Y,D=\log(|u|/t)`$ of Appendix D and restrict to $`3\le t\le12,\space 2\pi P\le y\le 2\pi`$. The table gives lower bounds $`g_{\ast}`$ for the quantity defined in Section 3 below.

|$`A`$|$`B`$|$`x_0`$|$`r_0`$|$`Q`$|$`g_{\ast}`$|Interior integral bound|Negative-bank integral bound|Common bound|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|3|4|1.09|3.94|.8|.08|.025|.030|.030|
|4|5|1.71|4.80|.9|.20|.034|.026|.035|
|5|6|2.35|5.45|.9|.20|.018|.015|.019|
|6|8|3.03|5.95|1|.17|.023|.021|.025|
|8|12|4.56|6.75|1.05|.11|.020|.020|.022|

Put $`P_0=P(x_0),\space b_0=P_0\sqrt{x_0^2+9\pi^2},\space r=-Z(-b_0),\space R=r_0/B`$ and

```math
H=\pi(3P_0-1),\quad h_0=2\pi(1-P_0),\quad
 \alpha=\tfrac12\left(\frac\pi A+\arctan\frac{\pi}{x_0+1+e^{x_0}}\right).
```

By the two bank estimates in Appendix B, with $`u_{\ast}=1+1/(A-1.5)`$, all five rows satisfy

```math
u_{\ast}\lbrace P_0(x_0+C_0(u_{\ast}))+.91\rbrace \lt A,\quad
 r_0+1.553+\log(1+r_0)\lt b_0 .
```

Hence $`X\gt x_0,\space r\gt r_0`$. The imaginary-part representation of $`W`$ gives $`Y\ge H+\arctan(Y/(t+\delta))`$ and $`Y\le 5\pi/2\lt 8`$. Indeed, $`-\arg(1-u/v)`$ lies between zero and $`\pi-\arg u`$, and for $`0\lt v\lt t`$ it is at least $`\pi/2`$.

During the upward shift, the derivative of $`\delta`$ with respect to $`Y`$ is $`\tan\arg W'(u)`$. The boundary argument in Appendix B is nonincreasing and has integral $`\pi`$, whence $`\arg W'(u)\le\min(\alpha,1/Y)`$. For the bound $`1/Y`$ use the maximum of the Poisson kernel. On $`(0,t)`$ the kernel increases and the boundary angle decreases, so the weighted average there is at most $`\pi/t`$. This interval carries at most half the mass, and on the remaining boundary the angle is at most $`\arg W'(t)\le\pi/t`$. This yields $`\alpha`$. Here $`\Re u\ge t`$, and $`Y`$ increases strictly during the upward shift, as at the start of Section 3 in Appendix D.

Every row satisfies $`H\gt 3.8,\space H\alpha\gt 1,\space 0\lt \alpha\lt 1`$. Use $`\tan v\le v+.56 v^3`$ for $`0\le v\le1`$, by the positive-coefficient series and $`\tan1\lt 1.56`$. Splitting the integral at $`Y=1/\alpha`$ gives

```math
\delta\le 1+.84\alpha^2+\log(Y\alpha)
 \le 1+\alpha^2+\log(Y\alpha)\le L_1:=1+\alpha^2+\log(8\alpha).
```

For each row $`\arctan(H/(B+L_1))\gt .4`$, so

```math
Y\gt Y_0:=H+.4,\qquad
 s\le S:=\frac{1+\alpha^2+\log(Y_0\alpha)}{Y_0}\lt 1.
```

For the second inequality use the fact that the right side as a function of $`Y_0`$ decreases on $`Y_0\alpha\ge1`$. No positive lower bound on $`\delta`$ is needed.

## 3. The two cases for the multiplier and a common integral bound

Write $`a=p+\#\lbrace \rho_\nu\lt t\rbrace ,\space B_{\ast}=\sum_{\rho_\nu\gt t}\log((\rho_\nu+r)/(\rho_\nu-t))`$. If a root equals $`t`$, the error vanishes. Set

```math
z=Y_0/B,\quad v_1=L_1/A,\quad
 f=Q\left(\frac1{1+R}+\frac S{4z(1-S^2)}\right),\qquad
 \beta=\min\left(\frac1{1+z^2},\frac{1+v_1}{(1+v_1)^2+z^2}\right),
```

```math
g=\tfrac12\log(1+z^2)-(f-\beta)_+v_1 .
```

All five rows satisfy $`4f\lt A,\space g\gt g_{\ast}`$. If $`B_{\ast}\le Qa`$, equation (D3.1) gives

```math
\log L_u\le-aD+a f\thinspace \delta/t,\qquad
 D-f\delta/t\ge g .
```

For the last step use $`D\ge\frac12\log((1+v)^2+z^2)`$ with $`v=\delta/t\in[0,v_1]`$. The derivative of the logarithmic term attains its minimum at an endpoint. From $`4f\lt t`$ it follows that

```math
e^{-\delta+D}L_u\le (1+z^2)^{-3/2} e^{-(a-4)g}.
```

For the first row use bound (1) at both endpoints. For the other four rows use derivatives. In the derivative bound (D3.2), by (1), (2) and $`1.024\lt 2\cdot.53`$, we can replace the entire parenthesis including the coefficient $`1.024`$ by $`.53 T(a)`$, where

```math
T(a)=1+\frac{1+(1+1.5Q)a}{Y_0}.
```

Specifically, the contribution of $`F_0'`$ is at most $`.53\cdot2/Y`$. The modulus of $`1+(p-1)/u`$ together with the small roots contributes at most $`1+(a-1)/Y`$ before multiplication by $`.53`$. Only for the last four rows do we apply (D3.3) to the large roots. Its right side multiplied by $`Y`$ is at most
$`\sqrt{(.5+8S/(A+r_0))^2+(8/(A+r_0))^2}\lt 1.5`$, so the large roots contribute at most $`.53\cdot1.5Qa/Y`$.

For these four rows $`T'(4)/T(4)\lt .16`$. By $`1+x\le e^x`$ we have
$`T(a)e^{-(a-4)g}\le C T(4)`$ with $`C=1`$, except in the last row where we take $`C=1.5`$ and use $`.16\lt 1.5g_{\ast}`$ and $`1+1.5x\le1.5 e^x`$. Thus the interior case has pointwise upper bound $`(t/B)U_C`$, where

```math
U_C=\frac{.53B}{\pi(1+z^2)^{3/2}}
 \left\lbrace \begin{array}{ll}
 2/Y_0,& A=3,\\
 h_0 C T(4)/(Y_0-.5),& A\ge4 .
 \end{array}\right.
```

If $`B_{\ast}\gt Qa`$, apply (D3.4) as in Appendix D with $`H_{\ast}\le1`$ and $`\sigma\le1.16`$. Here $`x_0\le4.56`$, so the factor $`1+.46j`$ still applies. Use $`m(r)\le a+B_{\ast}`$. After multiplication by $`e^{-B_{\ast}}`$ the coefficient decreases in $`B_{\ast}`$, so replace $`B_{\ast}`$ by $`Qa`$. Write $`q=Q+\log R\gt .4\gt 3/8`$. Then $`a^{3/2}e^{-qa}`$ decreases on $`a\ge4`$. As in Appendix D, substitute $`a=4,\space m_{\ast}=4(1+Q)`$ and use $`(t/B)^4\le t/B`$. The pointwise upper bound is $`(t/B)U_R`$, where

```math
U_R=\frac{1.16\max(1,1/R)e^{-4q}}{\sqrt{2\pi}}
 \left\lbrace \begin{array}{ll}
 2\sqrt{m_{\ast}+1},& A=3,\\
 h_0\big(\sqrt{m_{\ast}+1}+(m_{\ast}+1)\sqrt{m_{\ast}+2}/r_0\big),& A\ge4 .
 \end{array}\right.
```

For each $`t`$ both cases have the same envelope $`(t/B)\max(U_C,U_R)`$. Integration against $`dt/t`$ therefore gives at most $`(1-A/B)\max(U_C,U_R)`$ on the entire interval. The two integral columns in the table include the factor $`1-A/B`$. The maximum suffices even if the cases switch repeatedly.

## 4. Recovering the conclusion

The last column sums to $`.131`$. The original far-tail bound remains $`.008M`$ and does not require the improved derivative constant. Combining this with the original estimates for the seam and the first two outer intervals yields

```math
J_{\ast}+\int|\mathcal E(t)|\thinspace dt/t
 \lt (.145+.144+.049)H_{\ast}+.131M'+.008M\le .477M'.
```

Assuming $`c_K\le0`$ gives $`0\lt M'\lt .954M'`$. When choosing a fresh multiplier for the final substitution, use $`.046M'`$ in Part II, (11). The subsequent estimates apply unchanged by $`H_{\ast}\le M'`$. Thus this argument can replace the positive lower bound on displacement, exponential decay in the spacing and the averaging of oppositely monotone functions in the middle range. All five rows involve fixed scalar substitutions that can be checked directly with the elementary remainder bounds at the end of Appendix D.

The [scalar check](../checks/Main/center.py) uses the [outward rounding routines](../checks/Audit2/intervals.py) to test 78 strict inequalities. See the [recorded output](../checks/Main/center.txt). In particular, the derivative estimate for large roots in Section 3 applies only to the last four rows.

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Supplements.pdf) / [Previous](Transfer.md) / [Next](Handoff.md)
