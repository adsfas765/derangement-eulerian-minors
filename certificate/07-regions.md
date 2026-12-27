**The eight-layer certificate route** / 7 of 10 / Unverified AI-assisted draft

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](06-near.md) / [Next](08-lambert.md)

## Appendix C (continued)

### 5. The left region and two radial tail sums

First verify the boundary angle comparison for $`\beta=.37`$. For $`X=-s\le-3`$ take $`c=1.05\gt 1+e^{-3}`$ and use $`\alpha(-s)\ge\sin\alpha(-s)`$ to obtain

```math
\frac{\alpha(X+1+e^X)-\alpha(X)}{\alpha(X)}
   \le \frac{c\sqrt{s^2+\pi^2}}{(s-c)^2+\pi^2}\lt .37 .
```

The last fraction satisfies the bound at $`s=3`$ and its derivative has the sign of $`-s^3+(c^2-\pi^2)s+2c\pi^2\lt 0`$. For $`X\ge3`$ use $`1.37\alpha(3)\gt \pi`$. In the middle range the program checks the 600 intervals $`[i/100,(i+1)/100]`$ by verifying $`1.37\alpha(i/100)\gt \alpha((i+1)/100+1+e^{(i+1)/100})`$.

Apply item 3 of Section 1 along the path
$`\xi(y)=\xi(\alpha)+\beta^{-1}(\log\cos(\beta\alpha)-\log\cos(\beta y))`$
from the lower to the upper bank. Along the path $`\Re H`$ is nondecreasing because $`\xi'(y)=\tan(\beta y)`$. The path stays in the domain since $`\xi(y)\le\xi(\alpha)`$ and the height of the upper bank decreases. Thus

```math
R=|w|\cos(\beta\alpha(X))^{-1/\beta},\quad
 t\le -Z(-R),\quad |b|\gt R\space \Longrightarrow\space r/t\ge|b|/R . \qquad\text{(11)}
```

The last step uses the decrease of $`a(r)/r`$. For $`X\lt -1.2`$, a check at $`-1.2`$ gives $`R\lt 1.1`$, hence $`t\lt 1.1`$. For $`b=w+2\pi i`$ we have $`2\pi\le |b|\lt 8`$, hence $`r\gt 2`$. Integrating with (7) and (8) gives the upper bound
$`M(1+8/15)(.55)^p\le.000517`$.

For $`-1.2\le X\le1.1`$ use (1) directly. For the first actual and constant-step shifts, respectively, the ratios $`|b|/R`$ are

```math
k(X)=\cos(\beta\alpha)^{1/\beta}
       \sqrt{\frac{X^2+9\pi^2}{X^2+\pi^2}},\qquad
 h_1(X)=\cos(\beta\alpha)^{1/\beta}
       \sqrt{\frac{X^2+(1+2/P)^2\pi^2}{X^2+\pi^2}} .
```

For $`\ell\ge2`$, both shifts have $`|b|/R`$ at least $`k(X)(2\ell+1)/3.03`$. On $`[i/50,(i+1)/50]`$, $`-60\le i\le54`$, use the largest possible $`|X|`$ and the upper bounds at the right endpoint for $`P,\alpha`$ to bound $`k(X),h_1(X)`$ below by $`k,h_1`$, both greater than $`1.35`$. Let $`\mathcal B`$ denote the upper bound in item 2 of Section 1. Bound $`\alpha,e^X`$ separately at the endpoints and take the full range of $`X^2`$ over the interval. By (7), (8), (11) and $`dt/t=B'(-X)dX`$, the upper bound on each interval is

```math
\frac{\mathcal B M p}{50}
 \left[\left(1+2(.606)^p(1+5/(2(p-1)))\right)k^{-p}
       +h_1^{-p}\right].
```

The tail sum in parentheses is bounded by the first term of a decreasing function plus its subsequent integral. The total is less than $`.027`$.

For the remainder assume $`X\ge1.1`$. Then $`P\gt .75`$ and we use (10). Each term has $`\Im b\ge(2\ell+1)\pi P`$, so (2) gives

```math
r\gt 3.4\quad(\ell\ge1),\qquad r\gt 7\quad(\ell\ge2),\qquad
  r\gt 4.1\ell\quad(\ell\ge5),\qquad |b|\lt 2.25r .
```

For the third inequality check $`\ell=5`$, then compare derivatives. Suppose that in each pair $`r\ge r_0\ge3.4`$ and $`t\le t_0\le(1-1/p)r_0`$. By (7), (8) and the decrease of $`(1+r/6)r^{-p}`$, the integral of each pair over $`0\lt t\le t_0`$ is at most $`V_0(r_0,t_0)=2M(1+r_0/6)(t_0/r_0)^p`$. Thus the combined integrals for $`\ell\le4,\space t\le2.25`$ and $`\ell\ge5,\space t\le12`$ are less than $`.016`$, with explicit upper bound

```math
V_0(3.4,2.25)+3V_0(7,2.25)+V_0(20.5,12)(1+5/(p-2)).
```

The last term uses $`V_0(4.1\ell,12)/V_0(20.5,12)\le(5/\ell)^{p-1}`$.

### 6. Interval verification over the entire middle region

#### Derivatives along the upward ray

Let $`u=c+iY,\space c\ge t\gt 0,\space Y\gt 0`$. By the argument representation in Section 2,

```math
0\lt \arg W'(u)\le\min\left(1/Y,\space \pi/t,\space (\pi/t+\theta(t))/2\right). \qquad\text{(12)}
```

For the first bound take the maximum of the Poisson kernel. For the third, on $`(0,t)`$ the Poisson kernel increases with $`s`$ while $`\theta(s)`$ decreases. Thus the mean of their product is at most the product of their means, as follows by double integration of the product of the differences. This interval contributes at most $`\pi/t`$ times its Poisson mass. On the remainder the boundary values are at most $`\theta(t)`$. The mass is at most $`1/2`$ and $`\theta(t)\le\pi/t`$, so the sum gives the claim.

For $`X\ge1.1,\space t\ge2.25`$ we have $`\theta(t)\lt .56`$, hence the third bound in (12) is less than $`1`$. Along the upward ray $`w+i y`$ the derivative of $`Z`$ in the direction of motion is $`i/W'(Z)`$, so its real coordinate increases strictly from the outset. Thus $`c\ge t`$ throughout, the imaginary coordinate also increases strictly, and
$`d\Re Z/d\Im Z=\tan(\arg W'(Z))`$. If $`y\ge2\pi P`$, then $`Y\gt \pi(3P-1)\gt 3.92`$. For $`0\le v\le1`$ use $`\tan v\le1.56v`$ and integrate $`\min(1,1/Y)`$ with respect to the imaginary coordinate to get

```math
0\lt \delta\le1.56(1+\log Y)\lt Y .
```

In the last step compare values at $`Y=3.92`$ and then derivatives. Thus (9) applies throughout the middle region.

#### Bounds on each region

Consider $`2.25\le t\le12,\space \ell\le4`$. Divide the range of $`t`$ into $`[a,b_1]=[i/4,(i+1)/4]`$ for $`9\le i\le47`$. Split the range of $`X`$ into $`[1.1,1.9]`$ and $`[1.9,\infty)`$ and denote the left endpoint by $`x_0`$. In the first interval $`r/t\ge1`$ since $`k(1.9)\gt 1`$ and $`k`$ decreases on the positive half-axis. Also $`t\lt 6`$ since $`1.9P(1.9)\lt 6-U(6)`$. Separate the shifts into two groups, with $`j=1`$ for $`\ell=1`$ and $`j=2`$ for $`\ell=2,3,4`$. For each region first compute

```math
X_0=\max(x_0,a-U(a)),\quad
 P_0\le P(X_0),\quad A_0=\max(x_0P_0,a-U(a)),\qquad
 V_1=(2j+1)\pi P_0 .
```

Then $`X\ge X_0,\space XP\ge A_0,\space \Im b\ge V_1`$. Choose $`W_0\le\sqrt{A_0^2+V_1^2}`$, so that $`r+U(r)\ge W_0`$. Let $`r_1=W_0-U(W_0)\gt 0`$. By concavity of $`U`$ the tangent at $`r_1`$ gives

```math
r\ge r_1+\frac{r_1+2}{r_1+3}(W_0-r_1-U(r_1)).
```

Divide the right side by $`b_1`$ to get a lower bound for $`r/t`$, denoted by $`R`$. When $`x_0=1.1`$, take the maximum of this bound and 1. In the computation we round $`U`$ up to rational values. This allows smaller choices of $`r_1`$ and leaves the tangent argument unchanged. In every region $`R\gt .6`$.

For $`j=1,2`$ take $`(c,d)=(2,.56),(2.5,.85)`$, respectively. Write $`p_0=10`$ and

```math
C=M p_0\left(1+\frac{c b_1+U(c b_1)}{15}\right).
```

If $`r\ge ct`$, then (7), (8) and the decrease of $`(1+(r+U(r))/15)r^{-p}`$ bound each term by $`C c^{-p_0}`$. Otherwise $`R\lt c`$. Put $`s=\delta/Y,\space z=Y/t`$. By (12),

```math
\begin{aligned}
 0\le s\le s_1&=\min\left(1,\tan\min\left(\frac\pi a,
       \frac{\pi/a+\arg(X_0+1+e^{X_0}+i\pi)}2\right)\right),\\
 z_0=(V_1-\pi)/b_1&\le z\le z_1=c+U(ca)/a .
 \end{aligned}
```

The upper bound on the second line follows from $`Y\lt |b|\le r+U(r)`$. If $`z_0\ge z_1`$ this case cannot occur.

Choose $`Q`$ to bound $`\max(0,d-\log R)`$ from above. Since $`\log(1+v)\ge2v/(2+v)`$,

```math
1/q\le\frac{\delta}{t+r}+\frac{\delta}{2H_0}
      \le \frac{s z}{1+R}+\frac{s^2}{1+s^2}.
```

Put

```math
\begin{aligned}
 D(s,z)&=\tfrac12\log((1+sz)^2+z^2),\qquad
 U_1(s,z)=Q\left(\frac{s z}{1+R}+\frac{s^2}{1+s^2}\right),\\
 F_0(s,z)&=D(s,z)-U_1(s,z),\\
 F_1(s,z)&=(1-1/p_0)D(s,z)-U_1(s,z)+a s z/p_0 .
 \end{aligned}
```

The program verifies $`Q\lt 2,\space Q/(1+R)\le.9`$. For both functions $`F_i`$ the derivative $`\partial_z`$ is nonnegative at $`z=0`$, and the sign of $`\partial_z^2`$ is that of $`1-(s+(1+s^2)z)^2`$. Thus for fixed $`s`$ both minima occur at one of the endpoints $`z_0,z_1`$. For fixed $`z`$ we have $`\partial_s^2 F_i\le2`$ since $`\partial_s^2 D\le1`$ and the second derivative of $`s^2/(1+s^2)`$ is $`2(1-3s^2)/(1+s^2)^3\ge-1/2`$. By concavity of $`F_i-s^2`$, on any subinterval the value of $`F_i`$ is at least the smaller endpoint value minus a quarter of the squared length. Thus on the full interval any

```math
f_i\le \min_{\substack{z=z_0,z_1\\0\le h\le4}}
          F_i(hs_1/4,z)-s_1^2/64
```

serves as a lower bound. In each case we verify $`f_0,f_1\gt 0`$.

The two checks serve different purposes. The bound $`D-Q/q\ge f_0\gt 0`$ allows us to use (9) and to replace $`p`$ by $`p_0`$ in the first alternative. Since $`\delta=t s z\ge a s z`$, we have

```math
e^{-\delta}\frac{|u|}{\pi Y}\thinspace e^{-p(D-Q/q)}
 \le \frac{\exp\!\big(-(p_0-1)D+p_0 U_1-a s z\big)}{\pi z_0}
 \le \frac{e^{-p_0 f_1}}{\pi z_0}.
```

Retaining $`\max(1,t/r)`$ in the radial bound yields the following combined upper bound per term.

```math
\max\left\lbrace C c^{-p_0},\
            \frac{e^{-p_0 f_1}}{\pi z_0},\
            C(1+Q/2)\max(1,1/R)e^{-p_0d}\right\rbrace . \qquad\text{(13)}
```

If $`R\ge c`$ or $`z_0\ge z_1`$, only the first term is needed. Multiply the two group bounds by 2 and 6, respectively, and add. Take the maximum over the admissible $`X`$ intervals, multiply by $`\log(b_1/a)`$ and sum over $`i`$. The $`2(39+15)=108`$ regions give a total of at most $`.187086`$.

### 7. Small disks in the far region and the infinite sum

Now $`t\ge12`$, $`X\ge t-U(t)\gt 7.3,\space P\gt .999`$, and $`\theta(t)\le\pi e^{-X}`$. Thus
$`t\theta(t)\le\pi e^{1.98}t(t+2)e^{-t}\lt .03`$.
By the third bound of (12), along the upward ray we have $`\arg W'\lt 1.59/t`$. For $`y\ge2\pi P`$ write $`Z(w+i y)=t+\delta_0+iY_0`$. Then $`0\lt \delta_0\le1.65Y_0/t`$.

Throughout the complex disk $`|v-y|\le4/t`$ we have
$`\Im b\ge3\pi P-4/t\gt 9.08\gt \pi`$, so $`b\in\mathcal D`$. By $`0\lt \Im(W(u)-u)\lt \pi`$ we have $`Y\gt 9.08-\pi\gt 5.9`$. The integral representation gives $`\Re W'(u)\ge1-1/(2Y)`$, hence $`|Z'(b)|\lt 1.1`$. Thus

```math
|u-(t+\delta_0+iY_0)|\le4.4/t,\qquad
 -4.4/t\le\delta\le2.55Y/t,\qquad
 |u|\gt t,\qquad |u|/(\pi Y)\lt .11t.
```

For the second upper bound use $`1.65(1+4.4/(12\cdot5.9))+4.4/5.9\lt 2.55`$, for the third estimate use $`|u|^2\ge(t-4.4/t)^2+5.9^2`$, and for the last use $`|u|/Y\le1+t/Y+2.55/t`$. We also have $`r\gt .55t`$. Indeed, bounding the logarithm by its tangent at 12 gives

```math
\Re b\ge t-U(t)-4/t\ge.928t-4.1,\qquad
 .55t+U(.55t)\le.614t+3.37 .
```

The program verifies that $`(.928t-4.1)^2+9.08^2-(.614t+3.37)^2`$ is a quadratic with positive leading coefficient and negative discriminant. Thus $`.55t+U(.55t)\lt |b|`$.

We show that $`|\mathcal F(v)|\le.16 t`$ throughout the disk. If $`r\ge1.5t`$, the function $`r\mapsto(1+(r+U(r))/15)r^{-p}`$ is strictly decreasing (since $`r U'(r)\lt 1`$), so we can take $`r=1.5t`$ in the bounds (7) and (8). This gives $`e^{4/t}Mp(1+1.92t/15)(1.5)^{-p}`$ since $`1.5t+U(1.5t)\lt 1.92t`$. If $`\delta\le0`$, then $`|u|\gt t`$ implies $`|u-\rho|\ge|t-\rho|`$, so $`L_u\le1`$ and (7) gives $`.11t e^{4.4/t}\lt .16t`$. In the remaining case $`r\lt 1.5t,\space \delta\gt 0`$, we have

```math
Y\lt 1.92t,\quad z=\delta/t\lt .41,\quad
 H_0/t\ge Y/5.1\gt 1.15,\qquad \delta\lt Y.
```

In (9) take $`d=.29,\space Q=.89`$, which is admissible since $`\log(1/.55)\lt .60`$. The function $`g(z)=\log(1+2z+2z^2)/(2z)`$ decreases because its numerator is concave on the positive axis and vanishes at zero. Since $`h\log(1+c/h)`$ increases with $`h`$, we obtain

```math
qD\ge(H_0/t)\log(1+(t+r)/H_0)\thinspace g(z)
       \gt 1.15\log(1+1.55/1.15)\thinspace g(.41)\gt .91 .
```

Thus the first alternative of (9) gives $`L_u\le1`$, which suffices. The second gives

```math
\frac{e^{4/t}}{.55}Mp(1+1.92t/15)(1+.89/2)e^{-.29p}\lt .16t .
```

The preceding comparisons in $`t`$ are tightest at $`12`$. We may choose a different bound at each point because all bounds apply to the same analytic function on the same disk.

For $`\ell\gt .6t,\space y\ge2\pi\ell P`$ we have $`y\gt 45,\space .8y+U(.8y)\lt y\lt |b|`$, hence $`r\gt .8 y\gt 4\ell`$. Since $`r\gt 28`$, we have $`|b|\lt 1.5 r`$. Also $`M e^{4/t}\lt 1`$, so throughout the disk we have

```math
|\mathcal F(v)|\le p(1+4\ell/8)(t/(4\ell))^p\le .001 t(t/\ell)^4 .
```

The last step uses $`1+4\ell/8\lt .64\ell`$ and $`t/(4\ell)\lt 1/2.4`$.

By the Cauchy estimate the derivative at a real shift is at most the corresponding disk bound times $`t/4`$ in absolute value. The distance within each pair in (10) is $`2\pi(1-P)\le2\pi e^{-X}`$. Since
$`\sum_{\ell\gt .6t}\ell^{-4}\le1/(3(.6t-1)^3)\lt 2.5/t^3`$, we get

```math
|\Pi E_0|\le(\pi/2)e^{-X}t^3(.16\cdot.6+.001\cdot2.5)
       \lt (\pi/2)\cdot.099\cdot8.5\thinspace t^4e^{-t}.
```

Here we used $`e^{-X}\le e^{1.98}(t+2)e^{-t}\lt 8.5t e^{-t}`$. An upper bound for the integral is

```math
(\pi/2)\cdot.099\cdot8.5\thinspace (12^3+3\cdot12^2+6\cdot12+6)e^{-12}\lt .019.
```

### 8. Exact reproduction and coverage

From the repository root run **python -I -B -S checks/D/near_check.py**. The program uses only the standard library. Leave assertions enabled. The D directory contains the [source](../checks/D/near_check.py) and [run log](../checks/D/near_check.txt). All decimals are exact rationals.

- The elementary functions use rational arithmetic. Rounding is directed as required, usually in units of $`10^{-10}`$. For exponentials reduce the argument to $`[0,1]`$ and sum the positive series through degree 20. The partial sum is a lower bound. Add twice the term of degree 21 for the upper bound and raise the bounds to the sixteenth power. Use reciprocals for negative arguments. For logarithms use reciprocals and powers of 2 to reduce to $`[1,2]`$, set $`z=(x-1)/(x+1)`$ and use $`2\sum_{j=1,3,\ldots,29}z^j/j`$ with tail bound $`2z^{31}/(31(1-z^2))`$. Use Machin's formula for pi. For arctangents use sign changes, reciprocals and subtraction of $`\pi/4`$ to bring the argument into $`[-1/2,1/2]`$. Bound the remainder after 17 terms by the next term. The lower bound for cosine through degree 6 and the upper bound for sine through degree 5 are used on $`[0,1]`$.
- Square roots use integer square roots. For a lower bound on $`\cos(.37\alpha)^{100/37}`$ use bisection on a $`10^{-8}`$ grid, then verify by raising to integer powers. Only a lower bound for $`e^{p_0 f_1}`$ is needed, so replace arguments exceeding 16 by 16.
- Each quantity of the form $`p e^{-cp}`$ has $`c\ge1/p_0`$, so $`p=p_0=10`$ already gives a uniform upper bound. All purely decaying powers and the factors $`1/(p-1),1/(p-2)`$ in the tail sums are also largest there. The term $`a s z`$ retained in (13) is independent of $`p`$. The separate check of $`f_0\gt 0`$ ensures that $`a s z/p_0`$ is never treated as a gain growing with $`p`$.

A run with Python 3.12.9 exited with status 0. The regional upper bounds in order were $`.000517,.026014,.015751,.187086,.018177`$. Their sum gives

```math
\int_0^\infty|\Pi E_0|\thinspace dt/t
       \le (49509/200000)L \lt  L/4 .
```

This proves (1).

---

[Repository](../README.md) / [Contents](README.md) / [PDF](../Certificates.pdf) / [Previous](06-near.md) / [Next](08-lambert.md)
