# IB/numerical-analysis/sheet-2/qx05: blind solution

## Order conditions
Substitute the exact solution $y$ and Taylor-expand about $t=t_n$ (the argument is componentwise, so take $y$ scalar, using $f(t,y(t))=y'(t)$):
$$\sum_{m=0}^3a_my(t+mh)-h\sum_{m=0}^2b_my'(t+mh)=\sum_{k\ge0}\frac{h^k}{k!}c_k\,y^{(k)}(t),\qquad c_k=\sum_{m=0}^3a_mm^k-k\sum_{m=0}^2b_mm^{k-1}.$$
(For $k=0$ the second sum is absent; $0^0=1$.) The method has order at least 4 iff this is $O(h^5)$ for all sufficiently smooth solutions, i.e. iff $c_0=\dots=c_4=0$. Necessity holds because $y=t^k$, which solves $y'=kt^{k-1}$, must be admitted.

By linearity, $c_0=\dots=c_4=0$ is equivalent to
$$\sum_{m=0}^3a_m\,p(m)=\sum_{m=0}^2b_m\,p'(m)\quad\text{for every polynomial }p\text{ of degree}\le4.\tag{*}$$

## The two conditions
Suppose the method has fourth order. Choose polynomials that eliminate the $b_m$.

- $p=1$: $\ a_0+a_1+a_2+1=0$.
- $p(x)=x^2(x-2)^2$: $\ p'(x)=4x(x-1)(x-2)$ vanishes at $0,1,2$, and $p(0)=0,\ p(1)=1,\ p(2)=0,\ p(3)=9$. So (*) gives $a_1+9a_3=0$, i.e. $a_1=-9$.

Then $a_0+a_2=-1-a_1=8$. So fourth order requires
$$a_1=-9,\qquad a_0+a_2=8.\qquad\blacksquare$$

(These are also sufficient for a suitable choice of $b$: $1,x,x^2,x^3,x^2(x-2)^2$ span the quartics, and the conditions for $x,x^2,x^3$ determine $b$ uniquely, namely $b_0=\frac{a_2}{3}-3,\ b_1=\frac{4a_2}{3}-6,\ b_2=\frac{a_2}{3}+3$. So fourth-order methods of this form do exist, as a one-parameter family.)

## The root condition fails
With these conditions,
$$\rho(w)=w^3+a_2w^2-9w+8-a_2=(w-1)\,q(w),\qquad q(w)=w^2+(1+a_2)w+(a_2-8).$$
Let $r_1,r_2$ be the zeros of $q$. Then
$$(1+r_1)(1+r_2)=q(-1)=1-(1+a_2)+a_2-8=-8.$$
If the root condition held (all zeros of $\rho$ in $|w|\le1$, those on $|w|=1$ simple), then $|1+r_1|\,|1+r_2|\le2\cdot2=4<8$, a contradiction. So for every $a_2$ the polynomial $\rho$ has a zero with $|w|>1$; indeed $\max|1+r_i|\ge\sqrt8$ gives a zero with $|w|\ge2\sqrt2-1\approx1.83$. The method cannot be both of fourth order and satisfy the root condition. $\blacksquare$

## Comparison
By the Dahlquist equivalence theorem (convergent iff order $\ge1$ and root condition), no fourth-order method of this form converges. The method is explicit ($b_3=0$) with $s=3$ steps. This agrees with the Dahlquist first barrier: a convergent $s$-step method has order at most $s$ if explicit (here 3, attained by three-step Adams–Bashforth), and at most $s+1$ ($s$ odd) or $s+2$ ($s$ even) if implicit. I have not seen the lecture notes, so I am assuming "Theorem 8.9" is a statement of this type. There are 6 free coefficients and only 5 conditions, so order 4 is reachable algebraically, and it is stability that forbids it.

## Final results
- Order 4 $\Rightarrow a_1=-9,\ a_0+a_2=8$
- $\rho=(w-1)(w^2+(1+a_2)w+a_2-8)$, $(1+r_1)(1+r_2)=-8$: root condition impossible

Confidence: high (the identity of "Theorem 8.9" is assumed).

## Check output (IB_numerical-analysis_sheet-2_qx05_check.py)
```
order-4 family: [{a0: 8 - a2, a1: -9, b0: a2/3 - 3, b1: 4*a2/3 - 6, b2: a2/3 + 3}]
order>=5 iff a2 in [18]  c6 there: 36
min over a2 of the largest root modulus of q ~ 3.0  ; proved lower bound 2sqrt2-1 = 1.8284271247461903
local error ratio h->h/2 (expect ~2^5): 34.086325902919455
OK
```
