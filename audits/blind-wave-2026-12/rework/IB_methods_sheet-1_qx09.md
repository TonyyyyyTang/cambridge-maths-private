# IB/methods/sheet-1/qx09 — blind solution

Inner product $\langle u,v\rangle=\int_0^1u\,v\,dx$ (weight 1; the $p_r$ are real, so a conjugate on $u$ changes nothing). Assume $p_r\in C^r[0,1]$, as the stated conditions require. "Self-adjoint" means $\langle u,\mathcal Lv\rangle=\langle\mathcal Lu,v\rangle$ for all $C^4$ functions $u,v$ satisfying the BCs.

## Part 1: conditions on the coefficients

**Adjoint.** Integrating by parts $r$ times,
$$\int_0^1u\,p_rv^{(r)}dx=\Big[\sum_{s=0}^{r-1}(-1)^s(p_ru)^{(s)}v^{(r-1-s)}\Big]_0^1+(-1)^r\int_0^1(p_ru)^{(r)}v\,dx .$$
In each boundary term $s+(r-1-s)=r-1\le3$, so either $s\le1$ or $r-1-s\le1$. If $s\le 1$, $(p_ru)^{(s)}$ involves only $u,u'$, which vanish at 0 and 1; otherwise the factor $v^{(r-1-s)}$ is $v$ or $v'$, which vanishes. So all boundary terms vanish and $\langle u,\mathcal Lv\rangle=\langle\mathcal L^\dagger u,v\rangle$ with
$$\mathcal L^\dagger u=(p_4u)''''-(p_3u)'''+(p_2u)''-(p_1u)'+p_0u .$$

**Reduction to equality of coefficients.** $\mathcal L$ is self-adjoint iff $\langle\mathcal L^\dagger u-\mathcal Lu,v\rangle=0$ for all admissible $u,v$. For fixed $u$, letting $v$ run over smooth functions supported in $(0,1)$ gives $\mathcal L^\dagger u=\mathcal Lu$ (the difference is continuous). Write $\mathcal L^\dagger u-\mathcal Lu=\sum_{r=0}^4c_ru^{(r)}$. Given $x_0\in(0,1)$ and $k\le4$, take a smooth $u$ supported in $(0,1)$ equal to $(x-x_0)^k/k!$ near $x_0$; evaluating at $x_0$ gives $c_k(x_0)=0$. So self-adjointness holds iff every $c_r\equiv0$ (the converse is immediate). By Leibniz,

- $c_4=p_4-p_4=0$
- $c_3=4p_4'-2p_3$
- $c_2=6p_4''-3p_3'$
- $c_1=4p_4'''-3p_3''+2p_2'-2p_1$
- $c_0=p_4''''-p_3'''+p_2''-p_1'$

**Only if.** $c_3=0$ gives $p_3=2p_4'$. Then $c_1=0$ gives $2p_1=4p_4'''-6p_4'''+2p_2'$, i.e. $p_1=p_2'-p_4'''$.

**If.** With these two relations $c_3=c_1=0$, $c_2=6p_4''-6p_4''=0$, and $c_0=p_4''''-2p_4''''+p_2''-(p_2''-p_4'''')=0$. Hence $\mathcal L^\dagger=\mathcal L$. $\square$

(Equivalently $\mathcal Ly=(p_4y'')''+\big((p_2-p_4'')y'\big)'+p_0y$.)

## Part 2: $y''''=\lambda y$, $y=y'=0$ at $0,1$

Here $p_4=-1$, $p_0=p_1=p_2=p_3=0$, so the operator is self-adjoint and the eigenvalues are real, with real eigenfunctions. Multiply by $y$ and integrate by parts twice (boundary terms vanish): $\int y''^2=\lambda\int y^2$. So $\lambda\ge0$, and $\lambda=0$ would give $y''=0$, hence $y=0$ by the conditions at 0. So $\lambda=k^4$ with $k>0$.

The general solution with $y(0)=y'(0)=0$ is $y=A(\cosh kx-\cos kx)+B(\sinh kx-\sin kx)$. The conditions at $1$ are
$$A(\cosh k-\cos k)+B(\sinh k-\sin k)=0,\qquad A(\sinh k+\sin k)+B(\cosh k-\cos k)=0 .$$
A non-zero $(A,B)$ exists iff $(\cosh k-\cos k)^2-(\sinh^2k-\sin^2k)=0$, i.e. $2-2\cos k\cosh k=0$:
$$\boxed{\cos k\,\cosh k=1}\qquad(k>0).$$

**Counting roots.** Let $g(k)=\cos k\cosh k$. Where $\cos k>0$, $g'/g=\tanh k-\tan k$.

- $0<k<\pi/2$: $\tan k>k>\tanh k$, so $g$ decreases from $g(0)=1$ and $g<1$: no root.
- $\cos k\le0$: $g\le0$: no root.
- $2m\pi-\frac\pi2<k\le2m\pi$ ($m\ge1$): $\tan k\le0$, so $g$ is strictly increasing, from $0$ to $\cosh2m\pi>1$: exactly one root, interior.
- $2m\pi\le k<2m\pi+\frac\pi2$: $\tan k$ increases from 0 to $\infty$ and $\tanh k<1$ stays positive. If $\tan k\ge 1$, $g$ is decreasing; on $\tan k<1$, $\cos k>1/\sqrt2$ and $g\ge\cosh(2\pi)/\sqrt2>1$, so no root there. Then $g$ falls strictly from a value $>1$ to 0: exactly one root.

So there are infinitely many roots, exactly one for each $n\ge1$:
$$k_{2m-1}\in\big((2m-\tfrac12)\pi,\,2m\pi\big),\qquad k_{2m}\in\big(2m\pi,\,(2m+\tfrac12)\pi\big),$$
which are strictly increasing in $n$. As $\cosh k>\cos k$, the coefficient matrix is non-zero, so each eigenvalue is simple. Hence $\lambda_n=k_n^4$, $\lambda_1<\lambda_2<\cdots\to\infty$.

**Large $n$.** $\cos k_n=\operatorname{sech}k_n\to0$, so $k_n$ is close to the zero of cosine at the end of its interval: $k_n=(n+\frac12)\pi-(-1)^n\delta_n$ with $0<\delta_n<\frac\pi2$, $\sin\delta_n=\operatorname{sech}k_n$, so $\delta_n\approx2e^{-(n+1/2)\pi}$. Therefore
$$\boxed{\lambda_n\approx\big(n+\tfrac12\big)^4\pi^4\sim n^4\pi^4},$$
with exponentially small error in $k_n$.

## Final results
- $\mathcal L$ self-adjoint iff $p_3=2p_4'$ and $p_1=p_2'-p_4'''$ (proved both ways).
- Eigenvalues $\lambda=k^4$ with $\cos k\cosh k=1$, $k>0$; infinitely many, simple; $k_1\approx4.7300$, $\lambda_1\approx500.56$, $\lambda_2\approx3803.5$.
- $\lambda_n\approx((n+\frac12)\pi)^4$ as $n\to\infty$.

Statement: no misprint. Implicit assumptions: weight 1 and $p_r$ sufficiently differentiable.

## Confidence
High.

## Check output (`IB_methods_sheet-1_qx09_check.py`)
```
adjoint minus L coefficients r=4..0: [0, -2*p3(x) + 4*Derivative(p4(x), x), -3*Derivative(p3(x), x) + 6*Derivative(p4(x), (x, 2)), -2*p1(x) + 2*Derivative(p2(x), x) - 3*Derivative(p3(x), (x, 2)) + 4*Derivative(p4(x), (x, 3)), -Derivative(p1(x), x) + Derivative(p2(x), (x, 2)) - Derivative(p3(x), (x, 3)) + Derivative(p4(x), (x, 4))]
<f,Lg>-<g,Lf> good,bad1,bad2: [0, 4/693, -26/231]
sign changes below 8.4pi: 7
1 4.730040744862704 500.56390174043247 500.56390172473715 1.01506768051414 0.9824776040593423
2 7.853204624095838 3803.537080497867 3803.537080399355 0.9996043308396793 1.0007772614769557
3 10.995607838001671 14617.630131122345 14617.630130789472 1.0000122051254714 0.9999664500560234
4 14.137165491257464 39943.79900570931 39943.79900323914 0.9999995897632427 1.0000014493175096
5 17.27875965739948 89135.40765718029 89135.40765285793 1.0000000145046568 0.9999999490421118
6 20.42035224562606 173881.31547166215 173881.31945427734 0.9999999994696276 1.000001015610336
PASS
```
