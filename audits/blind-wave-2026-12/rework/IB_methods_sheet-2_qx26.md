# IB/methods/sheet-2/qx26: blind solution

## Part 1: self-adjoint form
"Self-adjoint" here refers to the differential operator: $\mathcal L=\mathcal L^\dagger$, equivalently $v\mathcal Lu-u\mathcal Lv$ is an exact derivative, so $\int_a^b(v\mathcal Lu-u\mathcal Lv)dx$ is a boundary term only (which vanishes under suitable boundary conditions). Coefficients are assumed smooth enough ($p_r\in C^r$).

Integrating by parts, for all $u,v$, $\int v\,\mathcal Lu\,dx=[\ldots]+\int u\,\mathcal L^\dagger v\,dx$ with $\mathcal L^\dagger v=\sum_r(-1)^r(p_rv)^{(r)}$. Leibniz gives
$$\begin{aligned}\mathcal L^\dagger v={}&p_4v''''+(4p_4'-p_3)v'''+(6p_4''-3p_3'+p_2)v''\\&+(4p_4'''-3p_3''+2p_2'-p_1)v'+(p_4''''-p_3'''+p_2''-p_1'+p_0)v.\end{aligned}$$

**Only if.** Suppose the integral identity $\int v\mathcal Lu=\int u\mathcal Lv$ holds whenever boundary terms vanish, in particular for all smooth $u$ of compact support in the interval. Then $\int u(\mathcal L^\dagger v-\mathcal Lv)=0$ for all such $u$, so $\mathcal L^\dagger v=\mathcal Lv$ for every smooth $v$. At any point $v,v',\dots,v''''$ can be prescribed independently, so coefficients agree:
- $v'''$: $4p_4'-p_3=p_3\Rightarrow p_3=2p_4'$.
- $v'$: $2p_1=4p_4'''-3p_3''+2p_2'=4p_4'''-6p_4'''+2p_2'\Rightarrow p_1=p_2'-p_4'''$.

**If.** Under these two conditions the $v'''$ and $v'$ coefficients agree, and the others do automatically: $v''$: $6p_4''-3p_3'=0$; $v$: $p_4''''-p_3'''+p_2''-p_1'=p_4''''-2p_4''''+p_2''-p_2''+p_4''''=0$. So $\mathcal L^\dagger=\mathcal L$. Explicitly
$$\mathcal Ly=(p_4y'')''+(qy')'+p_0y,\qquad q=p_2-p_4'',$$
$$v\mathcal Lu-u\mathcal Lv=\frac d{dx}\Big[v(p_4u'')'-v'p_4u''-u(p_4v'')'+u'p_4v''+q(vu'-uv')\Big].\ \blacksquare$$

## Part 2: eigenvalues of $y''''=\lambda y$, $y=y'=0$ at $0,1$
Here $p_4=-1$, other $p_r=0$: self-adjoint, and the boundary conditions kill the boundary term.

**All eigenvalues are real and positive.** Multiply by $\bar y$ and integrate by parts twice: $\lambda\int_0^1|y|^2=\int_0^1|y''|^2$. So $\lambda$ is real and $\ge0$; $\lambda=0$ forces $y''=0$, and $y(0)=y'(0)=0$ then gives $y\equiv0$. So $\lambda=k^4$, $k>0$.

**Eigenvalue equation.** The solutions with $y(0)=y'(0)=0$ are $y=A(\cosh kx-\cos kx)+B(\sinh kx-\sin kx)$. The conditions at $1$:
$$A(\cosh k-\cos k)+B(\sinh k-\sin k)=0,\quad A(\sinh k+\sin k)+B(\cosh k-\cos k)=0.$$
A nontrivial solution exists iff $(\cosh k-\cos k)^2-(\sinh^2k-\sin^2k)=2-2\cosh k\cos k=0$:
$$\cosh k\cos k=1.$$

**Infinitely many roots, located exactly.** Let $g(k)=\cosh k\cos k$; $g'=\sinh k\cos k-\cosh k\sin k$, and where $\cos k\neq0$, $g'=g(\tanh k-\tan k)$.
- $0<k<\pi/2$: $\tanh k<k<\tan k$, so $g'<0$ and $g<g(0)=1$: no root. If $\cos k\le0$, $g\le0$: no root.
- For $m\ge1$, on $((2m-\frac12)\pi,2m\pi]$: $\cos k>0\ge\sin k$, so $g'>0$, and $g$ rises from $0$ to $\cosh2m\pi>1$: exactly one root, in the interior.
- On $[2m\pi,(2m+\frac12)\pi)$: $\tanh k-\tan k$ is strictly decreasing (derivative $\operatorname{sech}^2k-\sec^2k<0$), positive at the left end and $\to-\infty$; so $g$ rises from a value $>1$, then falls to $0$: exactly one root.

So the positive roots are $k_1<k_2<\cdots$ with $k_{2m-1}\in((2m-\frac12)\pi,2m\pi)$, $k_{2m}\in(2m\pi,(2m+\frac12)\pi)$, infinitely many, giving distinct positive eigenvalues $\lambda_n=k_n^4$, $\lambda_1<\lambda_2<\cdots$. (Each is simple: $\cosh k>\cos k$ fixes $A:B$.) $\blacksquare$

**Large $n$.** $\cos k_n=\operatorname{sech}k_n\to0$, so by the intervals above $k_n=(n+\frac12)\pi+\delta_n$ with $\delta_n\to0$; from $\cos((n+\frac12)\pi+\delta)=(-1)^{n+1}\sin\delta$,
$$\delta_n\approx(-1)^{n+1}2e^{-(n+1/2)\pi}.$$
Hence
$$\lambda_n\approx\left(n+\tfrac12\right)^4\pi^4\sim n^4\pi^4,$$
with exponentially small relative error. Numerically $k_1=4.7300$, $\lambda_1=500.56$, $\lambda_2=3803.5$, $\lambda_3=14617.6$ (approximation: $493.1,\ 3805.0,\ 14617.5$).

## Final results
- $\mathcal L=\mathcal L^\dagger\iff p_3=2p_4'$, $p_1=p_2'-p_4'''$; then $\mathcal Ly=(p_4y'')''+((p_2-p_4'')y')'+p_0y$.
- $\lambda_n=k_n^4$, $\cosh k_n\cos k_n=1$, $k_n>0$; all eigenvalues are positive.
- $\lambda_n\approx[(n+\frac12)\pi]^4$ as $n\to\infty$.

Statement: no misprint; "self-adjoint" must be read as formal self-adjointness (up to boundary terms).

Confidence: high.

## Check output (`IB_methods_sheet-2_qx26_check.py`)
```
coefficients of v^(r) in L*v-Lv: [-Derivative(p1(x), x) + Derivative(p2(x), (x, 2)) - Derivative(p3(x), (x, 3)) + Derivative(p4(x), (x, 4)), -2*p1(x) + 2*Derivative(p2(x), x) - 3*Derivative(p3(x), (x, 2)) + 4*Derivative(p4(x), (x, 3)), -3*Derivative(p3(x), x) + 6*Derivative(p4(x), (x, 2)), -2*p3(x) + 4*Derivative(p4(x), x), 0]
vanish under conditions: [0, 0, 0, 0, 0]
L=(p4 y'')''+(q y')'+p0 y: True
Lagrange identity: True
max imag/real 0.0
1 k 4.73004074 k^4 500.5639 Chebyshev 500.5639 ((n+1/2)pi)^4 493.13352 delta/pred 0.9824776040593423
2 k 7.85320462 k^4 3803.53708 Chebyshev 3803.53708 ((n+1/2)pi)^4 3805.04262 delta/pred 1.0007772614769557
3 k 10.99560784 k^4 14617.63013 Chebyshev 14617.63013 ((n+1/2)pi)^4 14617.45172 delta/pred 0.9999664500560234
4 k 14.13716549 k^4 39943.79901 Chebyshev 39943.79901 ((n+1/2)pi)^4 39943.81539 delta/pred 1.0000014493175096
5 k 17.27875966 k^4 89135.40766 Chebyshev 89135.40766 ((n+1/2)pi)^4 89135.40636 delta/pred 0.9999999490421118
6 k 20.42035225 k^4 173881.31547 Chebyshev 173881.31547 ((n+1/2)pi)^4 173881.31556 delta/pred 1.000001015610336
no root in (0,3pi/2): True
smallest eigenvalue positive, none missed: True True
```
