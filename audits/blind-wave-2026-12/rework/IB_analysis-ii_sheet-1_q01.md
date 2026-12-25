# IB/analysis-ii/sheet-1/q01: blind solution

**(a) No.** Let $f=\mathbf 1_{\{0\}}$ (so $f(0)=1$, $f(t)=0$ for $t\in(0,1]$), $f_n=f$ for every $n$, $x_n=1/n$, $x=0$. Then $f_n\to f$ uniformly, $f_n$ is continuous at $x_n$ (it is $0$ near $1/n$, one-sidedly when $n=1$), and $x_n\to0$, but $f$ is discontinuous at $0$.

**(b) No.** Let $f=0$ and $f_n(x)=\max\bigl(0,\,1-|n(1-x)-1|\bigr)$ on $[-1,1]$. Each $f_n$ is continuous, and $f_n(x)\ne0$ only if $0<n(1-x)<2$, i.e. $1-2/n<x<1$.

- For $r\in(0,1)$ and $n\ge 2/(1-r)$, $f_n=0$ on $[-r,r]$, so the convergence is uniform there.
- $f_n(\pm1)\to0$: $f_n(1)=0$ for all $n$, and $f_n(-1)=\max(0,1-|2n-1|)=0$ for all $n\ge1$. So $f_n\to0$ pointwise on $[-1,1]$.
- $f_n(1-1/n)=1$, so $\sup|f_n-f|=1$ for all $n$. The convergence is not uniform on $[-1,1]$.

**(c) Yes.** Let $D_n$ be the countable set of discontinuities of $f_n$. Then $D=\bigcup_nD_n$ is countable, while $[0,1]$ is uncountable, so pick $x\in[0,1]\setminus D$. Every $f_n$ is continuous at $x$. Given $\varepsilon>0$ choose $n$ with $\sup|f_n-f|<\varepsilon/3$, then $\delta>0$ with $|f_n(y)-f_n(x)|<\varepsilon/3$ for $y\in[0,1]$, $|y-x|<\delta$. For such $y$,
$$|f(y)-f(x)|\le|f(y)-f_n(y)|+|f_n(y)-f_n(x)|+|f_n(x)-f(x)|<\varepsilon .$$
So $f$ is continuous at $x$ (indeed at every point off the countable set $D$).

**(d) No.** Two steps: every continuous function is a uniform limit of differentiable ones, and there is a continuous function with no point of differentiability.

*Step 1.* Let $f:\mathbb R\to\mathbb R$ be continuous and set $f_n(x)=n\int_x^{x+1/n}f$. By the fundamental theorem of calculus $f_n$ is differentiable, $f_n'(x)=n(f(x+1/n)-f(x))$. Also $|f_n(x)-f(x)|\le\sup_{0\le h\le1/n}|f(x+h)-f(x)|$, which tends to $0$ uniformly for $x\in[0,1]$ because $f$ is uniformly continuous on $[0,2]$. (Weierstrass's polynomial approximation theorem would also do.)

*Step 2.* Let $d(x)$ be the distance from $x$ to the nearest integer and $f(x)=\sum_{k\ge0}2^{-k}d(2^kx)$. Terms are continuous and at most $2^{-k-1}$, so by the M-test $f$ is continuous on $\mathbb R$. Suppose $f|_{[0,1]}$ is differentiable at $x\in[0,1]$ (one-sided at an endpoint), with derivative $\ell$. For $m\ge1$ let $u_m=j2^{-m}$, $v_m=(j+1)2^{-m}$ be such that $x\in[u_m,v_m]$: take $j=\lfloor2^mx\rfloor$ if $x<1$ and $j=2^m-1$ if $x=1$. These intervals lie in $[0,1]$ and are nested.

First, $q_m:=\dfrac{f(v_m)-f(u_m)}{v_m-u_m}\to\ell$. Indeed $f(y)=f(x)+\ell(y-x)+\eta(y)(y-x)$ with $\eta(y)\to0$ as $y\to x$, so
$$|q_m-\ell|\le\frac{|\eta(v_m)|(v_m-x)+|\eta(u_m)|(x-u_m)}{v_m-u_m}\le\max(|\eta(u_m)|,|\eta(v_m)|)\to0.$$

Second, $q_m$ does not converge. If $k\ge m$ then $2^ku_m,2^kv_m\in\mathbb Z$, so the $k$th term vanishes at both points. If $k<m$ then $2^k[u_m,v_m]$ is an interval of length $2^{k-m}\le\frac12$ with endpoints consecutive multiples of $2^{k-m}$, hence lies in some $[i/2,(i+1)/2]$, on which $d$ is linear with slope $\pm1$. So $2^{-k}d(2^k\cdot)$ is linear on $[u_m,v_m]$ with slope $\epsilon_k=\pm1$, and by nesting $\epsilon_k$ does not depend on $m>k$. Thus $q_m=\sum_{k=0}^{m-1}\epsilon_k$ and $|q_{m+1}-q_m|=1$ for all $m$, so $(q_m)$ is not Cauchy: a contradiction.

So this $f$ is differentiable at no point of $[0,1]$, yet is the uniform limit on $[0,1]$ of the differentiable $f_n$ of Step 1.

## Final results
- (a) No: $f_n=f=\mathbf 1_{\{0\}}$, $x_n=1/n$.
- (b) No: moving tent of height 1 on $(1-2/n,1)$.
- (c) Yes: any point outside the countable union of discontinuity sets.
- (d) No: averages of a continuous nowhere differentiable function.

## Check output (`IB_analysis-ii_sheet-1_q01_check.py`)
```
sup|f_n-f| for n=4..512: [0.375, 0.25, 0.1562, 0.0937, 0.0547, 0.0312, 0.0175, 0.0097]
all checks passed
```

## Confidence
High.
