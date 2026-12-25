# IB/methods/sheet-1/q12 — blind solution

Functions are real; $\langle f,g\rangle_w=\int_a^b wfg\,dx$. $R$ is defined for $y\neq0$, when $\int wy^2>0$.

## (a)
For $y\in V$, integrating by parts,
$$\langle Ly,y\rangle_w=\int_a^b[-(py')'+qy]y\,dx=-[py'y]_a^b+\int_a^b(py'^2+qy^2)dx=\int_a^b(py'^2+qy^2)dx,$$
as $y(a)=y(b)=0$. If $Ly=\lambda y$, $y\ne0$, the left side is $\lambda\int wy^2$, with $\int wy^2>0$. Dividing, $\lambda=R[y]$.

(Complex $\lambda,y$ give nothing new: with $\bar y$ in place of the second $y$, $\lambda\int w|y|^2=\int p|y'|^2+q|y|^2$, so $\lambda$ is real and the real and imaginary parts of $y$ satisfy the same equation.)

## (b)
$\lambda_1$ is finite, since $R[y]\ge\min_{[a,b]}q/w$. Write $N[y]=\int(py'^2+qy^2)$, $D[y]=\int wy^2$. For $\eta\in V$, $N[y_1+\epsilon\eta]$ and $D[y_1+\epsilon\eta]$ are quadratics in $\epsilon$ and $D[y_1]>0$, so $D>0$ for small $|\epsilon|$. Hence $y_1+\epsilon\eta\in V\setminus\{0\}$ and $F$ is differentiable near $0$. By definition of $\lambda_1$, $F(\epsilon)\ge\lambda_1=F(0)$, so $F$ has an interior local minimum at $0$ and $F'(0)=0$.

Compute, with $D=D[y_1]$, $N[y_1]=\lambda_1D$:
$$0=F'(0)=\frac{N'(0)-\lambda_1D'(0)}{D}=\frac2D\int_a^b\left(py_1'\eta'+qy_1\eta-\lambda_1wy_1\eta\right)dx=\frac2D\int_a^b\left[-(py_1')'+qy_1-\lambda_1wy_1\right]\eta\,dx,$$
where the boundary term $[py_1'\eta]_a^b$ vanishes as $\eta(a)=\eta(b)=0$. This holds for all $\eta\in V$ and the bracket is continuous, so by the given fact it is zero: $-(py_1')'+qy_1=\lambda_1wy_1$. Dividing by $w>0$, $Ly_1=\lambda_1y_1$.

**Comment.** $\lambda_1$ is an eigenvalue, and by (a) every eigenvalue is $R[y]$ for some $y\in V\setminus\{0\}$, hence $\geq\lambda_1$. So the minimum of $R$ is the smallest eigenvalue, and the minimiser is its eigenfunction. Any trial function $y\in V\setminus\{0\}$ gives an upper bound $\lambda_1\le R[y]$, and minimising $R$ over a family of trial functions gives good estimates (Rayleigh–Ritz); the error in $\lambda$ is second order in the error in $y$ as $F'(0)=0$.

**Second smallest.** Minimise $R$ over $V_1=\{y\in V\setminus\{0\}:\langle y,y_1\rangle_w=0\}$. Reason: $L$ is self-adjoint for $\langle\cdot,\cdot\rangle_w$ on $V$, so eigenfunctions with eigenvalue $\neq\lambda_1$ are orthogonal to $y_1$, and by (a) their eigenvalues are at least $\lambda_2=\inf_{V_1}R$. Conversely, let the infimum be attained at $y_2$. The argument above gives $\langle Ly_2-\lambda_2y_2,\eta\rangle_w=0$ for all $\eta\in V$ with $\langle\eta,y_1\rangle_w=0$. For $\eta=y_1$ it also holds, since
$$\langle Ly_2-\lambda_2y_2,y_1\rangle_w=\langle y_2,Ly_1\rangle_w-\lambda_2\langle y_2,y_1\rangle_w=(\lambda_1-\lambda_2)\langle y_2,y_1\rangle_w=0.$$
Every $\eta\in V$ is a multiple of $y_1$ plus an element orthogonal to it, so $Ly_2=\lambda_2y_2$. Here $\lambda_2>\lambda_1$: if they were equal, $y_1$ and $y_2$ would be independent solutions of one second-order linear ODE, both vanishing at $a$, whereas such solutions are all multiples of one. So $\lambda_2$ is the second smallest eigenvalue. Continue by imposing orthogonality to $y_1,y_2$, etc. In practice $y_1$ may be known only approximately, or one can use symmetry (e.g. odd trial functions about the midpoint when $p,q,w$ are even about it).

## (c)
$p=w=1$, $q=0$, $y=x(1-x)\in V$, $y'=1-2x$:
$$\int_0^1(1-2x)^2dx=\tfrac13,\qquad\int_0^1x^2(1-x)^2dx=\tfrac13-\tfrac12+\tfrac15=\tfrac1{30},\qquad R[y]=10.$$

Eigenvalues: $-y''=\lambda y$, $y(0)=y(1)=0$. By (a), $\lambda=\int y'^2/\int y^2>0$ ($y'\equiv0$ would give $y=0$). So $y=A\sin\sqrt\lambda x$ with $\sin\sqrt\lambda=0$, $\lambda=n^2\pi^2$, $n\ge1$. Thus $\lambda_{\min}=\pi^2$, with eigenfunction $\sin\pi x$.

By (b), $\lambda_{\min}=\min_VR\le R[x(1-x)]$, so $\pi^2\le10$.

*The minimum is indeed attained here* (so (b) applies without assumption): for $y\in V$,
$$y'^2-\pi^2y^2=(y'-\pi\cot(\pi x)\,y)^2+\left(\pi\cot(\pi x)\,y^2\right)',$$
and $\cot(\pi x)y^2\to0$ at both ends because $y=O(x)$, $O(1-x)$. So $\int y'^2\ge\pi^2\int y^2$, with equality iff $y\propto\sin\pi x$. As $x(1-x)$ is not such a multiple, in fact $\pi^2<10$.

## Final results
- (a) $\lambda=R[y]$. (b) $F'(0)=0$ since $0$ is an interior minimum of a differentiable $F$; $Ly_1=\lambda_1y_1$; $\lambda_1$ is the smallest eigenvalue, any trial function bounds it above; second smallest: minimise $R$ subject to $\langle y,y_1\rangle_w=0$.
- (c) $R=\frac{1/3}{1/30}=10$; $\lambda_{\min}=\pi^2\le10$.

## Check output (`IB_methods_sheet-1_q12_check.py`)
```
R[x(1-x)] = 10
identity y'^2-pi^2y^2=(y'-pi cot y)^2+(pi cot y^2)': ok
F'(0)=(2/D) int (wLy-R wy) eta: ok
eigenvalues of L (FD): [11.63458645 45.07136721] ; min R: 11.63459036837326 ; min R on y1-perp: 45.07143187011766
exit 0
```

## Confidence
High.
