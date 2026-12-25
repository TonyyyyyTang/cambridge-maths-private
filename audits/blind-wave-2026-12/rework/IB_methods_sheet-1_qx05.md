# IB/methods/sheet-1/qx05 — blind solution

Sturm–Liouville form: $-(Py')'+Qy=\lambda wy$, with $w>0$. For $\alpha y''+\beta y'+\gamma y$ multiply by $\mu=\frac1\alpha\exp\int\frac\beta\alpha$; then $P=\exp\int\beta/\alpha$.

**(a)** $-2x=(1-x^2)'$, so it is already self-adjoint:
$$-\big((1-x^2)y'\big)'=n(n+1)\,y,$$
$P=1-x^2$, $Q=0$, $w=1$, $\lambda=n(n+1)$, on $-1<x<1$.

**(b)** $\int\frac{b-x}{x}dx=b\ln x-x$, so $P=x^be^{-x}$ and $\mu=x^{b-1}e^{-x}$ ($x>0$):
$$\big(x^be^{-x}y'\big)'-a\,x^{b-1}e^{-x}y=0,\quad\text{i.e. } -\big(x^be^{-x}y'\big)'=\lambda\,x^{b-1}e^{-x}y,\ \lambda=-a.$$
Check: $(x^be^{-x}y')'=x^{b-1}e^{-x}\,(xy''+(b-x)y')$. (For $x<0$ use $|x|^b$ in place of $x^b$.)

**Eigenvalue problem.** Put $y=e^{-2x}u$. Then $y'=e^{-2x}(u'-2u)$, $y''=e^{-2x}(u''-4u'+4u)$, and $y''+4y'+4y=e^{-2x}u''$. So the problem is exactly
$$u''=-\lambda u,\qquad u(0)=u(1)=0.$$
Multiply by $\bar u$ and integrate by parts: $\lambda\int_0^1|u|^2=\int_0^1|u'|^2$. So $\lambda$ is real and $\ge0$; $\lambda=0$ would make $u$ constant, hence 0. So $\lambda=k^2$, $k>0$, and $u=A\sin kx+B\cos kx$; $u(0)=0$ gives $B=0$, and $u(1)=0$ gives $\sin k=0$, $k=n\pi$. Thus
$$\lambda_n=n^2\pi^2,\qquad y_n=A_n\,e^{-2x}\sin n\pi x,\qquad n=1,2,3,\dots$$
each eigenvalue being simple.

**Orthogonality.** The integrating factor is $\exp\int4\,dx=e^{4x}$: the equation is $-(e^{4x}y')'-4e^{4x}y=\lambda e^{4x}y$, so the weight is $w=e^{4x}$. Directly,
$$\int_0^1e^{4x}y_m y_n\,dx=A_mA_n\int_0^1\sin m\pi x\sin n\pi x\,dx=\tfrac12A_n^2\,\delta_{mn}.$$

## Final results
- (a) $((1-x^2)y')'+n(n+1)y=0$, weight 1.
- (b) $(x^be^{-x}y')'-ax^{b-1}e^{-x}y=0$, weight $x^{b-1}e^{-x}$, eigenvalue $-a$.
- $\lambda_n=n^2\pi^2$, $y_n=e^{-2x}\sin n\pi x$, $n\ge1$; $\int_0^1e^{4x}y_my_n\,dx=\frac12\delta_{mn}$.

## Check output (IB_methods_sheet-1_qx05_check.py)
```
unweighted <y1,y2> = 0.05929820111045384
FD eigenvalues/pi^2: [ 0.99999622  3.99996757  8.99986842 15.99962165]
ok
```

## Confidence
High.
