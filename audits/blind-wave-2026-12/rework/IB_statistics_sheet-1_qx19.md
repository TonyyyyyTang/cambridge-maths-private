# IB_statistics_sheet-1_qx19: blind solution

$T\sim B(2,p)$, $0\le p\le1$, so $P(T=0)=(1-p)^2$, $P(T=1)=2p(1-p)$, $P(T=2)=p^2$, and for any function $\hat\theta$
$$E\hat\theta(T)=(1-p)^2\hat\theta(0)+2p(1-p)\hat\theta(1)+p^2\hat\theta(2).$$
Unbiased means $E\hat\theta=\theta$ for every $p$.

**(a)** $ET=EX_1+EX_2=2p$, so $E(2008-\frac12T)=2008-p=\theta$.

**(b)** $E\hat\theta=1\cdot P(T=0)=(1-p)^2=\theta$.

**(c)** $\hat\theta(0),\hat\theta(1),\hat\theta(2)=1,-2,4$, so
$$E\hat\theta=(1-p)^2-4p(1-p)+4p^2=\big((1-p)-2p\big)^2=(1-3p)^2=\theta.$$

**(d)** Let $\hat\theta=h(X_1,X_2)$ be any estimator (not only a function of $T$). Then
$$E\hat\theta=(1-p)^2h(0,0)+p(1-p)\{h(0,1)+h(1,0)\}+p^2h(1,1)=:\pi(p),$$
a polynomial in $p$ of degree at most 2. If $\hat\theta$ were unbiased, then $\pi(p)=(1-\frac12p)^{-1}$, that is
$$(2-p)\,\pi(p)=2\qquad\text{for all }p\in[0,1].$$
The two sides are polynomials that agree at infinitely many points, so they agree for all real $p$. At $p=2$ this reads $0=2$, a contradiction. So no unbiased estimator exists. $\blacksquare$

The same argument works if $p$ is only allowed to range over $(0,1)$ or any infinite set. It also covers a randomised estimator with finite mean: replace $h(x_1,x_2)$ by its conditional mean given $(x_1,x_2)$.

## Final results
- (a), (b), (c): $E\hat\theta=\theta$ for all $p$. 
- (d): $E\hat\theta$ is always a polynomial in $p$ of degree $\le2$, whereas $2/(2-p)$ is not a polynomial; no unbiased estimator exists.

Confidence: high. Statement: the closing remark says "we know $\theta>0$" in (c), but $\theta=(1-3p)^2=0$ at $p=1/3$, so this should be $\theta\ge0$. The original page prints $\theta>0$ too. It does not affect the question ($\hat\theta=-2$ is still impossible as a value of $\theta$).

## Check output
```
(a),(b),(c) unbiased: ok
(d) coefficient equations: [-c00/2 + c01/2 + c10/2 - c11/2, 2*c00 - 3*c01/2 - 3*c10/2 + c11, -5*c00/2 + c01 + c10, c00 - 1]  solutions: []
(c) theta at p=1/3: 0
ALL PASS
```
