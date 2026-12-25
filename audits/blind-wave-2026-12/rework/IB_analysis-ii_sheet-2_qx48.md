# IB/analysis-ii/sheet-2/qx48: blind solution

**Continuity.** Each $t\mapsto2^{-n}f(3^{m}t)$ is continuous and bounded by $2^{-n}$ in absolute value, and $\sum2^{-n}<\infty$. By the Weierstrass M-test both series converge uniformly on $\mathbb R$, so $x$ and $y$ are continuous, hence so is $\Phi=(x,y)$.

**$\Phi(I)\subset I^2$.** Since $0\le f\le1$, $0\le x(t),y(t)\le\sum_{n\ge1}2^{-n}=1$.

**Onto.** Let $(\xi,\eta)\in I^2$. Every number in $[0,1]$ has a binary expansion, so
$$\xi=\sum_{n\ge1}2^{-n}a_n,\qquad\eta=\sum_{n\ge1}2^{-n}b_n,\qquad a_n,b_n\in\{0,1\}$$
(for $1$ take all digits $1$). Interleave: $c_{2n-1}=a_n$, $c_{2n}=b_n$, and put
$$t=\sum_{k=1}^\infty\frac{2c_k}{3^{k+1}},\qquad 0\le t\le\sum_{k\ge1}\frac2{3^{k+1}}=\frac13 ,$$
so $t\in I$.

*Claim:* $f(3^mt)=c_m$ for all $m\ge1$. Write
$$3^mt=\underbrace{\sum_{k=1}^{m-1}2c_k3^{m-k-1}}_{E}+\frac{2c_m}3+\underbrace{\sum_{k=m+1}^\infty 2c_k3^{m-k-1}}_{r}.$$
In $E$ every exponent $m-k-1$ is $\ge0$, so $E$ is an even integer. Also $0\le r\le\sum_{j\ge1}2\cdot3^{-j-1}=\frac13$. As $f$ has period $2$, $f(3^mt)=f\bigl(\tfrac{2c_m}3+r\bigr)$. If $c_m=0$ the argument is in $[0,\frac13]$ and $f=0$; if $c_m=1$ it is in $[\frac23,1]$ and $f=1$. This proves the claim.

Therefore $x(t)=\sum2^{-n}f(3^{2n-1}t)=\sum2^{-n}c_{2n-1}=\sum 2^{-n}a_n=\xi$, and $y(t)=\sum2^{-n}c_{2n}=\eta$. So $\Phi(t)=(\xi,\eta)$, and $\Phi(I)=I^2$. $\qquad\blacksquare$

**Link with the hint.** The hint's route uses the same $t$ only for dyadic points $(a/2^n,b/2^n)$ (finite expansions, or all ones for the value 1). These are dense in $I^2$; $\Phi(I)$ is the continuous image of a compact set, so compact and closed, and hence equals $I^2$. The argument above treats all points at once, so it needs no compactness.

## Final results
- $\Phi$ is continuous on $\mathbb R$ (M-test) and $\Phi(I)=I^2$.
- Explicit preimage of $(0.a_1a_2\ldots,\,0.b_1b_2\ldots)_2$: $t=\sum_k2c_k3^{-k-1}$ with $c=(a_1,b_1,a_2,b_2,\dots)$; in fact $\Phi([0,\frac13])=I^2$ already.

## Check output (`IB_analysis-ii_sheet-2_qx48_check.py`)
```
digit recovery f(3^m t)=c_m exact; corners t=1/3,1/4,1/12,0 OK
```

## Confidence
High.
