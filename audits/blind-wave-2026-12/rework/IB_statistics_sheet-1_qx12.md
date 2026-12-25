# IB/statistics/sheet-1/qx12: blind solution

The packet does not state Question 4. From page 1 of the archived sheet, in summary: $n\ge2$, $X_1,\dots,X_n$ iid $\mathrm{Unif}(\theta,2\theta)$, $\theta>0$; $\tilde\theta=2X_1/3$ is unbiased; $\hat\theta$ is its Rao-Blackwellisation given a minimal sufficient statistic.

**Reading of the condition.** $U$ is an unbiased estimator of 0: $E_\theta U=0$ for *all* $\theta$. The condition (C) is: for every such $U$ and every $\theta$ with $E_\theta U^2<\infty$, $E_\theta(\hat\theta U)=0$. (The expectation exists by Cauchy-Schwarz. As $E_\theta U=0$, $E_\theta(\hat\theta U)=\operatorname{Cov}_\theta(\hat\theta,U)$.) If one instead requires $E_\theta U^2<\infty$ for all $\theta$ simultaneously, the same proof works with the competitors $\tilde\theta$ restricted to those of finite variance for all $\theta$.

## Necessity
Let $\hat\theta$ be UMVU, $U$ an unbiased estimator of 0, and $\theta$ with $E_\theta U^2<\infty$. For each $t\in\mathbb R$, $\hat\theta+tU$ is an unbiased estimator (at every parameter value), so
$$0\le\operatorname{Var}_\theta(\hat\theta+tU)-\operatorname{Var}_\theta(\hat\theta)=2t\,E_\theta(\hat\theta U)+t^2E_\theta(U^2)\qquad\text{for all }t.$$
If $E_\theta U^2=0$ then $U=0$ a.s. under $P_\theta$ and $E_\theta(\hat\theta U)=0$. Otherwise take $t=-E_\theta(\hat\theta U)/E_\theta(U^2)$: the right side is $-E_\theta(\hat\theta U)^2/E_\theta(U^2)$, which must be $\ge0$, so $E_\theta(\hat\theta U)=0$.

## Sufficiency
Assume (C). Let $\tilde\theta$ be unbiased and fix $\theta$. If $\operatorname{Var}_\theta\tilde\theta=\infty$ there is nothing to prove. Otherwise $U=\tilde\theta-\hat\theta$ has mean 0 at every parameter value and $E_\theta U^2\le2E_\theta\tilde\theta^2+2E_\theta\hat\theta^2<\infty$, so $\operatorname{Cov}_\theta(\hat\theta,U)=0$ and
$$\operatorname{Var}_\theta\tilde\theta=\operatorname{Var}_\theta(\hat\theta+U)=\operatorname{Var}_\theta\hat\theta+\operatorname{Var}_\theta U\ge\operatorname{Var}_\theta\hat\theta .\qquad\square$$

The proof nowhere uses $\Theta=\mathbb R$, so it applies to $\Theta=(0,\infty)$ in Question 4.

## The estimator of Question 4
The likelihood is $\theta^{-n}\mathbf 1\{M/2\le\theta\le m\}$ with $m=\min X_i$, $M=\max X_i$, so $(m,M)$ is minimal sufficient. Given $(m,M)$, $X_1$ equals $m$ w.p. $\frac1n$, $M$ w.p. $\frac1n$, and otherwise is uniform on $(m,M)$, so $E(X_1\mid m,M)=\frac{m+M}2$ and
$$\hat\theta=\tfrac23\cdot\tfrac{m+M}{2}=\frac{m+M}3 .$$

Write $m=\theta(1+a)$, $M=\theta(1+b)$, with $a,b$ the minimum and maximum of $n$ independent $\mathrm{Unif}(0,1)$ variables:
$$Ea=\tfrac1{n+1},\quad Eb=\tfrac n{n+1},\quad\operatorname{Var}a=\operatorname{Var}b=\tfrac{n}{(n+1)^2(n+2)},\quad\operatorname{Cov}(a,b)=\tfrac1{(n+1)^2(n+2)} .$$
So $E_\theta m=\frac{n+2}{n+1}\theta$, $E_\theta M=\frac{2n+1}{n+1}\theta$, and the bounded statistic (for each $\theta$)
$$U=(2n+1)m-(n+2)M$$
satisfies $E_\theta U=0$ for all $\theta>0$. Then
$$E_\theta(\hat\theta U)=\operatorname{Cov}_\theta(\hat\theta,U)=\frac{\theta^2}{3}\cdot\frac{n(2n+1)-n(n+2)+(2n+1)-(n+2)}{(n+1)^2(n+2)}=\frac{(n-1)\,\theta^2}{3(n+1)(n+2)}>0\quad(n\ge2).$$
By the criterion, **$\hat\theta$ is not UMVU.**

**An explicit better estimator.** $\operatorname{Var}_\theta U=\frac{(5n+4)(n-1)}{(n+1)(n+2)}\theta^2$, so the best $t$ in $\hat\theta-tU$ is $t=\frac1{3(5n+4)}$, the same for all $\theta$, giving
$$\theta^*=\frac{(n+1)(m+2M)}{5n+4},\qquad E_\theta\theta^*=\theta,\qquad
\operatorname{Var}_\theta\theta^*=\frac{\theta^2}{(n+2)(5n+4)}<\operatorname{Var}_\theta\hat\theta=\frac{2\theta^2}{9(n+1)(n+2)}$$
(the inequality is $9n+9<10n+8$, i.e. $n>1$). So Rao-Blackwellising by a minimal sufficient statistic need not give a UMVU estimator (here $(m,M)$ is not complete, as $U$ shows).

## Final results
- Criterion proved both ways.
- $\hat\theta=(m+M)/3$ is **not** UMVU for any $n\ge2$: $U=(2n+1)m-(n+2)M$ has mean 0 and $E_\theta(\hat\theta U)=\frac{(n-1)\theta^2}{3(n+1)(n+2)}\neq0$; $\frac{(n+1)(m+2M)}{5n+4}$ is unbiased with smaller variance for every $\theta$.

## Check output
```
n=2  E(hat U)=1/36  Var hat=1/54  Var improved=1/56  Var(2X1/3)=1/27
n=3  E(hat U)=1/30  Var hat=1/90  Var improved=1/95  Var(2X1/3)=1/27
n=5  E(hat U)=2/63  Var hat=1/189  Var improved=1/203  Var(2X1/3)=1/27
E(X1|min~3.3,max~5.5)=4.375 vs 4.4
```
(Exact integrals at $\theta=1$.) Confidence: high.
