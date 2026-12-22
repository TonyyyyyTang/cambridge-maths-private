Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

## Solution

**(a)** The set $\{d(x,z):z\in A\}$ is non-empty and bounded below by $0$, so $\rho(x)$ is a well-defined real number. For $x,y\in X$ and $z\in A$, $\rho(x)\le d(x,z)\le d(x,y)+d(y,z)$. Taking the infimum over $z\in A$, $\rho(x)\le d(x,y)+\rho(y)$. Exchanging $x$ and $y$, $\rho(y)\le d(x,y)+\rho(x)$. Hence $|\rho(x)-\rho(y)|\le d(x,y)$.

**(b)** By the triangle inequality $d(x_n,y_n)\le d(x_n,x_m)+d(x_m,y_m)+d(y_m,y_n)$, and the same with $m,n$ exchanged. So
$$|d(x_n,y_n)-d(x_m,y_m)|\le d(x_n,x_m)+d(y_n,y_m).$$
Given $\varepsilon>0$ there is $N$ such that both terms on the right are $<\varepsilon/2$ for $m,n\ge N$. So $(d(x_n,y_n))$ is Cauchy in $\mathbb R$, hence convergent.

**(c)** Yes, always. Let $\phi:X\to X$ be the bijection exchanging $x$ and $y$ and fixing every other point. Put $d_1(s,t)=d(\phi(s),\phi(t))$.

This is a metric: symmetry, non-negativity and the triangle inequality are inherited from $d$, and $d_1(s,t)=0$ iff $\phi(s)=\phi(t)$ iff $s=t$, as $\phi$ is injective.

Since $x_k\ne x$, either $x_k\ne y$, so $\phi(x_k)=x_k$ and $d_1(x_k,y)=d(x_k,x)$; or $x_k=y$ and $d_1(x_k,y)=0$. In both cases $d_1(x_k,y)\le d(x_k,x)\to0$. So $x_k\to y$ with respect to $d_1$.

(The condition $x_k\ne x$ is used: if $x_k=x$ for infinitely many $k$, then $d_1(x_k,y)=d_1(x,y)>0$ for those $k$ under any metric $d_1$.)

**(d)** Here $n\ge1$. Let $P_n$ be the vector space of real polynomials of degree $\le n$ (complex ones are treated identically), of dimension $n+1$. Define
$$\|p\|=\sup_{[0,1]}|p|,\qquad \|p\|'=\sup_{[0,1/n]}|p|.$$
Both are finite, since $p$ is continuous on closed bounded intervals. Both are homogeneous and satisfy the triangle inequality. If either vanishes, $p$ is zero at infinitely many points, so $p=0$. So both are norms on $P_n$.

All norms on a finite dimensional space are equivalent, so there is $C$, depending only on $n$, with $\|p\|\le C\|p\|'$ for all $p\in P_n$. Given $p$, the continuous function $|p|$ attains its supremum on the closed bounded interval $[0,1/n]$ at some $x_0$, so $|p(x_0)|=\|p\|'$. For every $x\in[0,1]$,
$$|p(x)|\le\|p\|\le C\|p\|'=C|p(x_0)|.\qquad\square$$

(Remark, not needed: numerically, for $n=1,\dots,7$ the best constant is $T_n(2n-1)$, with $T_n$ the Chebyshev polynomial, attained by $p(x)=T_n(2nx-1)$.)

## Final answers

- (a) $|\rho(x)-\rho(y)|\le d(x,y)$, proved. (b) $(d(x_n,y_n))$ is Cauchy in $\mathbb R$, so convergent.
- (c) Yes: $d_1(s,t)=d(\phi(s),\phi(t))$ with $\phi$ the transposition of $x$ and $y$.
- (d) Equivalence of the sup norms over $[0,1]$ and $[0,1/n]$ on the $(n+1)$-dimensional space $P_n$, with $x_0$ a maximum point of $|p|$ on $[0,1/n]$.

## Check

`IB_analysis-ii_sheet-2_q01_check.py` output:

```
PASS (a),(b) inequalities; (c) swap metric; (d) sharp C=T_n(2n-1) for n=1..7
```

Transcription against the printed page: ok.

Confidence: high.

Exposure: none.
