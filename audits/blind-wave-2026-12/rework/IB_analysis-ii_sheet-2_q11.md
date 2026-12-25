# IB/analysis-ii/sheet-2/q11 (2014-15 sheet 2, Q7) — blind rework

Original page inspected: the packet matches it, including "$0\le p<\infty$".

## (a)
**Vector space.** $\ell^1$ is a subset of the real vector space $\mathbb R^{\mathbb N}$ of all sequences, so it is enough to check it is a subspace. $0\in\ell^1$. If $x,y\in\ell^1$, $c\in\mathbb R$, then for every $N$
$$\sum_{n\le N}|x_n+y_n|\le\sum_{n\le N}|x_n|+\sum_{n\le N}|y_n|\le\|x\|_1+\|y\|_1,\qquad \sum_{n\le N}|cx_n|=|c|\sum_{n\le N}|x_n|.$$
Series of nonnegative terms with bounded partial sums converge, so $x+y,\ cx\in\ell^1$.

**Norm.** Letting $N\to\infty$ above gives $\|x+y\|_1\le\|x\|_1+\|y\|_1$ and $\|cx\|_1=|c|\|x\|_1$. Clearly $\|x\|_1\ge0$, and $\|x\|_1=0$ forces $|x_n|\le\|x\|_1=0$ for all $n$, i.e. $x=0$.

**Completeness.** This is the case $p=1$ of the argument in (b); in full: let $(x^{(k)})_k$ be Cauchy in $\ell^1$. For each $n$, $|x^{(k)}_n-x^{(l)}_n|\le\|x^{(k)}-x^{(l)}\|_1$, so $(x_n^{(k)})_k$ is Cauchy in $\mathbb R$ and converges, to $x_n$ say. Let $x=(x_n)$. Given $\varepsilon>0$ choose $K$ with $\|x^{(k)}-x^{(l)}\|_1<\varepsilon$ for $k,l\ge K$. For each $N$ and $k,l\ge K$, $\sum_{n\le N}|x_n^{(k)}-x_n^{(l)}|<\varepsilon$. Let $l\to\infty$ in this finite sum: $\sum_{n\le N}|x_n^{(k)}-x_n|\le\varepsilon$ for all $N$. Hence $x^{(k)}-x\in\ell^1$ with $\|x^{(k)}-x\|_1\le\varepsilon$ for all $k\ge K$. So $x=x^{(K)}-(x^{(K)}-x)\in\ell^1$, and $x^{(k)}\to x$ in $\ell^1$.

## (b) $1\le p<\infty$
**Vector space.** $0\in\ell^p$ and $\sum|cx_n|^p=|c|^p\sum|x_n|^p$, so $\ell^p$ is closed under scalar multiplication and $\|cx\|_p=|c|\|x\|_p$. For $x,y\in\ell^p$,
$$|x_n+y_n|^p\le(2\max(|x_n|,|y_n|))^p\le2^p(|x_n|^p+|y_n|^p),$$
so $x+y\in\ell^p$ by comparison. Thus $\ell^p$ is a subspace of $\mathbb R^{\mathbb N}$.

**Positivity.** $\|x\|_p\ge0$, and $\|x\|_p=0$ gives $|x_n|^p\le\|x\|_p^p=0$ for all $n$, so $x=0$.

**Triangle inequality (Minkowski).** The function $\varphi(t)=t^p$ is increasing and convex on $[0,\infty)$ for $p\ge1$ ($\varphi$ is continuous there and $\varphi''=p(p-1)t^{p-2}\ge0$ on $(0,\infty)$). If $x=0$ or $y=0$ there is nothing to prove. Otherwise put $a=\|x\|_p>0$, $b=\|y\|_p>0$, $\lambda=\frac a{a+b}\in(0,1)$. For each $n$
$$\left(\frac{|x_n+y_n|}{a+b}\right)^p\le\left(\lambda\frac{|x_n|}a+(1-\lambda)\frac{|y_n|}b\right)^p\le\lambda\frac{|x_n|^p}{a^p}+(1-\lambda)\frac{|y_n|^p}{b^p}.$$
Summing over $n$, the right side gives $\lambda+(1-\lambda)=1$. So $\|x+y\|_p^p\le(a+b)^p$, i.e. $\|x+y\|_p\le\|x\|_p+\|y\|_p$.

**Completeness.** Let $(x^{(k)})$ be Cauchy in $\ell^p$. Since $|x_n^{(k)}-x_n^{(l)}|\le\|x^{(k)}-x^{(l)}\|_p$, each coordinate sequence is Cauchy in $\mathbb R$; let $x_n=\lim_kx_n^{(k)}$. Given $\varepsilon>0$ take $K$ with $\|x^{(k)}-x^{(l)}\|_p<\varepsilon$ for $k,l\ge K$. For every $N$, $\sum_{n\le N}|x_n^{(k)}-x_n^{(l)}|^p<\varepsilon^p$; letting $l\to\infty$ (finite sum, $t\mapsto|t|^p$ continuous), $\sum_{n\le N}|x_n^{(k)}-x_n|^p\le\varepsilon^p$. Letting $N\to\infty$, $x^{(k)}-x\in\ell^p$ and $\|x^{(k)}-x\|_p\le\varepsilon$ for $k\ge K$. As $\ell^p$ is a vector space, $x=x^{(K)}-(x^{(K)}-x)\in\ell^p$, and $x^{(k)}\to x$. So $(\ell^p,\|\cdot\|_p)$ is complete. $\square$

**Remark ($p<1$).** For $0<p<1$, $\|\cdot\|_p$ is not a norm: with $e_1,e_2$ the first two unit sequences, $\|e_1+e_2\|_p=2^{1/p}>2=\|e_1\|_p+\|e_2\|_p$.

## Final results
- $\ell^p$ is a vector space and $\|\cdot\|_p$ a complete norm on it for every real $1\le p<\infty$ (including $p=1$).

## Statement
As printed, the definition is given for $0\le p<\infty$, but at $p=0$ the formula $(\cdot)^{1/p}$ is meaningless; $0<p<\infty$ must be meant. Harmless, since only $1\le p<\infty$ is asked about.

## Check output
```
ex-2 q11: max ||x+y||/(||x||+||y||) over 1e5 trials, p>=1: 1.0000000000000004 ; p=1/2 counterexample 4 > 2
```

## Confidence
High.
