# IB/markov-chains/sheet-2/qx04 (blind solution)

Let $f_m=P(Y_1=m)$, $S_0=0$, $S_k=Y_1+\cdots+Y_k$. Since $Y_i\ge1$, $S_k$ is strictly increasing with $S_k\ge k$, so the infimum is over a non-empty set and $X_n$ is finite, $X_n\geq0$, $X_0=0$. The mean $\mu\in[1,\infty]$ may be infinite; then $1/\mu=0$.

## Markov property
If $X_n=i\ge1$, the next renewal at or after $n$ is $n+i\ge n+1$, so $X_{n+1}=i-1$. If $X_n=0$, then $n=S_k$ for a unique $k$, the next renewal is $S_{k+1}$, and $X_{n+1}=Y_{k+1}-1$.

Let $K_n=\min\{k:S_k\ge n\}\le n$, so $X_n=S_{K_n}-n$. The event $\{K_n=k\}=\{S_{k-1}<n\le S_k\}$ depends only on $Y_1,\dots,Y_k$, and on it $X_0,\dots,X_n$ are functions of $Y_1,\dots,Y_k$. So for $B=\{X_0=i_0,\dots,X_{n-1}=i_{n-1},X_n=0\}$, the event $B\cap\{K_n=k\}$ is independent of $Y_{k+1}$ and
$$P(B,X_{n+1}=j)=\sum_kP(B,K_n=k,Y_{k+1}=j+1)=\sum_kP(B,K_n=k)f_{j+1}=P(B)f_{j+1}.$$
With the deterministic case $i\ge1$, $(X_n)$ is a Markov chain started from $0$ with
$$p_{i,i-1}=1\ (i\ge1),\qquad p_{0j}=f_{j+1}\ (j\ge0).$$

## The limit
Take as state space $I=\{j\ge0:P(Y_1>j)>0\}$, which is where the chain lives.
- *Irreducible*: for $j\in I$ there is $m>j$ with $f_m>0$, so $0\to m-1\to m-2\to\dots\to j$; and $j\to\dots\to0$.
- *Aperiodic*: $f_m>0$ implies $p_{00}^{(m)}\geq f_m>0$ (go $0\to m-1\to\dots\to0$), and the gcd of such $m$ is $1$.
- *Recurrent*: starting at $0$, the first return time to $0$ is $1+(Y_1-1)=Y_1<\infty$. Its mean is $m_0=\mathbb E Y_1=\mu$.

**Case $\mu<\infty$.** The chain is positive recurrent, irreducible and aperiodic, so by the convergence theorem $P(X_n=0)\to\pi_0=1/m_0=1/\mu$. Explicitly $\pi_j=P(Y_1>j)/\mu$: this sums to $1$, and $\pi_0p_{0j}+\pi_{j+1}=\frac1\mu\big(f_{j+1}+P(Y_1>j+1)\big)=\frac{P(Y_1>j)}\mu=\pi_j$.

**Case $\mu=\infty$.** The chain is null recurrent, and $p^{(n)}_{00}\to0=1/\mu$ by the standard theorem for null recurrent chains. A direct proof: let $u_n=P(X_n=0)$, $u_n=0$ for $n<0$, and $\lambda=\limsup u_n$.

1. $u_n=\sum_{m\ge1}f_mu_{n-m}$ for $n\ge1$ (condition on $Y_1$).
2. Splitting by the last renewal time $k\leq n$: $\sum_{k=0}^nu_kP(Y_1>n-k)=1$.
3. Let $u_{n_r}\to\lambda$ and $f_a>0$. Then $u_{n_r-a}\to\lambda$. If not, pass to a subsequence with $u_{n_r-a}\to\rho<\lambda$. Given $\varepsilon>0$ choose $M\ge a$ with $\sum_{m>M}f_m<\varepsilon$; for large $r$, $u_{n_r-m}<\lambda+\varepsilon$ for all $m\le M$, so $u_{n_r}\le f_au_{n_r-a}+(1-f_a)(\lambda+\varepsilon)+\varepsilon$. Letting $r\to\infty$, $\varepsilon\to0$: $\lambda\le f_a\rho+(1-f_a)\lambda<\lambda$, a contradiction.
4. Iterating, $u_{n_r-b}\to\lambda$ for every $b$ that is a sum of elements of $\{m:f_m>0\}$. As the gcd is $1$, every $b\ge b_0$ is such a sum. Put $n=n_r-b_0$ in 2 and keep only the last $J+1$ terms: $\sum_{i=0}^JP(Y_1>i)\,u_{n_r-b_0-i}\le1$. Let $r\to\infty$: $\lambda\sum_{i=0}^JP(Y_1>i)\le1$ for all $J$. Since $\sum_iP(Y_1>i)=\mu=\infty$, $\lambda=0$.

So in all cases $\displaystyle\lim_{n\to\infty}P(X_n=0)=\frac1\mu$.

## Conclusion
$X_n=0$ iff the least $m\ge n$ of the form $S_k$ is $n$ itself, i.e. iff $n=S_k$ for some $k\ge0$. Hence
$$P(n=Y_1+\dots+Y_k\text{ for some }k\ge0)=P(X_n=0)\to\frac1\mu.\qquad\square$$

## Final results
- $(X_n)$ is Markov with $p_{i,i-1}=1$ $(i\ge1)$, $p_{0j}=P(Y_1=j+1)$; irreducible on $\{j:P(Y_1>j)>0\}$, aperiodic, recurrent.
- Invariant distribution (if $\mu<\infty$) $\pi_j=P(Y_1>j)/\mu$.
- $\lim P(X_n=0)=1/\mu$, equal to $0$ if $\mu=\infty$; same limit for the renewal probability.

## Notes
The question does not say whether $\mu<\infty$; both cases are covered.

## Check output
```
path law equals chain law on 19 paths
u_3000=0.31578947 1/mu=0.31578947
u_3000=0.11111111 1/mu=0.11111111
u_3000=0.47619048 1/mu=0.47619048
mu=inf: u_n at 100,1000,8000: [0.03180255 0.01006494 0.00355877]
all checks passed
```
Confidence: high.
