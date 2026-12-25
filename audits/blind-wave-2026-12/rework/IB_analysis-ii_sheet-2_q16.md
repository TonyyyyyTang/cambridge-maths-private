# IB/analysis-ii/sheet-2/q16 — blind solution

Call the property (P). $S$ is a metric space, so it is compact iff it is sequentially compact: every sequence in $S$ has a subsequence converging to a point of $S$. (If $V=\{0\}$, then $S=\emptyset$ is compact, (P) holds, and everything is trivial.)

## (a)
**(P) implies $S$ compact.** Let $(x_n)$ be a sequence in $S$. It is bounded, so by (P) some $x_{n_j}\to x\in V$. As $\big|\|x_{n_j}\|-\|x\|\big|\le\|x_{n_j}-x\|\to0$, $\|x\|=1$, so $x\in S$.

**$S$ compact implies (P).** Let $(x_n)$ be bounded in $V$. The real sequence $\|x_n\|$ is bounded, so by Bolzano–Weierstrass, passing to a subsequence, $\|x_n\|\to r\ge0$.
- If $r=0$, then $x_n\to0$.
- If $r>0$, discard finitely many terms so that $x_n\ne0$. Then $u_n=x_n/\|x_n\|\in S$, so a subsequence $u_{n_j}\to u\in S$. Now $x_{n_j}=\|x_{n_j}\|u_{n_j}\to ru$, since $\|x_{n_j}-ru\|\le\big|\|x_{n_j}\|-r\big|\,\|u_{n_j}\|+r\|u_{n_j}-u\|\to0$.

## (b)
Let $(x_n)$ be Cauchy. It is bounded: with $N$ such that $\|x_n-x_N\|\le1$ for $n\ge N$, $\|x_n\|\le\max(\|x_1\|,\ldots,\|x_{N}\|)+1$. By (P) some $x_{n_j}\to x$. Given $\epsilon>0$ take $M$ with $\|x_m-x_n\|<\epsilon/2$ for $m,n\ge M$, and $j$ with $n_j\ge M$ and $\|x_{n_j}-x\|<\epsilon/2$. Then $\|x_n-x\|<\epsilon$ for all $n\ge M$. So $x_n\to x$ and $V$ is complete.

## (c)
**Lemma.** Let $V_0$ be a finite-dimensional subspace of $V$ with $V_0\ne V$. There is $x\in V$ with $\|x+y\|>\|x\|/2$ for all $y\in V_0$.

*Proof.* $V_0$ is closed in $V$: all norms on a finite-dimensional space are equivalent, so $V_0$ is complete, and a complete subspace is closed (a sequence in $V_0$ converging in $V$ is Cauchy, so it converges in $V_0$, and limits are unique). Take $z\in V\setminus V_0$ and $d=\inf_{w\in V_0}\|z-w\|$. If $d=0$ there would be $w_n\in V_0$ with $w_n\to z$, and so $z\in V_0$; hence $d>0$. As $2d>d$, choose $w\in V_0$ with $\|z-w\|<2d$, and let $x=z-w$. For $y\in V_0$, $w-y\in V_0$, so
$$\|x+y\|=\|z-(w-y)\|\ge d>\tfrac12\|x\| .\qquad\blacksquare$$

Here $x\ne0$ (as $z\notin V_0$). Since $V_0$ is a subspace we may replace $x$ by $x/\|x\|$: for $y\in V_0$, $\left\|\frac x{\|x\|}+y\right\|=\frac1{\|x\|}\big\|x+\|x\|y\big\|>\frac12$.

**Theorem.** Suppose $V$ is infinite-dimensional. Pick $x_1$ with $\|x_1\|=1$. Given unit vectors $x_1,\ldots,x_n$, the subspace $V_n=\langle x_1,\ldots,x_n\rangle$ is finite-dimensional, so $V_n\ne V$, and the lemma gives a unit vector $x_{n+1}$ with $\|x_{n+1}+y\|>\frac12$ for all $y\in V_n$. If $m>n$, then $-x_n\in V_{m-1}$, so
$$\|x_m-x_n\|>\tfrac12 .$$
Thus $(x_n)$ is bounded, but no subsequence is Cauchy, so none converges. This contradicts (P). Hence $V$ is finite-dimensional. $\blacksquare$

## Remark on the statement
The original page agrees with the transcription. The hint says "for every finite-dimensional subspace $V_0$", but it is false for $V_0=V$: take $y=-x$, giving $0>\|x\|/2$. It needs $V_0\ne V$, which is automatic when $V$ is assumed infinite-dimensional, as in the proof by contradiction.

## Final results
(a), (b), (c) proved; (c) uses the hint for proper subspaces only.

## Check
None: a pure proof, with nothing to compute.

## Confidence
High.
