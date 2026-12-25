# IB_markov-chains_sheet-2_qx07 (blind rework)

## The example
All rows need $n_i$ to be a multiple of 3.

| round | $m$ at start | $n$ after topping up | after passing ($nP$) |
|---|---|---|---|
| 1 | (3,3,3) | (3,3,3) | (3,2,4) |
| 2 | (3,2,4) | (3,3,6) | (5,2,5) |
| 3 | (5,2,5) | (6,3,6) | (6,3,6) |

The next round hands out nothing and reproduces (6,3,6), so the algorithm has terminated after 3 rounds, with (6,3,6).

## Meaning
At termination $n=nP$ with no top-up. So the final vector is an invariant measure of the chain, and normalised it is the unique invariant distribution: $\pi=\frac1{15}(6,3,6)=(\frac25,\frac15,\frac25)$. Equivalently the mean return times are $1/\pi_i=\frac52,5,\frac52$, and these are the long-run proportions of time in the states (also the limits of $p^{(n)}_{ij}$, as the chain is aperiodic).

## What "terminates" can mean
A single round with no hand-out is not termination (round 1 above has none). Two readings:
(A) from some round on the teacher never hands out another gumdrop; (B) the numbers held become constant.
(A) holds for every irreducible $P$. (B) holds for every irreducible **aperiodic** $P$, but **can fail if $P$ is periodic**: for $P=\begin{pmatrix}0&1\\1&0\end{pmatrix}$ and start $(1,2)$ the children swap for ever, $(1,2)\to(2,1)\to(1,2)\to\cdots$. (Equal starts do not help: $P=\begin{pmatrix}0&\frac12&\frac12\\1&0&0\\1&0&0\end{pmatrix}$ from $(2,2,2)$ gives $(4,1,1),(2,2,2),\dots$.) The example has $p_{11}>0$, so is aperiodic.

## Proof
Let $m^{(k)}$ be the numbers at the start of round $k$, $n^{(k)}$ those after topping up; $m^{(k+1)}=n^{(k)}P$. All are non-negative integer vectors.

**Upper bound.** $P$ is irreducible and finite, so it has a unique invariant distribution $\pi$, with every $\pi_i>0$. It is the unique solution of a linear system with rational coefficients, so $\pi$ is rational. Hence for a suitable positive integer $N$, $\lambda=N\pi$ is an integer vector such that $p_{ij}\lambda_i\in\mathbb Z$ for all $i,j$ and $\lambda_i\ge m^{(1)}_i$ for all $i$.

Claim: $m^{(k)}\le\lambda$ for all $k$. True for $k=1$. If $m^{(k)}\le\lambda$, then $\lambda_i$ is a number not below $m^{(k)}_i$ with all $p_{ij}\lambda_i$ integers; $n^{(k)}_i$ is the least such number, so $n^{(k)}_i\le\lambda_i$. As $P\ge0$, $m^{(k+1)}=n^{(k)}P\le\lambda P=\lambda$.

**Hand-outs stop.** Rows of $P$ sum to 1, so passing conserves the total, and the teacher only adds. The total is therefore a non-decreasing integer sequence bounded by $\sum\lambda_i=N$, so it is constant from some round $K$ on. So nothing is handed out in round $K$ or later (each top-up is $\ge0$ and they sum to 0). This is (A).

**The numbers settle.** For $k\ge K$, $m^{(k+1)}=m^{(k)}P$, so $m^{(K+r)}=m^{(K)}P^r$. Let $M$ be the final total. If $P$ is aperiodic, $P^r\to\mathbf 1\pi$, so $m^{(K+r)}\to M\pi$. A convergent sequence of integer vectors is eventually constant, so $m^{(k)}=M\pi$ for all large $k$: the algorithm stops, after finitely many rounds, at a multiple of $\pi$. This is (B). $\square$

For period $d$: $P^{rd}$ converges, so by the same argument $m^{(k+d)}=m^{(k)}$ eventually; no more gumdrops are handed out, the configuration cycles with period dividing $d$, and its average over $d$ rounds is $M\pi$ (that average is invariant with total $M$). If the configuration is constant, it is again $M\pi$.

## Final results
- $(3,3,3)\to(3,2,4)\to(5,2,5)\to(6,3,6)$, then fixed.
- $\pi=(\frac25,\frac15,\frac25)$: final numbers are proportional to the invariant distribution.
- Hand-outs always stop after finitely many rounds; the numbers become constant ($=M\pi$) if $P$ is aperiodic. For periodic $P$ the literal "numbers stop changing" can fail.

Original page 3 checked: it agrees with the packet and contains no aperiodicity hypothesis.

Confidence: high.

## Check output (IB_markov-chains_sheet-2_qx07_check.py)
```
round 1 have [3, 3, 3] topped up [3, 3, 3] after passing [3, 2, 4]
round 2 have [3, 2, 4] topped up [3, 3, 6] after passing [5, 2, 5]
round 3 have [5, 2, 5] topped up [6, 3, 6] after passing [6, 3, 6]
round 4 have [6, 3, 6] topped up [6, 3, 6] after passing [6, 3, 6]
round 5 have [6, 3, 6] topped up [6, 3, 6] after passing [6, 3, 6]
200 random aperiodic chains end at a multiple of pi; most rounds 411
periodic chain, equal starts: [[2, 2, 2], [4, 1, 1], [2, 2, 2], [4, 1, 1], [2, 2, 2], [4, 1, 1]]
```
