# IB/markov-chains/sheet-1/qx09 — blind solution

**Setting.** Winners are chosen independently and uniformly. If $j$ wins, $n_j\to n_j+N-1$ and $n_i\to n_i-1$ for $i\ne j$. The total $S=\sum n_i$ is conserved. Let $T$ be the first time some fortune is $0$. Fortunes fall by at most 1 per step, so before and at $T$ all fortunes are $\ge0$, and at $T$ at least one is exactly $0$ (several may be).

**$E T<\infty$.** From any state with all $n_i\ge1$, if player 1 wins the next $S$ games then player 2 is bankrupt within that time. So $P(T>t+S\mid T>t)\le 1-N^{-S}$, hence $P(T>rS)\le(1-N^{-S})^r$ and $ET<\infty$.

**Verification principle.** Let $f$ be a function on the (finite) state space with $E[f(X_{t+1})\mid X_t=n]=f(n)-1$ whenever all $n_i\ge1$. Then $f(X_{t\wedge T})+t\wedge T$ is a martingale, so $f(n)=E f(X_{t\wedge T})+E(t\wedge T)$. Let $t\to\infty$: $f$ is bounded on the finite state space, $T<\infty$ a.s., and monotone convergence applies to the second term. So
$$E_nT=f(n)-E_nf(X_T).\qquad(*)$$
If also $f=0$ whenever some $n_i=0$, then $k=f$. (Equivalently: $k$ is the unique solution of the first-step equations $k=1+\text{average of }k$, with $k=0$ at ruin.)

**$N=2$.** $f=n_1n_2$ vanishes at ruin and
$$\tfrac12[(n_1+1)(n_2-1)+(n_1-1)(n_2+1)]=n_1n_2-1.$$
So $k=n_1n_2$.

**$N=3$.** Expand
$(n_1+2)(n_2-1)(n_3-1)=n_1n_2n_3-n_1n_2-n_1n_3+2n_2n_3+n_1-2n_2-2n_3+2.$
Adding the three cyclic versions, each pair product has coefficient $-1-1+2=0$ and each $n_i$ has coefficient $1-2-2=-3$, so the average over winners is
$$n_1n_2n_3-(n_1+n_2+n_3)+2=n_1n_2n_3-(S-2).$$
$S\ge3$, so $S-2>0$, and $S$ is constant in time. Hence $f=n_1n_2n_3/(S-2)$ drops by 1 on average and vanishes at ruin, so
$$k=\frac{n_1n_2n_3}{n_1+n_2+n_3-2}.$$

**$N>3$.** $k$ is still finite and is the unique solution of the finite linear system
$$k(n)=1+\frac1N\sum_jk(n+Ne_j-\mathbf 1),\qquad k=0\text{ if some }n_i=0,$$
but the pattern does not continue.

*No formula (product)/(function of $S$).* If at least two players have £1, at least one of them loses at the first step, so $k=1$. For $N\ge4$ the states $(1,\dots,1,3)$ and $(1,\dots,1,2,2)$ have the same $S=N+2$ and both have $k=1$, but their products are $3$ and $4$. So $k\neq n_1\cdots n_N/g(S)$ for every $g$.

*Why the method fails, and what survives.* For any $N\ge3$ the same calculation gives mean one-step changes
- $n_in_j$: $\frac1N[-2(N-1)+(N-2)]=-1$ (linear terms cancel: $-1+(N-1)-(N-2)=0$);
- $n_in_jn_l$: $-(n_i+n_j+n_l-2)$ [put $m=n-1$: the mean new product is $m_im_jm_l+m_im_j+m_jm_l+m_lm_i$].

Summing over triples, $e_3=\sum_{i<j<l}n_in_jn_l$ falls on average by the constant
$D=\binom{N-1}2S-2\binom N3=\binom{N-1}{2}\left(S-\tfrac{2N}{3}\right)>0$. From (*)
$$k(n)=n_in_j-E[X_i(T)X_j(T)]\ (i\ne j),\qquad k(n)=\frac{e_3(n)-E\,e_3(X_T)}{D}.$$
For $N=3$, $e_3$ is the product, which is zero at ruin. For $N>3$ it need not be zero when only one player is ruined, and the correction depends on the distribution of the final state. We get the bounds
$$k(n)\le\min_{i<j}n_in_j,\qquad k(n)\le\frac{e_3(n)}{D}\quad(N=4:\ D=3S-8).$$
I know of no simple closed formula for $N>3$; individual values come from the linear system. E.g. for $N=4$: $k(1,2,2,2)=1+\frac14k(4,1,1,1)=\frac54$, $k(2,2,2,2)=1+k(5,1,1,1)=2$, $k(4,4,4,4)=\frac{128}{29}$.

## Final results
- $N=2$: $k=n_1n_2$. $N=3$: $k=n_1n_2n_3/(n_1+n_2+n_3-2)$ (both proved, including finiteness and uniqueness).
- $N>3$: the pattern fails; no formula of the form product$/g(S)$ exists. $k$ is found from the finite linear system; bounds above hold.

## Check output
```
N=2 formula exact for S<=15
N=3 formula exact for S<=16
N=4,5: bounds and k=1 for two players on one pound verified
(1, 1, 1, 3) 1
(1, 1, 2, 2) 1
(1, 2, 2, 2) 5/4
(2, 2, 2, 2) 2
(2, 2, 2, 3) 2
(3, 3, 3, 3) 3
(4, 4, 4, 4) 128/29
simulation (3,3,3,3): 3.0 exact 3.0
drifts -1 (pairs), -(sum-2) (triples) OK
ALL PASS
```

## Confidence
High. No stored answer was seen.
