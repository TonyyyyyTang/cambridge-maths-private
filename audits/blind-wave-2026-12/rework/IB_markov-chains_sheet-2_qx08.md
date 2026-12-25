# IB/markov-chains/sheet-2/qx08 — blind solution

**Setting** (Question 9 is not in the packet; this is the standard model its name implies). At each step book $i$ is requested with probability $\alpha_i$, independently of the past, $\alpha_i>0$, $\alpha_1+\alpha_2+\alpha_3=1$. State $ijk$ is the order from the left.

## Reversibility and invariant distribution
From $ijk$ the transposition chain moves

- to itself with probability $\alpha_i$ (front book),
- to $jik$ with probability $\alpha_j$,
- to $ikj$ with probability $\alpha_k$.

Let $w_{ijk}=\alpha_i^2\alpha_j$. Detailed balance for the two types of move (the reverse of $ijk\to jik$ requests $i$; the reverse of $ijk\to ikj$ requests $j$):
$$w_{ijk}\alpha_j=\alpha_i^2\alpha_j^2=w_{jik}\alpha_i,\qquad w_{ijk}\alpha_k=\alpha_i^2\alpha_j\alpha_k=w_{ikj}\alpha_j .$$
All other pairs of distinct states have zero probability in both directions. So $\pi=w/\sum w$ is in detailed balance, hence invariant, and the chain is reversible. Adjacent transpositions generate all orders and have positive probability, so the chain is irreducible and $\pi$ is its unique invariant distribution. $\square$

## The cost identity
In equilibrium let $N_i$ be the position of book $i$. $\sum\pi_{ijk}(\alpha_i+2\alpha_j+3\alpha_k)=\sum_i\alpha_iE N_i$ and $N_i=1+\sum_{j\ne i}\mathbf 1[j\text{ precedes }i]$, so
$$C=1+\sum_{i\ne j}\alpha_iP(j\prec i)=1+\sum_{\{i,j\}}\big[\alpha_jP(i\prec j)+\alpha_iP(j\prec i)\big].\tag{1}$$

## Move-to-front
Once both have been requested, $i$ precedes $j$ iff the most recent request among $\{i,j\}$ was for $i$. In the long run (the chain is irreducible and aperiodic, so probabilities converge to equilibrium) this has probability $P(i\prec j)=\alpha_i/(\alpha_i+\alpha_j)$. Each bracket in (1) equals $2\alpha_i\alpha_j/(\alpha_i+\alpha_j)$ and
$$C_{MTF}=1+\sum_{\{i,j\}}\frac{2\alpha_i\alpha_j}{\alpha_i+\alpha_j}.$$

## Transposition rule
Let $k$ be the third book. The orders with $i\prec j$ are $ijk,ikj,kij$:
$$P(i\prec j)\propto\alpha_i^2\alpha_j+\alpha_i^2\alpha_k+\alpha_k^2\alpha_i=\alpha_i(\alpha_i\alpha_j+\alpha_i\alpha_k+\alpha_k^2),$$
and with the same constant $P(j\prec i)\propto\alpha_j(\alpha_i\alpha_j+\alpha_j\alpha_k+\alpha_k^2)$. Hence
$$\frac{P(i\prec j)}{P(j\prec i)}=\frac{\alpha_i}{\alpha_j}\cdot\frac{\alpha_i\alpha_j+\alpha_i\alpha_k+\alpha_k^2}{\alpha_i\alpha_j+\alpha_j\alpha_k+\alpha_k^2}>\frac{\alpha_i}{\alpha_j}\quad\text{if }\alpha_i>\alpha_j .$$

Suppose $\alpha_i>\alpha_j$. As the two probabilities add to 1, $P(i\prec j)>\alpha_i/(\alpha_i+\alpha_j)$, so
$$\alpha_jP(i\prec j)+\alpha_iP(j\prec i)=\alpha_i-(\alpha_i-\alpha_j)P(i\prec j)<\alpha_i-\frac{(\alpha_i-\alpha_j)\alpha_i}{\alpha_i+\alpha_j}=\frac{2\alpha_i\alpha_j}{\alpha_i+\alpha_j}.$$
The left side is symmetric in $i,j$, so the same holds if $\alpha_j>\alpha_i$. If $\alpha_i=\alpha_j$ both sides equal $\alpha_i$. This proves the hinted inequality, strict exactly when $\alpha_i\neq\alpha_j$.

Summing over the three pairs in (1): $C_{T}\le C_{MTF}$, **strictly unless $\alpha_1=\alpha_2=\alpha_3$**. $\square$

**The exceptional case.** If $\alpha_1=\alpha_2=\alpha_3=\frac13$, every order costs $\frac13(1+2+3)=2$, so both rules cost exactly 2. The printed claim "for all $\alpha_1,\alpha_2,\alpha_3$ ... smaller" must therefore be read as "no larger, and strictly smaller unless all three are equal". I checked the page image (p. 3, Q16): the wording is as transcribed.

## Final results
- Detailed balance holds with $\pi_{ijk}\propto\alpha_i^2\alpha_j$; the chain is reversible and this is the unique invariant law.
- $C_{MTF}=1+\sum_{i<j}2\alpha_i\alpha_j/(\alpha_i+\alpha_j)$.
- $C_T<C_{MTF}$ unless $\alpha_1=\alpha_2=\alpha_3$, when both equal 2.
- Example $\alpha=(1,2,3)/6$: $C_T=265/144$, $C_{MTF}=337/180$.

Statement: strictness fails when all $\alpha$ are equal; $\alpha_i>0$ is assumed (from Question 9); "$i\ne j\ne k$" means all distinct.

## Confidence
High.

## Check output (`IB_markov-chains_sheet-2_qx08_check.py`)
```
(1, 1, 1) transposition 2 move-to-front 2
(1, 1, 5) transposition 338/217 move-to-front 34/21
(5, 5, 1) transposition 586/341 move-to-front 58/33
(1, 2, 3) transposition 265/144 move-to-front 337/180
(1, 1, 100) transposition 118967/114478 move-to-front 3601/3434
PASS 30 exact cases; equality only for equal alphas
```
