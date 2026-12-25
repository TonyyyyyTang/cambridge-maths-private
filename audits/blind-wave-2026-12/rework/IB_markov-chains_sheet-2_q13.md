# IB/markov-chains/sheet-2/q13: blind solution

Here $\sum\alpha_i=1$ (exactly one book is chosen each day).

**Three books.** On the morning of day $n$ exactly $N=n-1$ books have been taken and replaced. Each chosen book goes to the left end, the others keeping their relative order. So the chosen books stand on the left in order of their most recent choice (latest first), followed by those never chosen in their initial order. If at least two different books have been chosen, the order is determined by the choices alone.

Look back in time from day $n$. If at least two different books have been chosen, the order is 1,2,3 iff the last choice was 1 and the most recent choice different from 1 was 2. That is: the last $k$ choices are 1 for some $k\geq1$, and the one before is 2. For $N\ge1$,
$$\sum_{k=1}^{N-1}\alpha_1^k\alpha_2=\frac{\alpha_1\alpha_2(1-\alpha_1^{N-1})}{1-\alpha_1}.$$
If only one book has been chosen, the order is 1,2,3 iff that book was 1 (probability $\alpha_1^N$) and 2 initially preceded 3. So, exactly,
$$p_n=\frac{\alpha_1\alpha_2}{1-\alpha_1}\big(1-\alpha_1^{\,n-2}\big)+\theta\,\alpha_1^{\,n-1}\qquad(n\ge2),$$
where $\theta\in[0,1]$ is the probability that 2 precedes 3 in the initial arrangement. Since $0<\alpha_1<1$, whatever the initial arrangement,
$$p_n\to\pi_{123}=\frac{\alpha_1\alpha_2}{1-\alpha_1}=\frac{\alpha_1\alpha_2}{\alpha_2+\alpha_3}.$$

(Alternatively: the chain on the 6 orders is irreducible, and aperiodic because choosing the leftmost book leaves the order unchanged, so it converges to its unique invariant law.)

**$n$ books** ($\alpha_i>0$, $\sum\alpha_i=1$). Once $i$ or $j$ has been chosen, $i$ precedes $j$ iff the most recent choice from $\{i,j\}$ was $i$, since choices of other books do not change the relative order of $i$ and $j$. In equilibrium the choices can be regarded as having gone on for ever, so such a choice has occurred with probability 1. Given that a choice lies in $\{i,j\}$ it is $i$ with probability $\alpha_i/(\alpha_i+\alpha_j)$, independently of when it took place. Explicitly, the most recent such choice was $m$ choices ago with outcome $i$ with probability $(1-\alpha_i-\alpha_j)^{m-1}\alpha_i$, and
$$P(i\text{ precedes }j)=\sum_{m\ge1}(1-\alpha_i-\alpha_j)^{m-1}\alpha_i=\frac{\alpha_i}{\alpha_i+\alpha_j}.$$
(From a fixed start, after $N$ choices the probability differs from this by at most $(1-\alpha_i-\alpha_j)^N\to0$, so it is the value under the limiting, invariant, distribution.)

Similarly the order is $1,2,\dots,n$ iff, looking back, the distinct books first appear in the order $1,2,\dots,n$. Given that $1,\dots,r-1$ have appeared first, the next new book is $r$ with probability $\alpha_r/(\alpha_r+\dots+\alpha_n)$, independently of the past stages. Hence
$$\pi_{12\ldots n}=\prod_{r=1}^{n}\frac{\alpha_r}{\alpha_r+\alpha_{r+1}+\dots+\alpha_n}
=\alpha_1\cdot\frac{\alpha_2}{1-\alpha_1}\cdot\frac{\alpha_3}{1-\alpha_1-\alpha_2}\cdots\frac{\alpha_{n-1}}{1-\alpha_1-\dots-\alpha_{n-2}},$$
the factor $r=n$ being 1. For $n=3$ this is $\pi_{123}$ above.

## Final results
- $\pi_{123}=\alpha_1\alpha_2/(1-\alpha_1)$, for any initial arrangement.
- $P(i\text{ precedes }j)=\alpha_i/(\alpha_i+\alpha_j)$: the most recent choice among $\{i,j\}$ decides.
- $\pi_{12\ldots n}=\prod_{r=1}^n\alpha_r/(\alpha_r+\dots+\alpha_n)$.

## Check output
Exact rational evolution of the 6-state chain from each initial order agrees with the formula for $p_n$ for 24 days; the product formula is exactly invariant and gives the exact precedence probabilities for $n=3,4,5$.

## Remarks
$\sum\alpha_i=1$ is implicit in the statement, as is $\alpha_i>0$ for the $n$-book part.
Confidence: high.
