Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx90

Transcription: compared with question 18 on page 3 of the archived PDF; ok.

## Solution

Sequences are real; $\operatorname{sgn}t\in\{-1,0,1\}$ with $t\operatorname{sgn}t=|t|$. (For complex sequences use $\bar t/|t|$ in place of $\operatorname{sgn}t$, and real parts in (iii).)

**(i)** Take $y_i=\operatorname{sgn}x_i$. Then $|y_i|\le1$, so $(y_i)\in\ell^\infty$, and by hypothesis $\sum_ix_iy_i=\sum_i|x_i|$ converges. So $(x_i)\in\ell^1$.

**(ii)** Suppose $(y_i)$ is unbounded. Then for every $K$ and $I$ there is $i>I$ with $|y_i|\ge K$ (otherwise $|y_i|\le\max(K,|y_1|,\dots,|y_I|)$ for all $i$). So we can choose $i_1<i_2<\cdots$ with $|y_{i_k}|\ge2^k$. Put $x_{i_k}=2^{-k}\operatorname{sgn}y_{i_k}$ and $x_i=0$ for other $i$. Then $\sum|x_i|=\sum_k2^{-k}=1$, so $(x_i)\in\ell^1$, but $x_{i_k}y_{i_k}=2^{-k}|y_{i_k}|\ge1$ for all $k$. The terms of $\sum x_iy_i$ do not tend to $0$, so the series diverges, a contradiction. Hence $(y_i)\in\ell^\infty$.

**(iii) Yes.** Suppose $\|\mathbf x^{(n)}\|_1\not\to0$. Then there are $\varepsilon>0$ and an infinite set $S$ of $n$ with $\|\mathbf x^{(n)}\|_1\ge\varepsilon$.

Taking $y$ to be the $i$th unit sequence, which is in $\ell^\infty$, gives $x^{(n)}_i\to0$ as $n\to\infty$ for each fixed $i$. Hence for each fixed $N$, $\sum_{i\le N}|x_i^{(n)}|\to0$ as $n\to\infty$.

Set $N_0=0$. Given $N_{k-1}$ (and $n_{k-1}$ if $k\geq 2$), choose $n_k\in S$, larger than $n_{k-1}$, with $\sum_{i\le N_{k-1}}|x_i^{(n_k)}|<\varepsilon/5$. Then, since $\mathbf x^{(n_k)}\in\ell^1$, choose $N_k>N_{k-1}$ with $\sum_{i>N_k}|x_i^{(n_k)}|<\varepsilon/5$. The blocks $B_k=\{N_{k-1}+1,\dots,N_k\}$ partition $\{1,2,\dots\}$. Define
$$y_i=\operatorname{sgn}x_i^{(n_k)}\quad\text{for }i\in B_k .$$
Then $|y_i|\le1$, so $(y_i)\in\ell^\infty$. For every $k$,
$$\sum_{i\in B_k}x_i^{(n_k)}y_i=\sum_{i\in B_k}|x_i^{(n_k)}|\ge\|\mathbf x^{(n_k)}\|_1-\tfrac{2\varepsilon}5\ge\tfrac{3\varepsilon}5,\qquad \Big|\sum_{i\notin B_k}x_i^{(n_k)}y_i\Big|\le\sum_{i\notin B_k}|x_i^{(n_k)}|<\tfrac{2\varepsilon}5 .$$
So $\sum_ix_i^{(n_k)}y_i>\varepsilon/5$ for all $k$, with $n_k\to\infty$. This contradicts $\sum_ix_i^{(n)}y_i\to0$. Hence $\mathbf x^{(n)}\to\mathbf0$ in $\ell^1$.

**(iv) No.** Let $\mathbf y^{(n)}=\mathbf e_n$, with $1$ in place $n$ and $0$ elsewhere. For $(x_i)\in\ell^1$, $\sum_ix_iy_i^{(n)}=x_n\to0$, since the terms of a convergent series tend to $0$. But $\|\mathbf y^{(n)}\|_\infty=1$ for all $n$, so $\mathbf y^{(n)}\not\to\mathbf0$ in $\ell^\infty$. $\square$

## Final answers

(i), (ii) proved. (iii) Yes, always (Schur's property, by a gliding hump). (iv) No in general; counterexample $\mathbf y^{(n)}=\mathbf e_n$.

## Check output

```
PASS constructions (i),(ii),(iv) exact; gliding hump rows [1, 6, 26, 106, 426] all pair to > eps/5
```

The check runs the constructions on explicit examples; the proofs carry the general claims.

Confidence: high.

Exposure: none.
