# IB/analysis-ii/sheet-2/q15: blind rework

The first sum is read as $\sum_{n=1}^\infty\|x_n\|$; the printed lower limit "$j=1$" is a slip on the original sheet (confirmed on page 2).

## Complete $\Rightarrow$ absolutely convergent series converge
Let $V$ be complete and $\sum\|x_n\|<\infty$. Put $s_N=\sum_{n=1}^Nx_n$ and $\sigma_N=\sum_{n=1}^N\|x_n\|$. For $M<N$,
$$\|s_N-s_M\|=\Big\|\sum_{n=M+1}^Nx_n\Big\|\le\sum_{n=M+1}^N\|x_n\|=\sigma_N-\sigma_M .$$
$(\sigma_N)$ converges in $\mathbb R$, so is Cauchy; hence $(s_N)$ is Cauchy in $V$, and converges as $V$ is complete. That is, $\sum x_n$ converges.

## Absolutely convergent series converge $\Rightarrow$ complete
Let $(x_n)$ be Cauchy in $V$.

*Subsequence.* For each $j\ge1$ there is $N_j$ with $\|x_m-x_n\|<2^{-j}$ for all $m,n\ge N_j$. Set $n_1=N_1$ and $n_{j+1}=\max(N_{j+1},n_j+1)$. Then $n_1<n_2<\cdots$ and $n_j\ge N_j$, so, as $n_{j+1}>n_j\ge N_j$, $\|x_{n_{j+1}}-x_{n_j}\|<2^{-j}$.

*It converges.* Let $y_j=x_{n_{j+1}}-x_{n_j}$. Then $\sum_j\|y_j\|\le\sum_j2^{-j}=1$ (increasing partial sums bounded above), so by hypothesis $\sum_jy_j$ converges, to $y\in V$ say. Telescoping, $\sum_{j=1}^{J}y_j=x_{n_{J+1}}-x_{n_1}$, so $x_{n_{J+1}}\to x:=x_{n_1}+y$ as $J\to\infty$.

*The whole sequence converges.* Let $\varepsilon>0$. Choose $N$ with $\|x_m-x_n\|<\varepsilon/2$ for $m,n\ge N$, and then $j$ with $n_j\ge N$ and $\|x_{n_j}-x\|<\varepsilon/2$. For $n\ge N$,
$$\|x_n-x\|\le\|x_n-x_{n_j}\|+\|x_{n_j}-x\|<\varepsilon .$$
So $x_n\to x$. Every Cauchy sequence in $V$ converges, so $V$ is complete. $\square$

## Final results
Both implications proved; nothing numerical, so there is no check script.

Statement problem: index misprint $\sum_{j=1}^\infty\|x_n\|$ (should be $n=1$), present on the original sheet.

Confidence: high.
