Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx24

Transcription: compared with sheet-2.pdf page 1, question 4: ok.

## Solution

A subsequence of $(x_n)$ is $(x_{n_j})_{j\ge1}$ with $n_1<n_2<\cdots$ positive integers; by induction $n_j\ge j$ (as $n_1\ge1$ and $n_{j+1}\ge n_j+1$).

**(i)** Let $X$ be a topological space and $x_n\to x$: for every open $U\ni x$ there is $N$ with $x_n\in U$ for all $n\ge N$. Let $(x_{n_j})$ be a subsequence and $U\ni x$ open, with $N$ as above. For $j\ge N$ we have $n_j\ge j\ge N$, so $x_{n_j}\in U$. Hence $x_{n_j}\to x$, and the subsequence is convergent. (Limits need not be unique in $X$; the argument shows that every limit of the sequence is a limit of each subsequence.)

**(ii)** Let $(X,d)$ be a metric space, $(x_n)$ Cauchy, and $x_{n_j}\to x\in X$. Let $\varepsilon>0$. Choose $N$ with $d(x_m,x_n)<\varepsilon/2$ for all $m,n\ge N$, and $J$ with $d(x_{n_j},x)<\varepsilon/2$ for all $j\ge J$. Fix $j=\max(J,N)$; then $n_j\ge j\ge N$. For every $n\ge N$,
$$d(x_n,x)\le d(x_n,x_{n_j})+d(x_{n_j},x)<\tfrac\varepsilon2+\tfrac\varepsilon2=\varepsilon.$$
So $x_n\to x$. ∎

## Final answers
(i) Every subsequence converges to the same limit(s) as the sequence. (ii) The whole Cauchy sequence converges to the limit of the convergent subsequence. Both proved; no numerical answer.

## Check output
Nothing here is computable; the script is a finite sanity test only and does not replace the proofs.
```
PASS: limits inherited by subsequences in all 29 topologies on 3 points; exact epsilon/2 argument verified on a sample; Cauchy hypothesis needed
```

Confidence: high. Exposure: none.
