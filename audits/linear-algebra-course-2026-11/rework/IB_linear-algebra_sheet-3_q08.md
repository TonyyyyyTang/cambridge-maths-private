Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-3/q08

Transcription against sheet-3.pdf p. 1, question 8: ok.

## Solution
Let
\[A=\begin{pmatrix}0&1&0&0\\0&0&0&0\\0&0&0&1\\0&0&0&0\end{pmatrix}=J_2(0)\oplus J_2(0),\qquad
B=\begin{pmatrix}0&1&0&0\\0&0&0&0\\0&0&0&0\\0&0&0&0\end{pmatrix}=J_2(0)\oplus J_1(0)\oplus J_1(0).\]
Both are upper triangular with zero diagonal, so $\chi_A(t)=\chi_B(t)=t^4$. Both are non-zero with $A^2=B^2=0$. The minimal polynomial divides $t^2$ and is not $t$, so $m_A(t)=m_B(t)=t^2$.

Both are already in Jordan normal form, with block sizes $2,2$ and $2,1,1$. They are not similar, as $\operatorname{rank}A=2$ and $\operatorname{rank}B=1$. So their Jordan normal forms differ (not merely in the order of blocks) although the characteristic and minimal polynomials agree. Hence the two polynomials do not determine the Jordan normal form for $4\times4$ matrices. $\square$

(Adding $\lambda I$ gives an example with any eigenvalue $\lambda$: $\chi=(t-\lambda)^4$, $m=(t-\lambda)^2$.)

**Why $3\times3$ works (the recalled fact).** For each eigenvalue, the exponent in $\chi$ is the sum of its block sizes and the exponent in $m$ is the largest block size. If the sum is at most 3, these determine the sizes: $1$; $2$ or $1+1$; $3$, $2+1$ or $1+1+1$ have different largest parts. For sum 4 the partitions $2+2$ and $2+1+1$ share the largest part 2, and this is the only collision. So every $4\times4$ example is of the form above, up to similarity and the choice of $\lambda$.

## Final answers
$J_2(\lambda)\oplus J_2(\lambda)$ and $J_2(\lambda)\oplus J_1(\lambda)\oplus J_1(\lambda)$ (e.g. $\lambda=0$): same $\chi=(t-\lambda)^4$, same $m=(t-\lambda)^2$, not similar since $\operatorname{rank}(\,\cdot-\lambda I)=2$ and $1$.

## Check output
```
PASS: chi = t^4, m = t^2 for both, ranks 2 and 1; no collision in size <= 3
```

## Confidence
High.

## Exposure
none
