Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-2/q02

Transcription compared with page 1 of the archived PDF: ok ("there is are bases" is a misprint in the original, reproduced faithfully).

## Solution

**Convention.** Write $B=(b_1,\dots,b_n)$, bases being ordered. Take $[\mathrm{id}_V]^X_Y$ to be the matrix of $\mathrm{id}_V$ with basis $X$ on the domain and $Y$ on the codomain: its $j$-th column is the coordinate vector of $x_j$ in the basis $Y$, i.e. $x_j=\sum_i([\mathrm{id}_V]^X_Y)_{ij}\,y_i$. The packet does not fix the convention; the opposite one is treated at the end.

**Lemma.** If $Q\in\mathrm{GL}_n(\mathbb F)$ and $x_j=\sum_iQ_{ij}b_i$ for $1\le j\le n$, then $x_1,\dots,x_n$ is a basis of $V$.
*Proof.* If $\sum_j\lambda_jx_j=0$, then $\sum_i\bigl(\sum_jQ_{ij}\lambda_j\bigr)b_i=0$, so $Q\lambda=0$ as $B$ is independent, and $\lambda=Q^{-1}Q\lambda=0$. So $x_1,\dots,x_n$ are $n$ independent vectors in an $n$-dimensional space, hence a basis.

**The basis $C$.** Put $c_j=\sum_iP_{ij}b_i$. By the lemma with $Q=P$, $C=(c_1,\dots,c_n)$ is a basis, and by definition $[\mathrm{id}_V]^C_B=P$.

**The basis $D$.** Put $d_j=\sum_i(P^{-1})_{ij}b_i$. By the lemma with $Q=P^{-1}$, $D=(d_1,\dots,d_n)$ is a basis. Moreover
$$\sum_jP_{jk}d_j=\sum_i\Bigl(\sum_j(P^{-1})_{ij}P_{jk}\Bigr)b_i=\sum_i\delta_{ik}b_i=b_k,$$
so the $k$-th column of $[\mathrm{id}_V]^B_D$ is the $k$-th column of $P$, i.e. $[\mathrm{id}_V]^B_D=P$. $\blacksquare$

**Other convention.** If the lower index is the domain basis and the upper index the codomain basis, then $[\mathrm{id}_V]^C_B=P$ says $b_k=\sum_jP_{jk}c_j$, and $[\mathrm{id}_V]^B_D=P$ says $d_j=\sum_iP_{ij}b_i$. The same two bases work with their names exchanged, so the result holds in either convention.

Each basis is forced by the equation it satisfies, so $C$ and $D$ are unique.

## Final answers

- With $[\mathrm{id}]^X_Y$ = coordinates of the $x_j$ in $Y$: $c_j=\sum_iP_{ij}b_i$ and $d_j=\sum_i(P^{-1})_{ij}b_i$.
- In the opposite convention the two formulas are exchanged.

Confidence: high. Exposure: none.

## Check output

```
PASS IB/linear-algebra/sheet-2/q02: C=BP, D=BP^-1 give both change-of-basis matrices equal to P (swapped in the other convention)
```
