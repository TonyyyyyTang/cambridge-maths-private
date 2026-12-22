Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-4/q12

Transcription against private/raw/sheets/IB/linear-algebra/2025-26/sheet-4.pdf page 2: ok.

## Solution

Use the standard inner product and norm on $\mathbb R^n$, and let $a_1,\dots,a_n$ be the columns of $A$. We first prove
\[ |\det A|\le\prod_{j=1}^n\|a_j\|.\tag{1} \]

If the columns are linearly dependent, $\det A=0$ and (1) holds. Otherwise they form a basis of $\mathbb R^n$, and Gram-Schmidt gives an orthonormal basis $e_1,\dots,e_n$ with $\langle e_1,\dots,e_j\rangle=\langle a_1,\dots,a_j\rangle$ for each $j$. Hence
\[ a_j=\sum_{i=1}^{j}r_{ij}e_i,\qquad r_{ij}=e_i\cdot a_j. \]
Let $Q$ be the matrix with columns $e_j$ and $R=(r_{ij})$, with $r_{ij}=0$ for $i>j$. Then $A=QR$. As $Q^TQ=I$, $(\det Q)^2=1$, so $|\det Q|=1$. As $R$ is upper triangular,
\[ |\det A|=|\det R|=\prod_{j=1}^n|r_{jj}|. \]
By Cauchy-Schwarz $|r_{jj}|=|e_j\cdot a_j|\le\|e_j\|\,\|a_j\|=\|a_j\|$. This proves (1).

Since $|a_{i,j}|\le k$,
\[ \|a_j\|^2=\sum_{i=1}^na_{i,j}^2\le nk^2,\qquad\text{so}\quad\|a_j\|\le k\sqrt n. \]
Substituting in (1),
\[ |\det A|\le(k\sqrt n)^n=k^nn^{n/2}.\qquad\square \]

Remark. The bound is attained for some $n$: for $k=1$, by $(1)$ when $n=1$ and by $\begin{pmatrix}1&1\\1&-1\end{pmatrix}$ when $n=2$. Equality holds iff all $|a_{i,j}|=k$ and the columns are mutually orthogonal.

## Final answers

Inequality proved, via $|\det A|\le\prod_j\|a_j\|$ and $\|a_j\|\le k\sqrt n$. There is no numerical answer to compare.

## Check output

PASS IB/linear-algebra/sheet-4/q12: exhaustive n<=3, random n<=7, QR steps, equality at n=1,2,4,8

Confidence: high.

Exposure: none.
