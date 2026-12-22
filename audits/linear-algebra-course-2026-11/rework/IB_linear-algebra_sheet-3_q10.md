Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-3/q10

Transcription: ok (compared with sheet-3.pdf page 1).

## Solution

$V$ is over an arbitrary field $F$, $n\ge1$, and $\alpha^0=\mathrm{id}$.

**Cyclic basis.** Since $\alpha^{n-1}\ne0$, choose $y$ with $\alpha^{n-1}(y)\neq0$. Suppose $\sum_{i=0}^{n-1}c_i\alpha^i(y)=0$ with not all $c_i$ zero, and let $m$ be least with $c_m\ne0$. Apply $\alpha^{n-1-m}$: the terms with $i>m$ vanish because $\alpha^{n-1-m+i}=0$ (the exponent is at least $n$), leaving $c_m\alpha^{n-1}(y)=0$. So $c_m=0$, a contradiction. The $n$ vectors $y,\alpha(y),\dots,\alpha^{n-1}(y)$ are independent in a space of dimension $n$, so they form a basis.

**Matrices.** Write $u_j=\alpha^{j-1}(y)$, $1\le j\le n$. Then $\alpha(u_j)=u_{j+1}$ for $j<n$ and $\alpha(u_n)=0$. With the images of basis vectors as columns, $\alpha$ has matrix
$$N=\begin{pmatrix}0&&&\\1&0&&\\&\ddots&\ddots&\\&&1&0\end{pmatrix},\qquad N_{ij}=\delta_{i,j+1}.$$
Likewise $\alpha^k(u_j)=u_{j+k}$ if $j+k\le n$ and $0$ otherwise, so $\alpha^k$ has matrix $(N^k)_{ij}=\delta_{i,j+k}$: ones on the $k$th diagonal below the main one, zeros elsewhere. For $k\ge n$ it is the zero matrix.

**Commuting maps.** Let $\beta\alpha=\alpha\beta$. Expand $\beta(y)=\sum_{i=0}^{n-1}c_i\alpha^i(y)$ in the basis and set $p(t)=\sum_{i=0}^{n-1}c_it^i$, so $\beta(y)=p(\alpha)(y)$. Now $\beta$ commutes with every $\alpha^j$, and so does $p(\alpha)$, hence for $0\le j\le n-1$
$$\beta(\alpha^j(y))=\alpha^j(\beta(y))=\alpha^jp(\alpha)(y)=p(\alpha)(\alpha^j(y)).$$
The linear maps $\beta$ and $p(\alpha)$ agree on a basis, so $\beta=p(\alpha)$. $\square$

**Matrix of $\beta$.** It is $\sum_{i=0}^{n-1}c_iN^i$, i.e. lower triangular and constant along diagonals:
$$\begin{pmatrix}c_0&&&&\\c_1&c_0&&&\\c_2&c_1&c_0&&\\\vdots&\ddots&\ddots&\ddots&\\c_{n-1}&\cdots&c_2&c_1&c_0\end{pmatrix},\qquad [\beta]_{ij}=\begin{cases}c_{i-j}&i\ge j\\0&i<j.\end{cases}$$
The first column is the coordinate vector of $\beta(y)$. Conversely every matrix of this form is a polynomial in $N$, so it commutes with $N$; thus these are exactly the matrices that occur, for arbitrary $c_0,\dots,c_{n-1}\in F$.

Case $n=1$: $\alpha=0$, $N=(0)$, $\beta=c_0\,\mathrm{id}$, which is consistent.

## Final answers
- Any $y$ with $\alpha^{n-1}(y)\ne0$ works.
- $[\alpha]_{ij}=\delta_{i,j+1}$ (ones just below the diagonal); $[\alpha^k]_{ij}=\delta_{i,j+k}$, zero for $k\ge n$.
- $\beta=p(\alpha)$ with $p(t)=\sum c_it^i$, $\beta(y)=\sum c_i\alpha^i(y)$; matrix lower triangular with constant diagonals (Toeplitz), entries $c_{i-j}$ for $i\ge j$.

If the basis is ordered in reverse, or images are written as rows, these become the transposes (upper triangular).

## Check output
```
PASS: cyclic basis, matrices of alpha^k, commutant = lower triangular Toeplitz, n = 1..5
```
The script only samples cases in small dimensions; the proofs above carry the general statement.

## Confidence
High.

## Exposure
none
