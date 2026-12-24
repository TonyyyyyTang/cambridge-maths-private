# IB/numerical-analysis/sheet-3/qx08

## Source locator
```
archive: private/raw/sheets/IB/numerical-analysis/2023-24/sheet-3.pdf
pages: [2]
original_question: 8
url: https://www.damtp.cam.ac.uk/user/examples/B13c.pdf
```

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
Let $A$ be an $n\times n$ matrix, and for $i=1,2,\ldots,n$ let $k(i)$ be the number of zero elements in the $i$-th row of $A$ that come before all nonzero elements in this row and before the diagonal element $a_{ii}$. Show that the QR factorization of $A$ can be calculated by using at most $\frac12n(n-1)-\sum k(i)$ Givens rotations. Hence show that, if $A$ is an upper triangular matrix except that there are nonzero elements in its first column, i.e. $a_{ij}=0$ when $2\leq j<i\leq n$, then its QR factorization can be calculated by using only $2n-3$ Givens rotations. [\emph{Hint}: Your should find the order of the first $(n-2)$ rotations that brings your matrix to the form considered above.]
```
