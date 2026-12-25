# IB/linear-algebra/sheet-4/q09

## Source locator
archive: private/raw/sheets/IB/linear-algebra/2025-26/sheet-4.pdf
pages: [1, 2]
original_question: 9

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
Let $P_n$ be the ($(n+1)$-dimensional) space of real polynomials of degree $\le n$. Define
\[
(f,g)=\int_{-1}^{+1} f(t)g(t)\,dt.
\]
Show that $(\,,\,)$ is an inner product on $P_n$ and that the endomorphism $\alpha:P_n\to P_n$ defined by
\[
\alpha(f)(t)=(1-t^2)f''(t)-2tf'(t)
\]
is self-adjoint. If $f$ is an eigenvector of $\alpha$ of degree $k$, what is the corresponding eigenvalue? Why must $\alpha$ have precisely one monic eigenvector of degree $k$ for each $0\le k\le n$?

Let $s_k\in P_n$ be defined by $s_k(t)=\frac{d^k}{dt^k}(1-t^2)^k$. Prove the following.
\begin{enumerate}
\item[(i)] For $i\ne j$, $(s_i,s_j)=0$.
\item[(ii)] $s_0,\ldots,s_n$ forms a basis for $P_n$.
\item[(iii)] For all $1\le k\le n$, $s_k$ spans the orthogonal complement of $P_{k-1}$ in $P_k$.
\item[(iv)] $s_k$ is an eigenvector of $\alpha$.
\end{enumerate}
What is the relation between the $s_k$ and the result of applying Gram-Schmidt to the sequence $1$, $x$, $x^2$, $x^3$ and so on? Explain why that is the case.
```
