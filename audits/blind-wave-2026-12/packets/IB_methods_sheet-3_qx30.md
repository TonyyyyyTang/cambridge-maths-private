# IB/methods/sheet-3/qx30

## Source locator
archive: private/raw/sheets/IB/methods/2015-16/all-sheets.pdf
pages: [6]
original_question: 10

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
\emph{Fast Fourier transform for DFT.} Consider $DFT_N$ the discrete Fourier transform mod $N$ with $N=2^m$ being a power of 2.
\begin{enumerate}
\item[(a)] For $\underline a=(a_0,\ldots,a_{N-1})$ show that direct computation of $DFT_N(\underline a)$ by matrix multiplication requires $2N^2-N$ basic multiplication and addition operations between the matrix elements of $DFT_N$ and the components of $\underline a$.
\item[(b)] Show that $DFT_N(\underline a)$ can be expressed in terms of two applications of $DFT_{N/2}$. (Hint: consider separately the even and odd numbered components of $\underline a$). Using this decomposition show that $DFT_N$ may be computed with $T(N)$ basic additions and multiplications where $T(N)$ has leading term $N\log_2 N$ i.e. exponentially faster as a function of $m$ than the direct method of (a). Find the exact formula for $T(N)$.
\end{enumerate}
```
