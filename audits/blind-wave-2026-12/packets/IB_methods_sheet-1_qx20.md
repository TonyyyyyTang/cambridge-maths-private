# IB/methods/sheet-1/qx20

## Source locator
archive: private/raw/sheets/IB/methods/2006-07/sheet-1.pdf
pages: [2]
original_question: 7

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
\emph{Convolution theorems for Fourier sine transforms and Fourier cosine transforms.} Verify the following convolution theorems. In general, the functions $f(x)$, $g(x)$ $h(x)$, $j(x)$ and $m(x)$ are defined for $x\ge0$. You may assume that all required integrals are convergent. As in the lectures, subscript “c” denotes a Fourier cosine transform, and subscript “s” denotes a Fourier sine transform, defined as
\[
\tilde f_s(k)=\int_0^\infty f(x)\sin kx\,dx;\quad \tilde g_c(k)=\int_0^\infty g(x)\cos kx\,dx.
\]
\begin{enumerate}
\item[(i)] Convolution theorem for sine transforms:
\[
\tilde h_s(k)=\tilde f_s(k)\tilde g_c(k)\leftrightarrow h(x)=\frac12\int_0^\infty f(u)[g(|x-u|)-g(x+u)]du.
\]
\item[(ii)] Convolution theorem for cosine transforms:
\[
\tilde j_c(k)=\tilde m_c(k)\tilde g_c(k)\leftrightarrow j(x)=\frac12\int_0^\infty m(u)[g(|x-u|)+g(x+u)]du.
\]
\item[(iii)] Derive an alternative sine transform convolution theorem for $h(x)$.
\item[(iv)] Suppose the various functions are defined for all $x$. What parity conditions are required to ensure these convolution theorems remain valid?
\end{enumerate}
```
