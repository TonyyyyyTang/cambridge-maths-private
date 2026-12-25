# IB/methods/sheet-4/q08

## Source locator
archive: private/raw/sheets/IB/methods/2018-19/sheet-4.pdf
pages: [1]
original_question: 4

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
\emph{Cauchy problem in the half-plane for the Laplacian.} Consider Laplace’s equation in the half-plane with prescribed boundary conditions at $y=0$, i.e.
\[
\nabla^2\psi=0;\; -\infty<x<\infty,\; y\ge 0,
\]
where $\psi(x,0)=f(x)$ a known function, such that $\psi$ tends to zero as $y\to\infty$.
\begin{enumerate}
\item[i)] Find the Green’s function for this problem.
\item[ii)] Hence show that the solution is given by (another!) Poisson’s integral formula:
\[
\psi(x,y)=\frac{y}{\pi}\int_{-\infty}^{\infty}\frac{f(\xi)}{(x-\xi)^2+y^2}d\xi.
\]
\item[iii)] Derive the same result by taking Fourier transforms with respect to $x$ (assuming all transforms exist).
\item[iv)] Find (in closed form) and sketch the solution for various $y>0$ when $f(x)=\psi_0$, $|x|<a$, and $f(x)=0$ otherwise. Sketch the solution along $x=\pm a$.
\item[v)] Calculate the solution when $f(x)=\psi_0$ for all $x$.
\end{enumerate}
```
