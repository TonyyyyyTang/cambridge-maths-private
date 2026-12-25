# IB/methods/sheet-2/qx15

## Source locator
archive: private/raw/sheets/IB/methods/2016-17/sheet-2.pdf
pages: [1, 2]
original_question: 5*

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
Suppose $\psi:\Omega\to\mathbb R$ obeys Laplace’s equation throughout a domain $\Omega\subset\mathbb R^n$, and that $\psi$ is continuous over $\partial\Omega$. Also let $B_r(x)$ be a ball of radius $r$, centred on $x$, that is entirely contained inside $\Omega$.
\begin{enumerate}
\item[(a)] By writing the integral
\[
\frac{1}{\operatorname{vol}(B_r)}\int_{B_r(x)}\nabla^2\psi\,d^nx
\]
as a boundary term, show that $\psi(x)$ equals its average value over the sphere $\partial B_r(x)$. (This is the \emph{mean value theorem} for Laplace’s equation.)
\item[(b)] Let $M=\max\{\psi(y)\mid y\in\partial\Omega\}$. By considering the integral
\[
\frac{1}{\operatorname{vol}(B_r)}\int_{B_r(x)}[\psi(x)-M]\,d^nx
\]
show that $\psi(x)\le M$ at all points inside $\Omega$, with equality iff $\psi$ is constant everywhere. [\emph{Hint:} look for a contradiction.] (This is the \emph{maximum principle} for Laplace’s equation.)
\item[(c)] Show also that $\psi(x)\ge m=\min\{\psi(y)\mid y\in\partial\Omega\}$ whenever $x$ is inside $\Omega$.
\end{enumerate}
```
