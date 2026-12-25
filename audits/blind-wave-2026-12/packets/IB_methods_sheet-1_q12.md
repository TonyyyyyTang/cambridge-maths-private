# IB/methods/sheet-1/q12

## Source locator
archive: private/raw/sheets/IB/methods/2025-26/sheet-1.pdf
pages: [2]
original_question: 12

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
Set $V=\{y\in C^2[a,b]:y(a)=y(b)=0\}$ (i.e. Dirichlet boundary conditions) and let $L=\frac1w\left[-\frac{\mathrm d}{\mathrm dx}\left(p\frac{\mathrm d}{\mathrm dx}\right)+q\right]$ be a Sturm-Liouville operator with $p,q,w$ smooth and $p,w>0$ on $[a,b]$. Consider the \emph{Rayleigh quotient}
\[
R[y]=\frac{\int_a^b[p(y')^2+qy^2]\,\mathrm dx}{\int_a^bwy^2\,\mathrm dx},\qquad y\in V.
\]
\begin{enumerate}
\item[(a)] By considering $\langle Ly,y\rangle_w$, show that if $y\in V$ satisfies $Ly=\lambda y$ then $\lambda=R[y]$.
\item[(b)] Let $\lambda_1=\inf_{y\in V\setminus\{0\}}R[y]$ and suppose that there exists a $y_1\in V$ such that $R[y_1]=\lambda_1$. If we set
\[
F(\epsilon)=R[y_1+\epsilon\eta],
\]
where $\eta\in V$, explain why $F'(0)=0$. Hence show that $Ly_1=\lambda_1y_1$. Comment on this result in relation to finding the smallest eigenvalue of $L$. How might you try to find the second smallest?
\item[(c)] Take $[a,b]=[0,1]$ and $L=-\mathrm d^2/\mathrm dx^2$. Compute $R[y]$ where $y(x)=x(1-x)$ and deduce $\lambda_{\min}=\pi^2\le10$.
\end{enumerate}
You may assume that if $\int_a^b f\eta\,\mathrm dx=0$ for all $\eta\in V$ then $f=0$.
```
