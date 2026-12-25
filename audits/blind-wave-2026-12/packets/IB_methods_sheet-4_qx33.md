# IB/methods/sheet-4/qx33

## Source locator
archive: private/raw/sheets/IB/methods/2022-23/sheet-4.pdf
pages: [2]
original_question: 12

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
\emph{Laplacian in cylindrical polar coordinates.} Consider the problem $\nabla^2u=0$, $r\ne 0$, $u\to 0$ as $r\to\infty$. Show that a solution of this equation which is independent of polar angle is $u_1=1/r=1/(R^2+z^2)^{1/2}$ where $R$ is the radial component in cylindrical polar coordinates. By considering the Laplacian in cylindrical polar coordinates
\[
\nabla^2=\frac{\partial^2}{\partial R^2}+\frac{1}{R}\frac{\partial}{\partial R}+\frac{1}{R^2}\frac{\partial^2}{\partial\theta^2}+\frac{\partial^2}{\partial z^2},
\]
and separating variables, show that, for an arbitrary function $f(\lambda)$,
\[
u_2=\int_0^{\infty}f(\lambda)e^{-\lambda|z|}J_0(\lambda R)d\lambda,
\]
is harmonic for $z>0$ and $z<0$. Now let $f(\lambda)=1$. Assuming that $\int_0^{\infty}J_0(z)\,dz=1$, show that $u_2=1/R$ on the $z=0$ plane. Explain why it is plausible that $u_2=1/r$ everywhere (you need not prove this) and deduce, if so, that
\[
\int_0^{\infty}e^{-\lambda|z|}J_0(\lambda R)d\lambda=\frac{1}{\sqrt{R^2+z^2}}.
\]
This is effectively a derivation of the \textbf{Laplace transform} of $J_0(\lambda R)$.
```
