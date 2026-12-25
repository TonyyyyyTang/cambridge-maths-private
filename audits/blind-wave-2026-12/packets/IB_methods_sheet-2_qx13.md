# IB/methods/sheet-2/qx13

## Source locator
archive: private/raw/sheets/IB/methods/2022-23/sheet-2.pdf
pages: [2]
original_question: 10

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
\emph{Diffusion in a disc \& Bessel functions$^*$.} Consider the unit disc, with initial temperature distribution $\psi_0(r,\theta)$. Require the boundary of the disc to be held at (wlog) zero temperature $\psi(1,\theta,t)=0$ for all $t>0$. By assuming that the temperature satisfies the diffusion equation in the disc (with unit diffusion coefficient) show that the solution is
\[
\psi=\sum_{n=-\infty}^\infty\sum_{k=1}^\infty c_{nk}J_n(j_{nk}r)\exp[in\theta-j_{nk}^2t],
\]
where $j_{nk}$ is the $k^{\mathrm{th}}$ smallest (positive) zero of the $n^{\mathrm{th}}$ order Bessel function of the first kind, (i.e. $J_n(j_{nk})=0$) and present an appropriate expression for $c_{nk}$. You may assume that (generalising Q8 from Sheet 1 to arbitrary positive integers $n$):
\[
\int_0^1 J_n(j_{nk}r)J_n(j_{nl}r)rdr=\frac{\delta_{kl}[J'_n(j_{nk})]^2}{2}=\frac{\delta_{kl}J_{n+1}^2(j_{nk})}{2}.
\]
Hence deduce the admissible forms for the initial conditions $\psi_0(r,\theta)$ so that the ratio $\Psi(r,\theta,t)=\psi(r,\theta,t)/\psi_0(r,\theta)$ is a function of time alone. Suppose now that $\psi_0=\Psi_0$ for all $r<1$. Show that the only non-zero coefficients have $n=0$, and are equal to
\[
c_{0k}=\frac{2\Psi_0}{j_{0k}J_1(j_{0k})}.
\]
What is the spatial structure of the temperature distribution as $t\to\infty$?

[\emph{The recursion relations $[z^{-\nu}J_\nu(z)]'=-z^{-\nu}J_{\nu+1}(z)$ and $[z^{\nu+1}J_{\nu+1}(z)]'=z^{\nu+1}J_\nu(z)$ may be useful.}]
```
