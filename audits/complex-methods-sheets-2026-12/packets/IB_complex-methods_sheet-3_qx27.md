# IB/complex-methods/sheet-3/qx27

## Source locator
```
archive: private/raw/sheets/IB/complex-methods/2004-05/sheet-3.pdf
pages: [3]
original_question: 10
url: https://web.archive.org/web/20070221082718id_/http://www.damtp.cam.ac.uk:80/user/examples/B7c.pdf
```

## Question figures you may open
- none

## Question (verbatim question.tex)
```latex
A continuous random variable $X$ has probability density function $f(x)$. Show that $\widetilde f(0)=1$, and that $\langle X^n\rangle=i^n\widetilde f^{(n)}(0)$, where $\langle\,\cdot\,\rangle$ denotes the expectation value.

The independent random variables $X_1$ and $X_2$ have density functions $f_1(x_1)$ and $f_2(x_2)$, respectively. Show that the variable $Z=X_1+X_2$ has density function $g(z)$, where
\[
g(z)=\int_{-\infty}^\infty\int_{-\infty}^\infty f_1(x_1)f_2(x_2)\delta(z-x_1-x_2)\mathrm dx_1\mathrm dx_2.
\]
Deduce that $\widetilde g(k)=\widetilde f_1(k)\widetilde f_2(k)$.

Show that, if $\{X_1,\ldots,X_N\}$ is a set of independent and identically distributed random variables, each with density function $f(x)$, having mean $\mu$ and variance $\sigma^2$, and $Z=\sum_{n=1}^NX_n$, then the probability density function for $Z$ is $h(z)$, where
\[
h(z)=\int_{-\infty}^\infty\frac{\mathrm dk}{2\pi}e^{ikz}\left[\widetilde f(k)\right]^N.
\]
By calculating the appropriate derivatives of $\widetilde f(k)$, show that $\langle Z\rangle=n\mu$ and $\operatorname{Var}Z=n\sigma^2$.
```
