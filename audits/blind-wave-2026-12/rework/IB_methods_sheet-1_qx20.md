# IB_methods_sheet-1_qx20 (blind rework)

Inversion (for these unnormalised transforms), $x>0$:
$f(x)=\frac2\pi\int_0^\infty\tilde f_s(k)\sin kx\,dk$, $g(x)=\frac2\pi\int_0^\infty\tilde g_c(k)\cos kx\,dk$.
Hence for all real $y$: $\frac2\pi\int_0^\infty\tilde g_c\cos ky\,dk=g(|y|)$ and $\frac2\pi\int_0^\infty\tilde f_s\sin ky\,dk=\operatorname{sgn}(y)f(|y|)$. Interchanges of integration are covered by the convergence assumption.

## Key identity
For $u\ge0$, put $t=x-u$ in the first integral and $t=-(x+u)$ in the second:
$$\int_0^\infty g(|x-u|)e^{ikx}dx=\int_{-u}^\infty g(|t|)e^{ik(t+u)}dt,\qquad \int_0^\infty g(x+u)e^{-ikx}dx=\int_{-\infty}^{-u}g(|t|)e^{ik(t+u)}dt .$$
Take the imaginary part of the sum, then the real part. Using evenness of $g(|t|)$, $\int_{-\infty}^\infty g(|t|)e^{ik(t+u)}dt=2\tilde g_c(k)e^{iku}$, so
$$\int_0^\infty[g(|x-u|)-g(x+u)]\sin kx\,dx=2\tilde g_c(k)\sin ku,\quad \int_0^\infty[g(|x-u|)+g(x+u)]\cos kx\,dx=2\tilde g_c(k)\cos ku.\ (*)$$

## (i)
With $h$ as given, swapping the order and using (*),
$\tilde h_s(k)=\frac12\int_0^\infty f(u)\,2\tilde g_c(k)\sin ku\,du=\tilde f_s(k)\tilde g_c(k)$.
Conversely, if $\tilde h_s=\tilde f_s\tilde g_c$, then
$$h(x)=\frac2\pi\int_0^\infty\tilde g_c\sin kx\int_0^\infty f(u)\sin ku\,du\,dk=\int_0^\infty f(u)\,\frac1\pi\int_0^\infty\tilde g_c[\cos k(x-u)-\cos k(x+u)]dk\,du=\frac12\int_0^\infty f(u)[g(|x-u|)-g(x+u)]du.$$

## (ii)
In the same way, by the second part of (*), $\tilde j_c=\frac12\int_0^\infty m(u)2\tilde g_c\cos ku\,du=\tilde m_c\tilde g_c$. Conversely, $2\cos kx\cos ku=\cos k(x-u)+\cos k(x+u)$ in the inversion integral gives the stated $j$.

## (iii)
Expand $\tilde g_c$ rather than $\tilde f_s$, with $2\sin kx\cos ku=\sin k(x+u)+\sin k(x-u)$:
$$h(x)=\int_0^\infty g(u)\frac1\pi\int_0^\infty\tilde f_s(k)[\sin k(x+u)+\sin k(x-u)]dk\,du$$
$$\boxed{h(x)=\frac12\int_0^\infty g(u)\,[\,f(x+u)+\operatorname{sgn}(x-u)f(|x-u|)\,]\,du}$$
that is, $h(x)=\frac12\int_0^\infty g(u)f(x+u)du+\frac12\int_0^xg(u)f(x-u)du-\frac12\int_x^\infty g(u)f(u-x)du$.
(Direct check: substituting $v=|x-u|$ or $v=x+u$ in (i) gives the same expression.)

## (iv)
Inverse sine transforms are odd in $x$ and inverse cosine transforms are even. So functions that are sine transformed must be odd and those that are cosine transformed must be even:
**$f$, $h$ odd; $g$, $j$, $m$ even.**
Then $g(|x-u|)=g(x-u)$ and $\operatorname{sgn}(x-u)f(|x-u|)=f(x-u)$, and the theorems hold for all real $x$:
- (i) $h(x)=\frac12\int_0^\infty f(u)[g(x-u)-g(x+u)]du=\frac12\int_{-\infty}^\infty f(u)g(x-u)du$, which is odd;
- (ii) $j(x)=\frac12\int_0^\infty m(u)[g(x-u)+g(x+u)]du=\frac12\int_{-\infty}^\infty m(u)g(x-u)du$, which is even;
- (iii) $h(x)=\frac12\int_0^\infty g(u)[f(x+u)+f(x-u)]du=\frac12\int_{-\infty}^\infty g(u)f(x-u)du$.

So $h$ and $j$ automatically have the right parity once $f$ is odd and $g,m$ are even. (With the modulus signs kept and $x\ge0$, only values on $[0,\infty)$ enter, so no condition is needed there; parity is what makes the formulas valid on the whole line and the half-range transforms represent the functions for $x<0$.) These are the ordinary convolution theorem: for odd $f$ and even $g$ the full transforms are $\hat f=-2i\tilde f_s$, $\hat g=2\tilde g_c$, so $\widehat{f*g}=-4i\tilde f_s\tilde g_c=-2i(2\tilde h_s)$, i.e. $h=\frac12f*g$.

## Final results
- (i), (ii) verified in both directions.
- (iii) $h(x)=\frac12\int_0^\infty g(u)[f(x+u)+\operatorname{sgn}(x-u)f(|x-u|)]du$.
- (iv) $f,h$ odd; $g,j,m$ even.

Confidence: high.

## Check output (IB_methods_sheet-1_qx20_check.py)
```
0.4 sine err -8.0e-15 cosine err 1.2e-13
1.3 sine err -8.2e-15 cosine err 1.3e-13
3.0 sine err 1.2e-14 cosine err 1.4e-13
all passed
```
