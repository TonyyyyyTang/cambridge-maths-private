# IB_methods_sheet-1_qx17 (blind rework)

Take $f$ smooth near $1$ (only $C^1$ near $s=1$ is needed). The factors $\delta'(x^2+y^2-1)$, $\delta(x^2-y^2)$ are supported on the circle and on the lines $y=\pm x$, which meet transversally at the four points $(\pm1/\sqrt2,\pm1/\sqrt2)$. Near them $u=x^2+y^2$, $v=x^2-y^2$ are good coordinates, so the product is well defined; the origin plays no role because $\delta'(u-1)=0$ near $u=0$.

**Solution.** The integrand is even in $x$ and in $y$, so the integral is four times that over $x,y>0$. That quadrant maps bijectively to $\{u>0,\ |v|<u\}$ with
$$\left|\frac{\partial(u,v)}{\partial(x,y)}\right|=\left|\det\begin{pmatrix}2x&2y\\2x&-2y\end{pmatrix}\right|=8xy=4\sqrt{u^2-v^2},$$
because $4x^2y^2=u^2-v^2$. Hence
$$I=4\int_0^\infty\!\!\int_{-u}^{u} f(u)\,\delta'(u-1)\,\delta(v)\,\frac{dv\,du}{4\sqrt{u^2-v^2}}
=\int_0^\infty \frac{f(u)}{u}\,\delta'(u-1)\,du .$$
Using $\int g(u)\delta'(u-1)\,du=-g'(1)$ with $g(u)=f(u)/u$ (smooth near $u=1$),
$$I=-\left.\frac{d}{du}\frac{f(u)}{u}\right|_{u=1}=-\left[\frac{f'(u)}{u}-\frac{f(u)}{u^2}\right]_{u=1}=f(1)-f'(1).\qquad\blacksquare$$

*Polar cross-check.* With $s=r^2$, $dx\,dy=\tfrac12ds\,d\theta$ and $\delta(s\cos2\theta)=s^{-1}\delta(\cos2\theta)$; $\cos2\theta$ has 4 simple zeros on $[0,2\pi)$ with $|{-2\sin2\theta}|=2$, so $\int_0^{2\pi}\delta(\cos2\theta)d\theta=2$, giving the same $\int s^{-1}f(s)\delta'(s-1)ds$.

## Final results
- The integral equals $f(1)-f'(1)$, as stated.

## Check output
Direct 2D quadrature with Gaussian approximations to $\delta,\delta'$ (no change of variables), Richardson extrapolated: $f=e^s$: $-0.00003$ (exact 0); $s^3$: $-2.00000$ ($-2$); $1$: $0.99998$ (1); $\sin2s$: $1.74158$ ($1.74159$). PASS.

Confidence: high.
