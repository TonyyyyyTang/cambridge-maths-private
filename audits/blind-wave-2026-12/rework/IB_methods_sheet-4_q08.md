# IB/methods/sheet-4/q08 — blind solution

Assume $f$ bounded and piecewise continuous and look for bounded $\psi$ (without some such condition, adding $cy$ breaks uniqueness).

**(i)** We need $\nabla^2G=\delta(\xi-x)\delta(\eta-y)$ in $\eta>0$ with $G=0$ on $\eta=0$. Put an opposite image at $(x,-y)$:
$$G(\xi,\eta;x,y)=\frac1{4\pi}\ln\frac{(\xi-x)^2+(\eta-y)^2}{(\xi-x)^2+(\eta+y)^2}.$$
The first term is the free-space function $\frac1{2\pi}\ln|\mathbf r-\mathbf r_0|$; the image term is harmonic in $\eta>0$; the ratio is 1 on $\eta=0$. At infinity $G=O(\eta/R^2)$, $\nabla G=O(R^{-2})$.

**(ii)** Green's identity on the half disc $\eta>0$, $|\boldsymbol\xi|<R$:
$$\psi(x,y)=\int(\psi\nabla^2G-G\nabla^2\psi)\,dA=\oint\Big(\psi\frac{\partial G}{\partial n}-G\frac{\partial\psi}{\partial n}\Big)ds .$$
On the arc, $\psi\,\partial_nG=O(R^{-2})$. Also $|\nabla\psi|\le C\sup|\psi|/\eta$ (gradient estimate for a harmonic function on a disc of radius $\eta$), so $G\nabla\psi=O(R^{-2})$. The arc has length $\pi R$, so it contributes $O(1/R)\to0$. On $\eta=0$, $G=0$ and the outward normal is $-\hat{\boldsymbol\eta}$:
$$\frac{\partial G}{\partial n}=-\frac{\partial G}{\partial\eta}\Big|_{0}=-\frac1{4\pi}\,\frac{-2y-2y}{(\xi-x)^2+y^2}=\frac{y}{\pi[(x-\xi)^2+y^2]} .$$
Hence
$$\psi(x,y)=\frac y\pi\int_{-\infty}^\infty\frac{f(\xi)}{(x-\xi)^2+y^2}\,d\xi .$$
Check: the kernel is harmonic in $(x,y)$ for $y>0$, is positive with integral 1, and with $\xi=x+ys$, $\psi=\frac1\pi\int\frac{f(x+ys)}{1+s^2}ds\to f(x)$ as $y\to0^+$ at points of continuity (dominated convergence; the mean of the one-sided limits at a jump). If $f$ is integrable, $|\psi|\le\frac1{\pi y}\int|f|\to0$ as $y\to\infty$.

**(iii)** With $\tilde\psi(k,y)=\int\psi e^{-ikx}dx$: $\tilde\psi_{yy}=k^2\tilde\psi$, $\tilde\psi(k,0)=\tilde f(k)$. Decay as $y\to\infty$ selects $\tilde\psi=\tilde f(k)e^{-|k|y}$. And
$$\frac1{2\pi}\int_{-\infty}^\infty e^{-|k|y+ikx}dk=\frac1{2\pi}\Big(\frac1{y-ix}+\frac1{y+ix}\Big)=\frac{y}{\pi(x^2+y^2)},$$
so by the convolution theorem $\psi=f*\dfrac{y}{\pi(x^2+y^2)}$, the same formula.

**(iv)** Put $\xi=x+ys$:
$$\boxed{\psi=\frac{\psi_0}{\pi}\Big[\tan^{-1}\frac{x+a}{y}-\tan^{-1}\frac{x-a}{y}\Big]}$$
(principal values). This is $\psi_0/\pi$ times the angle subtended at $(x,y)$ by the segment $[-a,a]$; equivalently $\frac{\psi_0}\pi\tan^{-1}\frac{2ay}{x^2+y^2-a^2}$ with the angle in $(0,\pi)$.

*Sketch in $x$, $y$ fixed* (take $\psi_0>0$). $\psi$ is even, positive, and
$$\psi_x=\frac{\psi_0y}{\pi}\Big[\frac1{(x+a)^2+y^2}-\frac1{(x-a)^2+y^2}\Big]=-\frac{4a\psi_0\,xy}{\pi[(x+a)^2+y^2][(x-a)^2+y^2]},$$
so there is one maximum, $\psi(0,y)=\frac{2\psi_0}{\pi}\tan^{-1}\frac ay$, and decrease in $|x|$ with tails $\sim 2a\psi_0y/(\pi x^2)$. For $y\ll a$ the curve is a slightly rounded top hat passing close to $\psi_0/2$ at $x=\pm a$; as $y$ grows it becomes a lower, wider bell, tending to $\frac{2a\psi_0}{\pi}\frac{y}{x^2+y^2}$ for $y\gg a$. The area $2a\psi_0$ under each curve is constant. Values of $\psi/\psi_0$:

| $y/a$ | $x/a=0$ | 0.5 | 1 | 1.5 | 2 | 3 |
|---|---|---|---|---|---|---|
| 0.1 | .937 | .916 | .484 | .050 | .021 | .008 |
| 0.5 | .705 | .648 | .422 | .187 | .095 | .038 |
| 1 | .500 | .460 | .352 | .231 | .148 | .070 |
| 2 | .295 | .283 | .250 | .207 | .165 | .102 |

*Along $x=\pm a$*: $\psi=\dfrac{\psi_0}\pi\tan^{-1}\dfrac{2a}{y}$. It starts at $\psi_0/2$ as $y\to0^+$ (the mean of the two sides of the jump) with slope $-\psi_0/(2\pi a)$, is decreasing and convex ($\psi_{yy}=\frac{4a\psi_0y}{\pi(y^2+4a^2)^2}>0$), equals $\psi_0/4$ at $y=2a$, and decays like $2a\psi_0/(\pi y)$.

**(v)** $\psi=\dfrac{\psi_0}{\pi}\displaystyle\int_{-\infty}^\infty\frac{ds}{1+s^2}=\psi_0$ for all $x$ and $y$ (also the limit $a\to\infty$ of (iv)). This is the bounded solution. It does **not** tend to zero as $y\to\infty$: $f$ is not integrable, so the stated decay condition cannot be met by the bounded solution, and it is replaced here by boundedness.

## Final results
- $G=\frac1{4\pi}\ln\frac{(\xi-x)^2+(\eta-y)^2}{(\xi-x)^2+(\eta+y)^2}$ ($\nabla^2G=+\delta$).
- Poisson formula by Green's function and by Fourier transform ($e^{-|k|y}$).
- $\psi=\frac{\psi_0}\pi[\tan^{-1}\frac{x+a}y-\tan^{-1}\frac{x-a}y]$; on $x=\pm a$, $\frac{\psi_0}{\pi}\tan^{-1}\frac{2a}{y}$, tending to $\psi_0/2$ as $y\to0$.
- $f\equiv\psi_0$ gives $\psi\equiv\psi_0$.

Statement remark: part (v) is inconsistent with the header condition $\psi\to0$ as $y\to\infty$; read it as "bounded solution".

## Check output
```
flux of grad G about source: 1.0
Green function, boundary kernel, harmonicity OK
part iv: Poisson integral = Fourier inversion = arctan form; edge value OK
edge y->0: 0.49999999987757315
constant data: 1.000000000000003
y/a=0.1 ['0.937', '0.916', '0.484', '0.050', '0.021', '0.008']
y/a=0.5 ['0.705', '0.648', '0.422', '0.187', '0.095', '0.038']
y/a=1.0 ['0.500', '0.460', '0.352', '0.231', '0.148', '0.070']
y/a=2.0 ['0.295', '0.283', '0.250', '0.207', '0.165', '0.102']
ALL PASS
```

## Confidence
High. No stored answer was seen.
