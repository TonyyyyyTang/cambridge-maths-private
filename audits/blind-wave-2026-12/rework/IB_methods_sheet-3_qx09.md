# IB/methods/sheet-3/qx09 — blind solution

By Fermat, the ray makes the travel time stationary:
\[
T=\int\frac{ds}{c}=\frac1{c_0}\int F\,dx,\qquad F(y,y')=(1-ky)^{1/2}(1+y'^2)^{1/2},
\]
and $1-ky>0$ since $0<y<h<1/k$.

**First integral.** $F$ has no explicit $x$, so on a ray $F-y'F_{y'}=\left(\frac{1-ky}{1+y'^2}\right)^{1/2}=C$, a constant, $C>0$. So
\[ 1+y'^2=\frac{1-ky}{C^2}. \tag{1}\]
(Geometrically $C=(1-ky)^{1/2}\cos\theta$, Snell's law with $\theta$ the angle to the $x$-axis. In parametric form this is constant along any ray; if it is $0$ the ray is a vertical line $x=$ const, the degenerate case. Otherwise $\cos\theta\ne0$ throughout and the ray is a graph $y(x)$, as assumed.)

**Second-order equation.** $\frac{d}{dx}F_{y'}=F_y$ with $F_{y'}=\left(\frac{1-ky}{1+y'^2}\right)^{1/2}y'=Cy'$ and $F_y=-\frac k2\left(\frac{1+y'^2}{1-ky}\right)^{1/2}=-\frac{k}{2C}$. So
\[ y''=-\frac{k}{2C^2}. \tag{2}\]
Using (2), rather than only differentiating (1), excludes the spurious solutions $y=$ const of (1). Integrating (2) twice,
\[ y=Y-\frac{k}{4C^2}(x-a)^2, \]
a parabola with vertical axis and vertex $(a,Y)$ upwards. At the vertex $y'=0$, so (1) gives $C^2=1-kY$; conversely this parabola satisfies (1) and (2). So every non-vertical ray is an arc of
\[ y=Y-\frac{k(x-a)^2}{4(1-kY)}. \tag{3}\]

**Ray from $(-x_0,0)$ to $(x_0,0)$** ($x_0>0$). It is not vertical, so (3) holds. $y(-x_0)=y(x_0)$ gives $(x_0+a)^2=(x_0-a)^2$, so $a=0$. The vertex $x=0$ is on the ray, so the greatest height is $y_0=Y$ (and $y_0<h$, so $1-ky_0>0$). Setting $y(x_0)=0$:
\[ y_0=\frac{kx_0^2}{4(1-ky_0)}\quad\Longrightarrow\quad (kx_0)^2=4ky_0(1-ky_0).\qquad\blacksquare\]

Remark. Such a ray needs $kx_0\le1$; then $ky_0=\frac12\big(1\pm\sqrt{1-k^2x_0^2}\big)$, subject to $y_0<h$. The relation holds for both roots.

## Final results
- Rays: $y=y_0-\dfrac{k(x-a)^2}{4(1-ky_0)}$, parabolas (vertical lines as the degenerate case).
- $(kx_0)^2=4ky_0(1-ky_0)$.

## Check output
```
Euler-Lagrange residual of parabola: 0 at sample points
direct minimisation: apex 0.066973934 formula 0.066987298 max path error 1.34e-05
ray k=0.8 angle=0.3: (k x0)^2=0.318821123  4ky0(1-ky0)=0.318821123
ray k=0.8 angle=0.9: (k x0)^2=0.948379208  4ky0(1-ky0)=0.948379208
ray k=1.5 angle=1.2: (k x0)^2=0.456250508  4ky0(1-ky0)=0.456250508
```
Confidence: high. Statement: consistent; only the degenerate vertical rays are not mentioned.
