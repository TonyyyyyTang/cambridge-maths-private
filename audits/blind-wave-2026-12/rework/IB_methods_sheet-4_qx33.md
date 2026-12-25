# IB/methods/sheet-4/qx33: blind solution

## 1. The solution 1/r
For $u=u(r)$, $\nabla^2u=\frac1{r^2}(r^2u')'=0$ for $r\neq0$. So $r^2u'=-B$ and $u=C+B/r$. The condition $u\to0$ forces $C=0$, and taking $B=1$ gives $u_1=1/r$. It has no angular dependence, in particular none on the polar angle. With $r^2=R^2+z^2$, $u_1=(R^2+z^2)^{-1/2}$.

## 2. Separation in cylindrical polars
Seek $u=F(R)Z(z)$, independent of $\theta$:
$$\frac{F''+F'/R}{F}=-\frac{Z''}{Z}=-\lambda^2 .$$
(The sign is chosen so that $Z$ is exponential and can decay as $|z|\to\infty$.) Then $Z=e^{\pm\lambda z}$ and $RF''+F'+\lambda^2RF=0$, which is Bessel's equation of order 0 in $\lambda R$. Its solution regular at $R=0$ is $J_0(\lambda R)$. For $\lambda>0$, the solutions decaying away from $z=0$ are $e^{-\lambda z}J_0(\lambda R)$ in $z>0$ and $e^{\lambda z}J_0(\lambda R)$ in $z<0$, i.e. $e^{-\lambda|z|}J_0(\lambda R)$. Each is harmonic in $z>0$ and in $z<0$, including on the axis, since $J_0(\lambda R)$ is a power series in $R^2=x^2+y^2$.

**Superposition.** Laplace's equation is linear, so
$$\nabla^2u_2=\int_0^\infty f(\lambda)\,\nabla^2\!\big[e^{-\lambda|z|}J_0(\lambda R)\big]d\lambda=0\qquad(z\ne0).$$
"Arbitrary" $f$ means any $f$ for which the integral converges and can be differentiated twice under the integral sign. It is enough that $f$ is locally integrable with at most polynomial growth. Indeed $J_0,J_0',J_0''$ are bounded, so on $|z|\ge\delta>0$ the integrand and its first and second Cartesian derivatives are bounded by $C(1+\lambda^2)|f(\lambda)|e^{-\lambda\delta}$, which is integrable; dominated convergence then applies. On $z=0$ the function $e^{-\lambda|z|}$ has a kink, so harmonicity is not claimed there for general $f$.

## 3. f = 1 on the plane z = 0
For $R>0$ put $s=\lambda R$:
$$u_2(R,0)=\int_0^\infty J_0(\lambda R)\,d\lambda=\frac1R\int_0^\infty J_0(s)\,ds=\frac1R .$$
The integral is only conditionally convergent, but by Abel's theorem for Laplace integrals $u_2(R,z)\to u_2(R,0)$ as $z\to0$, so $1/R$ is also the limiting boundary value.

## 4. Why u_2 = 1/r is plausible
In each half-space $z>0$, $z<0$, both $u_2$ and $u_1=1/r$ are axisymmetric harmonic functions tending to $0$ at infinity, and both equal $1/R$ on the boundary $z=0$ (where $r=R$). The solution of Laplace's equation with given Dirichlet data and decay at infinity is unique, so we expect $u_2=u_1$.

The caveat is the singular boundary point $r=0$: for example $z/r^3$ is harmonic in $z>0$, decays, and vanishes on $z=0$ away from the origin. The axis rules out such an addition: at $R=0$, $u_2=\int_0^\infty e^{-\lambda|z|}d\lambda=1/|z|$, exactly $1/r$ there.

Hence, if so,
$$\int_0^\infty e^{-\lambda|z|}J_0(\lambda R)\,d\lambda=\frac1{\sqrt{R^2+z^2}} .$$
With $|z|=p$ this is the Laplace transform of $J_0(\lambda R)$ in $\lambda$: $\mathcal L[J_0(R\lambda)](p)=(p^2+R^2)^{-1/2}$.

**Direct confirmation (not required).** From $J_0(s)=\frac1\pi\int_0^\pi\cos(s\cos\phi)\,d\phi$, Fubini gives, for $z\neq0$,
$$\int_0^\infty e^{-\lambda|z|}J_0(\lambda R)d\lambda=\frac1\pi\int_0^\pi\frac{|z|\,d\phi}{z^2+R^2\cos^2\phi}=\frac1\pi\cdot\frac{\pi|z|}{|z|\sqrt{z^2+R^2}}=\frac1{\sqrt{R^2+z^2}} .$$
So the identity does hold.

## Final results
- $u_1=1/r=(R^2+z^2)^{-1/2}$, the only decaying spherically symmetric solution up to a constant factor.
- Separated solutions $e^{-\lambda|z|}J_0(\lambda R)$; $u_2$ is harmonic for $z>0$ and $z<0$ (for $f$ of moderate growth).
- With $f=1$: $u_2(R,0)=1/R$ and $\int_0^\infty e^{-\lambda|z|}J_0(\lambda R)d\lambda=(R^2+z^2)^{-1/2}$.

Statement remark: "arbitrary function $f$" needs an unstated growth/integrability condition.

## Check output (IB_methods_sheet-4_qx33_check.py)
```
R,z = 1 1  u2 = 0.70710678118655  1/r = 0.70710678118655
R,z = 2.5 0.7  u2 = 0.38518560788567  1/r = 0.38518560788567
R,z = 0.3 2  u2 = 0.49446817643415  1/r = 0.49446817643415
R,z = 0 1.5  u2 = 0.66666666666667  1/r = 0.66666666666667
z=0, R=2.5: 0.4  1/R = 0.4
Laplacian (finite diff) for f=s/(1+s^2): -2.1241e-8
PASS
```

Confidence: high.
