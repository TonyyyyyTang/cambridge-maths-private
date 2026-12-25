# IB/methods/sheet-4/qx32: blind solution

The domain is the half-space $z\ge0$, so $z_0>0$ (for $z_0<0$ the formula is odd in $z_0$ and would give $-h$). Write $\mathbf x_0=(x_0,y_0)$, $M=\sup|h|$. The conditions to verify are $u\to h$ as $z_0\to0^+$, and $u\to0$ as $x_0^2+y_0^2\to\infty$.

**Change of variables.** $x=x_0+z_0s\cos\phi$, $y=y_0+z_0s\sin\phi$, $dx\,dy=z_0^2s\,ds\,d\phi$ and $[\cdots]^{-3/2}=z_0^{-3}(1+s^2)^{-3/2}$:
$$u(x_0,y_0,z_0)=\frac1{2\pi}\int_0^{2\pi}\!\!\int_0^\infty\frac{s}{(1+s^2)^{3/2}}\,h(x_0+z_0s\cos\phi,\;y_0+z_0s\sin\phi)\,ds\,d\phi .\tag{1}$$
It converges absolutely, since $h$ is bounded and
$$\int_\sigma^\infty\frac{s\,ds}{(1+s^2)^{3/2}}=\frac1{\sqrt{1+\sigma^2}},\qquad\text{in particular }\int_0^\infty=1.\tag{2}$$
So $u$ is a weighted average of $h$ with total weight 1; $|u|\le M$.

**Condition at $z=0$.** Fix $\mathbf x_1$ and $\varepsilon>0$. By continuity choose $\delta>0$ with $|h(\mathbf x)-h(\mathbf x_1)|<\varepsilon$ for $|\mathbf x-\mathbf x_1|<2\delta$. Let $|\mathbf x_0-\mathbf x_1|<\delta$. By (2), $h(\mathbf x_1)$ is the average (1) of the constant $h(\mathbf x_1)$, so, splitting at $z_0s=\delta$,
$$|u(\mathbf x_0,z_0)-h(\mathbf x_1)|\le\varepsilon+2M\int_{\delta/z_0}^\infty\frac{s\,ds}{(1+s^2)^{3/2}}=\varepsilon+\frac{2M}{\sqrt{1+\delta^2/z_0^2}}\le\varepsilon+\frac{2Mz_0}{\delta}.$$
Hence $u(\mathbf x_0,z_0)\to h(\mathbf x_1)$ as $(\mathbf x_0,z_0)\to(\mathbf x_1,0^+)$; in particular $\displaystyle\lim_{z_0\to0^+}u(x_0,y_0,z_0)=h(x_0,y_0)$. (Formally: put $z_0=0$ in (1); the bound justifies it.) One cannot just put $z_0=0$ in the original formula: the prefactor vanishes and the integral diverges.

**Condition at infinity.** *An assumption is needed.* For $h\equiv1$, bounded and continuous, (2) gives $u\equiv1$, which does not decay. But the condition $u\to0$ as $x^2+y^2\to\infty$, applied on the boundary $z=0$ where $u=h$, itself requires
$$h(x,y)\to0\quad\text{as }x^2+y^2\to\infty,$$
so this is an implicit hypothesis of the problem. Under it, given $\varepsilon>0$ choose $R$ with $|h|<\varepsilon$ outside $|\mathbf x|\le R$. That outside region contributes at most $\varepsilon$ to $|u|$ (weight $\le1$). For $D=|\mathbf x_0|-R>0$, points with $|\mathbf x|\le R$ are at distance $\ge D$ from $\mathbf x_0$, so
$$|u(\mathbf x_0,z_0)|\le\varepsilon+\frac{z_0}{2\pi}\frac{M\pi R^2}{(D^2+z_0^2)^{3/2}}\le\varepsilon+\frac{MR^2}{3\sqrt3\,D^2},$$
as $\max_{z>0} z(D^2+z^2)^{-3/2}=\frac{2}{3\sqrt3D^2}$ (at $z=D/\sqrt2$). So $u\to0$ as $x_0^2+y_0^2\to\infty$, uniformly in $z_0>0$. $\square$

(Also, for all $\mathbf x_0$, $|u|\le\varepsilon+\frac{MR^2}{2z_0^2}$, so $u\to0$ as $z_0\to\infty$; thus $u\to0$ as $x_0^2+y_0^2+z_0^2\to\infty$.)

## Final results
- $u=\frac1{2\pi}\iint s(1+s^2)^{-3/2}h(\mathbf x_0+z_0s\,\hat{\mathbf e}_\phi)\,ds\,d\phi$, total weight 1.
- $u\to h$ as $z_0\to0^+$, for every bounded continuous $h$.
- $u\to0$ as $x_0^2+y_0^2\to\infty$ provided $h\to0$ at infinity; with "bounded and continuous" only it is false ($h=1$).

## Check output
```
(0, 0, 1) 0.5000000000000002 0.5
(1, 2, 0.5) 0.37139067635410583 0.3713906763541037
(3, -1, 0.01) 0.30123624979684993 0.30123624979684627
(20, 0, 1.0) 0.04975185951047406 0.04975185951049946
h=1 far away: u = 1.0000000000000002  -> no decay unless h->0
z0 0.1 |u-h| at (.3,.4): 0.15077022633404635
z0 0.01 |u-h| at (.3,.4): 0.01757042369001416
z0 0.001 |u-h| at (.3,.4): 0.0017857401612496604
bounds OK
```
(First four lines: $h=(1+r^2)^{-1/2}$ against the exact solution $u=(r^2+(1+z)^2)^{-1/2}$.) Confidence: high. Original page viewed; transcription agrees.
