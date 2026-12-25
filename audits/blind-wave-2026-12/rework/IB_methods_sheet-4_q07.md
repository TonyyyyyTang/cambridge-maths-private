# IB/methods/sheet-4/q07 — blind solution

Assumptions implicit in the statement: $\Omega$ is bounded with a boundary smooth enough for the divergence theorem, $u$ is $C^2$ in $\Omega$ and $C^1$ up to $\partial\Omega$, and $\mathbf n$ is the outward normal. (For unbounded $\Omega$ one needs decay so that the contribution from infinity vanishes.)

**Green's second identity.** For $\phi,\psi$, apply the divergence theorem to $\phi\nabla\psi-\psi\nabla\phi$, whose divergence is $\phi\Delta\psi-\psi\Delta\phi$:
$$\int_\Omega(\phi\Delta\psi-\psi\Delta\phi)\,dV=\int_{\partial\Omega}\Big(\phi\frac{\partial\psi}{\partial\mathbf n}-\psi\frac{\partial\phi}{\partial\mathbf n}\Big)dS.$$

**Proof of (‡).** Fix $\mathbf y\in\Omega$ and take $\phi=u$, $\psi=\mathcal G(\cdot;\mathbf y)$, integrating over $\mathbf x$.
Left side: $\Delta u=0$ and $\Delta\mathcal G=\delta(\mathbf x-\mathbf y)$ with $\mathbf y$ interior, so it equals $\int_\Omega u(\mathbf x)\delta(\mathbf x-\mathbf y)\,dV=u(\mathbf y)$.
Right side: on $\partial\Omega$, $u=f$ and $\mathcal G=0$, so the second term drops and it equals $\int_{\partial\Omega}f\,\partial\mathcal G/\partial\mathbf n\,dS$. Hence
$$u(\mathbf y)=\int_{\partial\Omega}f(\mathbf x)\frac{\partial\mathcal G}{\partial\mathbf n}(\mathbf x;\mathbf y)\,dS(\mathbf x).\qquad\blacksquare$$

**Why the identity may be used although $\mathcal G$ is singular at $\mathbf y$.** Write $\mathcal G=\Phi(|\mathbf x-\mathbf y|)+H(\mathbf x)$, with $\Phi$ the radial free-space solution, $\Phi'(r)=1/(\omega_nr^{n-1})$ ($\omega_n$ = area of the unit sphere), and $H$ harmonic in $\Omega$. Let $B_\varepsilon$ be a small ball about $\mathbf y$. In $\Omega\setminus \overline{B_\varepsilon}$ both functions are smooth and harmonic, so the identity there gives (normal of the inner boundary is $-\hat{\mathbf r}$)
$$\int_{\partial\Omega}f\frac{\partial\mathcal G}{\partial\mathbf n}dS=\int_{\partial B_\varepsilon}\Big(u\frac{\partial\mathcal G}{\partial r}-\mathcal G\frac{\partial u}{\partial r}\Big)dS .$$
The $H$ part of the right side is 0 by the identity inside $B_\varepsilon$, where $u$ and $H$ are both harmonic. In the $\Phi$ part, $\Phi$ is constant on the sphere and $\int_{\partial B_\varepsilon}\partial_ru\,dS=\int_{B_\varepsilon}\Delta u=0$. What is left is $\frac1{\omega_n\varepsilon^{n-1}}\int_{\partial B_\varepsilon}u\,dS$, the mean of $u$ over the sphere, which tends to $u(\mathbf y)$ as $\varepsilon\to0$ by continuity. The left side does not depend on $\varepsilon$, so (‡) holds.

## Final results
- $u(\mathbf y)=\int_{\partial\Omega}f\,\partial\mathcal G/\partial\mathbf n\,dS$, outward normal, sign $+$ for the convention $\Delta\mathcal G=+\delta$.

## Check output (IB_methods_sheet-4_q07_check.py)
```
ball 0.7629515106734457 0.7629515021098726
disc 4.425083605292631 4.425083590297368
ok
```

## Confidence
High.
