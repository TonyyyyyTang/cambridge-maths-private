# IB/methods/sheet-2/qx15 - blind rework

Original pages 1-2 checked: the packet agrees with the print.

**Reading of the statement.** Needed and not fully stated: $\Omega$ is bounded, open and connected, and $\psi$ is continuous on $\overline\Omega=\Omega\cup\partial\Omega$ (not merely on $\partial\Omega$ by itself). In (a) the closed ball lies in $\Omega$. In (b) the integration variable should differ from the centre: the integral is $\frac1{\mathrm{vol}B_r}\int_{B_r(x)}[\psi(y)-M]\,d^ny$. The conditions matter:
- Bounded: $\psi=x_n$ on $\{x_n>0\}$ has $M=0$ but $\psi>0$.
- Continuity up to the boundary: the Poisson kernel $\frac{1-|x|^2}{|x-e_1|^2}$ is harmonic in the unit disc and tends to 0 at every boundary point but $e_1$, yet equals 1 at the centre.
- Connected: needed for the "equality iff constant" clause.

## Solution
**(a)** For $0<\rho\le r$ let $A(\rho)=\frac1{\omega}\int_{S^{n-1}}\psi(x+\rho\hat n)\,d\Omega$ be the average over $\partial B_\rho(x)$, where $\omega$ is the area of $S^{n-1}$. The divergence theorem gives
$$0=\int_{B_\rho(x)}\nabla^2\psi\,d^ny=\int_{\partial B_\rho(x)}\hat n\cdot\nabla\psi\,dS=\rho^{n-1}\int_{S^{n-1}}\frac{\partial}{\partial\rho}\psi(x+\rho\hat n)\,d\Omega=\omega\rho^{n-1}A'(\rho),$$
differentiating under the integral being legitimate as $\psi$ is $C^1$ near the closed ball. (Dividing by $\mathrm{vol}(B_\rho)=\omega\rho^n/n$, the quoted integral is $\frac n\rho A'(\rho)$.) So $A$ is constant on $(0,r]$. By continuity of $\psi$ at $x$, $|A(\rho)-\psi(x)|\le\max_{|y-x|=\rho}|\psi(y)-\psi(x)|\to0$ as $\rho\to0$. Hence $A(r)=\psi(x)$. $\square$

Multiplying by $\omega\rho^{n-1}$ and integrating over $0<\rho<r$ gives also
$$\psi(x)=\frac1{\mathrm{vol}(B_r)}\int_{B_r(x)}\psi(y)\,d^ny,\qquad \psi(x)-K=\frac1{\mathrm{vol}(B_r)}\int_{B_r(x)}[\psi(y)-K]\,d^ny\quad(K\text{ constant}).\tag{1}$$

**(b)** $\overline\Omega$ is compact, so $\psi$ attains a maximum $K$ on it, and $K\ge M$. Let $S=\{x\in\Omega:\psi(x)=K\}$.

*Claim: if $S\ne\emptyset$ then $\psi\equiv K$ on $\overline\Omega$ and $K=M$.* $S$ is closed in $\Omega$ by continuity. If $x\in S$, take a closed ball $\overline{B_r(x)}\subset\Omega$. By (1) the integral of $\psi(y)-K$ over it is $0$; the integrand is continuous and $\le0$, so it vanishes throughout (were it negative at a point, it would be negative nearby and the integral would be $<0$). So $B_r(x)\subset S$ and $S$ is open. As $\Omega$ is connected, $S=\Omega$, and by continuity $\psi=K$ on $\partial\Omega$ too ($\neq\emptyset$, $\Omega$ being bounded). So $K=M$.

If some $x\in\Omega$ had $\psi(x)>M$, then $K>M$ and the maximum is not attained on $\partial\Omega$, so $S\neq\emptyset$; the claim gives $K=M$, a contradiction. Hence $\psi\le M$ in $\Omega$ (and $K=M$). If $\psi(x)=M=K$ at some interior $x$, then $S\ne\emptyset$ and $\psi$ is constant everywhere. Conversely, if $\psi$ is constant, equality holds at every point. $\square$

**(c)** $-\psi$ is harmonic in $\Omega$ and continuous on $\overline\Omega$, with $\max_{\partial\Omega}(-\psi)=-m$. By (b), $-\psi(x)\le-m$, i.e. $\psi(x)\ge m$ in $\Omega$, with equality at an interior point iff $\psi$ is constant. $\square$

## Final results
- (a) $\psi(x)=$ average over $\partial B_r(x)$ (and over $B_r(x)$).
- (b) $\psi\le M$ inside, equality at an interior point iff constant. (c) $\psi\ge m$, similarly.

## Check output (`IB_methods_sheet-2_qx15_check.py`)
```
2D sphere mean - centre: 0
2D sphere mean - centre: 0
3D sphere mean - centre: 0.0
non-harmonic control: 1.0
max in/boundary 2.779644561659805 2.8080623566893363 min in/boundary -0.11067227440924865 -0.1254901055757081
Poisson kernel harmonic, value 1 at centre; OK
```

## Confidence
High.
