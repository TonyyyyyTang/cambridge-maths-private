Blind audit rework (Claude Opus 5.5 fresh auditor subagent, 2026-12-13).

# IB/methods/sheet-4/qx16 — Stationary points

## Transcription
Rendered `private/raw/sheets/IB/methods/2006-07/sheet-4.pdf` p. 1 (question 2) at 150 dpi and compared word for word with the packet: title, "$R^3$", $\phi=\frac14(x_1^4+x_2^4+x_3^4)-x_2x_3-x_3x_1-x_1x_2$, "least value is $-3$", "one saddle point", "double cone of semi-angle $\tan^{-1}(\sqrt2)$".

**transcription: ok.**

## Stationary points
$\partial\phi/\partial x_i=x_i^3-(S-x_i)$ with $S=x_1+x_2+x_3$. So $\nabla\phi=0$ iff
\[ x_i^3+x_i=S\qquad(i=1,2,3). \]
The map $t\mapsto t^3+t$ is strictly increasing (derivative $3t^2+1>0$), hence injective, so $x_1=x_2=x_3=t$. Then $t^3+t=3t$, i.e. $t(t^2-2)=0$. The stationary points are exactly
\[ O=(0,0,0),\qquad P_\pm=\pm(\sqrt2,\sqrt2,\sqrt2), \]
with $\phi(t,t,t)=\frac34t^4-3t^2$: $\phi(O)=0$, $\phi(P_\pm)=3-6=-3$.

Hessian: $H_{ii}=3x_i^2$, $H_{ij}=-1$ ($i\ne j$). With $J$ the all-ones matrix (eigenvalues $3$ on $(1,1,1)$, $0$ twice on its orthogonal complement):
* at $P_\pm$: $H=7I-J$, eigenvalues $4,7,7>0$: strict local minima;
* at $O$: $H=I-J$, eigenvalues $-2$ (direction $(1,1,1)$) and $1,1$: indefinite and non-degenerate, so $O$ is a saddle point.

## Global minimum
Identity (expand both sides):
\[ \phi+3=\tfrac14\sum_i(x_i^2-2)^2+\tfrac12\big[(x_1-x_2)^2+(x_2-x_3)^2+(x_3-x_1)^2\big]. \]
(Indeed $\frac14\sum(x_i^2-2)^2=\frac14\sum x_i^4-\sum x_i^2+3$ and $\frac12\sum_{i<j}(x_i-x_j)^2=\sum x_i^2-\sum_{i<j}x_ix_j$.) Hence $\phi\ge-3$ everywhere, with equality iff $x_i^2=2$ for all $i$ and $x_1=x_2=x_3$, i.e. exactly at $P_\pm$.

**So the minimum value $-3$ is taken at exactly two points, $\pm(\sqrt2,\sqrt2,\sqrt2)$.** There are no other stationary points, so $\phi$ has exactly one saddle point, $O$.

## The surface $\phi=0$ at the saddle
Using $\sum_{i<j}x_ix_j=\frac12(S^2-|x|^2)$ and writing $x=r\hat u$ ($|\hat u|=1$),
\[ \phi=\tfrac14\sum x_i^4-\tfrac12(S^2-|x|^2)=r^2\Big[\tfrac12\big(1-(\hat u\cdot\mathbf 1)^2\big)+\tfrac{r^2}4\sum\hat u_i^4\Big],\qquad \mathbf 1=(1,1,1). \]
Let $\theta$ be the angle between $\hat u$ and the axis $\mathbf n=\mathbf 1/\sqrt3$, so $(\hat u\cdot\mathbf 1)^2=3\cos^2\theta$. Away from $O$, $\phi=0$ iff
\[ r^2=\frac{2(3\cos^2\theta-1)}{\sum\hat u_i^4}. \]
Since $\sum\hat u_i^4\in[\frac13,1]$ is bounded away from $0$, points of the surface with $r\to0$ have $3\cos^2\theta\to1$. Thus near $O$ the surface $\phi=0$ (both lobes, $S>0$ and $S<0$, exchanged by $x\mapsto-x$) approaches the cone $3\cos^2\theta=1$, the zero set of the quadratic part $-(x_2x_3+x_3x_1+x_1x_2)$ of the Taylor expansion at the saddle. That is the double cone with axis $(1,1,1)$ and
\[ \cos^2\theta=\tfrac13\iff\tan^2\theta=2\iff\theta=\tan^{-1}\sqrt2\ (\approx54.74^\circ), \]
the surface being tangent to it at the vertex $O$. (Check: the coordinate axes, at angle $\cos^{-1}(1/\sqrt3)$ to $(1,1,1)$, lie on this cone, consistent with the quadratic form vanishing when two coordinates are zero.)

## Final answers
* Stationary points: $(0,0,0)$ and $\pm(\sqrt2,\sqrt2,\sqrt2)$.
* Minimum value $-3$, attained at **two** points $\pm(\sqrt2,\sqrt2,\sqrt2)$ (Hessian eigenvalues $4,7,7$).
* One saddle, at the origin (Hessian eigenvalues $-2,1,1$, $\phi=0$); there $\phi=0$ is tangent to the double cone $(x_1+x_2+x_3)^2=x_1^2+x_2^2+x_3^2$, axis $(1,1,1)$, semi-angle $\tan^{-1}\sqrt2$.

## Check output (`IB_methods_sheet-4_qx16_check.py`)
```
real stationary points: [{x1: 0, x2: 0, x3: 0}, {x1: -sqrt(2), x2: -sqrt(2), x3: -sqrt(2)}, {x1: sqrt(2), x2: sqrt(2), x3: sqrt(2)}]
point [0, 0, 0] phi = 0 Hessian eigenvalues {-2: 1, 1: 2}
point [-sqrt(2), -sqrt(2), -sqrt(2)] phi = -3 Hessian eigenvalues {4: 1, 7: 2}
point [sqrt(2), sqrt(2), sqrt(2)] phi = -3 Hessian eigenvalues {4: 1, 7: 2}
phi+3 - SOS identity simplifies to: 0
best numerical minimum: -3.0000000000000004  distinct local-minimiser points found: [(-1.414, -1.414, -1.414), (1.414, 1.414, 1.414)]
polar form check (should be 0): 0
cos^2(atan sqrt2) = 1/3
r=0.1: angle from axis on phi=0 surface = 0.95407272, atan(sqrt2) = 0.95531662
r=0.01: angle from axis on phi=0 surface = 0.95530418, atan(sqrt2) = 0.95531662
r=0.001: angle from axis on phi=0 surface = 0.95531649, atan(sqrt2) = 0.95531662
```

## Confidence
Very high.
