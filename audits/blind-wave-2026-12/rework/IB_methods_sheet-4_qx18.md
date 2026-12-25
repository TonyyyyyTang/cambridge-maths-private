# IB_methods_sheet-4_qx18 (blind rework)

Take $x$ from A to B and $y$ vertically down, A $=(0,0)$, B $=(l,0)$. Released from rest without friction: $\frac12v^2=gy$, so $v=\sqrt{2gy}$, $y\ge0$, and
$$T[y]=\frac1{\sqrt{2g}}\int_0^l\sqrt{\frac{1+y'^2}{y}}\,dx .$$

## Extremal
The integrand $F$ has no explicit $x$, so $F-y'F_{y'}=\dfrac{1}{\sqrt{y(1+y'^2)}}=$ const, i.e. $y(1+y'^2)=2a$ with $a>0$.
Put $y=a(1-\cos\theta)$. Then $y'^2=\frac{1+\cos\theta}{1-\cos\theta}=\cot^2\frac\theta2$, $dx/d\theta=a\sin\theta\tan\frac\theta2=a(1-\cos\theta)$, so
$$x=a(\theta-\sin\theta),\quad y=a(1-\cos\theta),$$
a cycloid from A at $\theta=0$. It returns to $y=0$ first at $\theta=2\pi$, so $l=2\pi a$.
Along it $ds=2a\sin\frac\theta2d\theta$ and $v=2\sqrt{ga}\sin\frac\theta2$, so $dt=\sqrt{a/g}\,d\theta$ and
$$T=2\pi\sqrt{\frac ag}=2\pi\sqrt{\frac{l}{2\pi g}}=\sqrt{\frac{2\pi l}{g}} .$$
(Joining A to B by $n$ arches gives $a=l/2\pi n$ and $T=\sqrt{2\pi nl/g}$, which is longer.)

## This is the minimum
Take any path from A to B with $y\ge0$ and greatest depth $2b>0$ (depth $0$ gives no motion). Let $c=\frac1{2\sqrt{gb}}$. For $0<y\le2b$, $\frac1{2gy}\ge\frac1{4gb}=c^2$, so by Cauchy–Schwarz
$$\frac{ds}{\sqrt{2gy}}=\sqrt{c^2+\Big(\tfrac1{2gy}-c^2\Big)}\sqrt{dx^2+dy^2}\ \ge\ c|dx|+\sqrt{\tfrac1{2gy}-c^2}\,|dy| .$$
The path covers horizontal distance at least $l$ and passes through every depth in $(0,2b)$ at least twice (down and up), so
$$T\ge cl+2\int_0^{2b}\sqrt{\tfrac1{2gy}-\tfrac1{4gb}}\,dy=\frac{l}{2\sqrt{gb}}+\frac1{\sqrt{gb}}\int_0^{2b}\sqrt{\frac{2b-y}{y}}dy=\frac{l}{2\sqrt{gb}}+\pi\sqrt{\frac bg},$$
since $y=b(1-\cos\phi)$ turns the last integral into $\int_0^\pi b(1+\cos\phi)d\phi=\pi b$. By AM–GM
$$T\ \ge\ 2\sqrt{\frac{l}{2\sqrt{gb}}\,\pi\sqrt{\frac bg}}=\sqrt{\frac{2\pi l}{g}},$$
which the cycloid attains (with $b=a=l/2\pi$). So the minimum travel time is $(2\pi l/g)^{1/2}$.

Note: $dy/dx=\cot\frac\theta2\to+\infty$ as $\theta\to0^+$ and $\to-\infty$ as $\theta\to2\pi^-$: the tunnel is vertical at A and B. Its greatest depth is $2a=l/\pi$.

## Final results
- Optimal path: one arch of the cycloid $x=a(\theta-\sin\theta)$, $y=a(1-\cos\theta)$, $a=l/2\pi$.
- $T_{\min}=(2\pi l/g)^{1/2}$; tunnel vertical at both ends.

Confidence: high.

## Check output (IB_methods_sheet-4_qx18_check.py)
```
cycloid 1.5394170506797438 target 1.539417050678245
best of 300 other curves 1.7251592847106556
all passed
```
