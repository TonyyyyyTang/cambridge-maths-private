# IB/methods/sheet-1/qx15: blind rework

Original page 2 (printed question 9) inspected. Equation $(*)$, printed in question 8, is $y_{tt}=c^2y_{xx}$ with $c$ constant. The packet matches the print. The amplitude of the initial fundamental oscillation is not given, so it is a free constant $B$ below.

## Solution
Separated solutions vanishing at $x=0,\ell$ are $\sin\frac{n\pi x}\ell\,(a_n\cos\frac{n\pi ct}\ell+b_n\sin\frac{n\pi ct}\ell)$.

**$t<0$.** Fundamental mode ($n=1$) with $y(x,0)=0$ gives
$$y=B\sin\frac{\pi x}\ell\sin\frac{\pi ct}\ell,\qquad y_t(x,0^-)=\frac{\pi cB}\ell\sin\frac{\pi x}\ell .$$

**At $t=0$.** The velocity changes by a finite impulse, and the displacement is continuous, so
$$y(x,0^+)=0,\qquad y_t(x,0^+)=\frac{\pi cB}\ell\sin\frac{\pi x}\ell+\lambda\,\delta(x-\tfrac12\ell).$$

**$t>0$.** $y(x,0^+)=0$ gives $a_n=0$, so $y=\sum b_n\sin\frac{n\pi x}\ell\sin\frac{n\pi ct}\ell$. The velocity condition is
$$\sum_{n\ge1}\frac{n\pi c}\ell b_n\sin\frac{n\pi x}\ell=\frac{\pi cB}\ell\sin\frac{\pi x}\ell+\lambda\delta(x-\tfrac12\ell).$$
Multiply by $\frac2\ell\sin\frac{n\pi x}\ell$ and integrate over $(0,\ell)$:
$$\frac{n\pi c}\ell b_n=\frac{\pi cB}\ell\delta_{n1}+\frac{2\lambda}\ell\sin\frac{n\pi}2
\quad\Rightarrow\quad b_n=B\delta_{n1}+\frac{2\lambda}{n\pi c}\sin\frac{n\pi}2 .$$
As $\sin\frac{n\pi}2=0$ for even $n$ and $(-1)^m$ for $n=2m+1$,
$$\boxed{y(x,t)=B\sin\frac{\pi x}\ell\sin\frac{\pi ct}\ell+\frac{2\lambda}{\pi c}\sum_{m=0}^\infty\frac{(-1)^m}{2m+1}\sin\frac{(2m+1)\pi x}\ell\,\sin\frac{(2m+1)\pi ct}\ell}\qquad(t>0).$$

**Closed form as a check.** By d'Alembert with the odd $2\ell$-periodic extension of the delta function, the sum equals $\lambda/2c$ times a signed count of images; in particular, for $0<t<\ell/2c$ the added displacement is $\lambda/(2c)$ for $|x-\frac12\ell|<ct$ and $0$ elsewhere: a rectangular pulse spreading at speed $c$, then reflected with change of sign at the ends.

## Final results
- $t<0$: $y=B\sin(\pi x/\ell)\sin(\pi ct/\ell)$, $B$ arbitrary (not specified).
- $t>0$: the boxed series. The fundamental amplitude becomes $B+2\lambda/\pi c$; only odd harmonics are excited, with amplitudes $2\lambda(-1)^m/((2m+1)\pi c)$.

## Check output (`IB_methods_sheet-1_qx15_check.py`, exit 0)
```
max |series - images| over 200 points: 5.495167988667227e-05
max |leapfrog - series|: 8.329653582461738e-05
PASS
```

## Confidence
High.
