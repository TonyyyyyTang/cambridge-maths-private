# IB/methods/sheet-1/qx14: blind solution

**(i)** Neglect gravity, and use small slopes $|y_x|\ll1$. Then the tension is $T$ on both sides to first order, since its horizontal components $T\cos\theta=T(1+O(y_x^2))$ balance. At $x=0_+$ the string pulls the mass with transverse force $T\sin\theta\approx T\,y_x(0_+,t)$; at $x=0_-$ the string on the left pulls back with transverse force $-T\,y_x(0_-,t)$. Newton's second law for the mass, which moves with the string so has displacement $y(0,t)$, gives
$$M\left.\frac{d^2y}{dt^2}\right|_{x=0}=T\,y_x(0_+,t)-T\,y_x(0_-,t)=T\left[\frac{\partial y}{\partial x}\right]_{0_-}^{0_+}.$$
(Including a piece $[-\delta,\delta]$ of string of density $\mu$ adds only mass $2\mu\delta\to0$.) The string is unbroken, so $y$ is continuous at $x=0$ though $y_x$ is not.

**(ii)** Take $\omega>0$. Away from $x=0$, $(*)$ holds. All parts have frequency $\omega$, and nothing is incident from $+\infty$, so
$$y=\begin{cases}e^{i\omega(t-x/c)}+R\,e^{i\omega(t+x/c)},&x<0,\\ S\,e^{i\omega(t-x/c)},&x>0.\end{cases}$$
Continuity at $0$: $\;1+R=S$. Equation of motion:
$$-M\omega^2S=T\Bigl[-\frac{i\omega}cS-\Bigl(-\frac{i\omega}c+\frac{i\omega}cR\Bigr)\Bigr]=\frac{i\omega T}{c}(1-R-S).$$
So $1-R-S=i\lambda S$ with $\lambda=M\omega c/T$. Substituting $R=S-1$, $2-2S=i\lambda S$:
$$S=\frac{2}{2+i\lambda},\qquad R=\frac{-i\lambda}{2+i\lambda}.$$

With $\phi=\tan^{-1}(\lambda/2)\in(0,\pi/2)$, $2+i\lambda=\sqrt{4+\lambda^2}\,e^{i\phi}$, so (phases relative to the incident wave at $x=0$, negative meaning a lag)

| | amplitude | phase |
|---|---|---|
| transmitted | $\dfrac{2}{\sqrt{4+\lambda^2}}=\cos\phi$ | $-\phi=-\tan^{-1}(\lambda/2)$ |
| reflected | $\dfrac{\lambda}{\sqrt{4+\lambda^2}}=\sin\phi$ | $-\dfrac\pi2-\phi$ (equivalently $\pi+\tan^{-1}(2/\lambda)$ modulo $2\pi$) |

Check: $|R|^2+|S|^2=1$, i.e. the energy flux is conserved. The reflected wave always lags the transmitted one by $\pi/2$.

**Small $\lambda$** (light mass, low frequency or high tension): $S\approx1-\tfrac12i\lambda$, $R\approx-\tfrac12i\lambda$. The wave is transmitted almost unchanged, amplitude $1-\lambda^2/8+\cdots$, with a small phase lag $\lambda/2$. The reflected wave is weak, amplitude $\approx\lambda/2$, with phase $\approx-\pi/2$. As $\lambda\to0$ the mass has no effect.

**Large $\lambda$** (heavy mass, high frequency): $R\approx-1-2i/\lambda\to-1$, $S\approx-2i/\lambda\to0$. There is almost total reflection with phase change $\pi$ (sign reversal), as at a fixed end: the inertia of the mass keeps $x=0$ nearly at rest. The transmitted wave is weak, amplitude $\approx2/\lambda$, and lags by nearly $\pi/2$.

## Final results
- $S=\dfrac{2}{2+i\lambda}$: amplitude $2/\sqrt{4+\lambda^2}$, phase $-\tan^{-1}(\lambda/2)$.
- $R=-\dfrac{i\lambda}{2+i\lambda}$: amplitude $\lambda/\sqrt{4+\lambda^2}$, phase $-\pi/2-\tan^{-1}(\lambda/2)$.
- $\lambda\to0$: full transmission, $R\approx-i\lambda/2$. $\lambda\to\infty$: $R\to-1$, $S\approx-2i/\lambda$.

## Check output (`IB_methods_sheet-1_qx14_check.py`)
```
R = -lambda/(lambda - 2*I)  S = -2*I/(lambda - 2*I)
amplitudes, phases, energy balance, limits OK
time-domain max error 7.476245359461231e-07
```

## Confidence
High. Assumes $\omega>0$, gravity neglected.
