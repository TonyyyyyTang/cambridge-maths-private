# IB/quantum-mechanics/sheet-1/q10: blind rework

## Condition on $\gamma$
Schrödinger's equation is $i\hbar\psi_t=-\frac{\hbar^2}{2m}\psi_{xx}$. For $\psi=C\gamma^{-1/2}e^{-x^2/2\gamma}$ (with $C\neq0$, $\gamma\ne0$ and a continuous branch of the root),
$$\psi_t=\dot\gamma\left(\frac{x^2}{2\gamma^2}-\frac1{2\gamma}\right)\psi,\qquad
\psi_x=-\frac x\gamma\psi,\qquad \psi_{xx}=\left(\frac{x^2}{\gamma^2}-\frac1\gamma\right)\psi .$$
Hence
$$i\hbar\psi_t+\frac{\hbar^2}{2m}\psi_{xx}=\frac{x^2-\gamma}{2\gamma^2}\left(i\hbar\dot\gamma+\frac{\hbar^2}m\right)\psi .$$
$\psi$ never vanishes, and at each $t$ the factor $x^2-\gamma$ is non-zero for some real $x$. So $\psi$ is a solution **if and only if**
$$i\hbar\dot\gamma=-\frac{\hbar^2}m,\quad\text{i.e.}\quad \boxed{\dot\gamma=\frac{i\hbar}m}.$$
With $\gamma(0)=\alpha$,
$$\boxed{\gamma(t)=\alpha+\frac{i\hbar t}m}.$$
Its real part is $\alpha>0$, so $\gamma\neq0$, the principal branch of $\gamma^{-1/2}$ is smooth, and $\mathrm{Re}(1/\gamma)>0$, so $\psi$ is normalisable.

## Probability density
$|\gamma|^2=\alpha^2+\hbar^2t^2/m^2$ and $\frac1\gamma+\frac1{\bar\gamma}=\frac{2\alpha}{|\gamma|^2}$, so
$$P(x,t)=|\psi|^2=\frac{|C|^2}{|\gamma|}\exp\left(-\frac{x^2}2\Big(\frac1\gamma+\frac1{\bar\gamma}\Big)\right)
=\frac{|C|^2}{\sqrt{\alpha^2+\hbar^2t^2/m^2}}\exp\left(-\frac{\alpha x^2}{\alpha^2+\hbar^2t^2/m^2}\right).$$
From $\int e^{-\kappa x^2}dx=\sqrt{\pi/\kappa}$ with $\kappa=\alpha/|\gamma|^2$,
$$\int P\,dx=\frac{|C|^2}{|\gamma|}\,|\gamma|\sqrt{\frac\pi\alpha}=|C|^2\sqrt{\frac\pi\alpha},$$
independent of $t$, as it must be. So we may take
$$\boxed{C=\left(\frac\alpha\pi\right)^{1/4}}$$
(unique up to a constant phase), and
$$P(x,t)=\sqrt{\frac{\alpha}{\pi(\alpha^2+\hbar^2t^2/m^2)}}\;\exp\left(-\frac{\alpha x^2}{\alpha^2+\hbar^2t^2/m^2}\right).$$

## Behaviour
$P$ is always a Gaussian centred at $x=0$ (so $\langle x\rangle=0$) with total probability 1 and
$$(\Delta x)^2=\frac{\alpha^2+\hbar^2t^2/m^2}{2\alpha}.$$
As $t>0$ increases it spreads and its peak falls. For $t\gg m\alpha/\hbar$ the width is $\Delta x\approx\hbar t/(m\sqrt{2\alpha})$, growing linearly, and $P(0,t)\approx\frac m{\hbar t}\sqrt{\alpha/\pi}\to0$, so $P(x,t)\to0$ at each fixed $x$. The narrower the initial packet (smaller $\alpha$), the faster the spreading, consistent with a larger momentum uncertainty.

## Final results
- Condition: $\dot\gamma=i\hbar/m$; $\gamma=\alpha+i\hbar t/m$.
- $P$ as displayed; $C=(\alpha/\pi)^{1/4}$.
- Centred Gaussian spreading with $(\Delta x)^2=\frac1{2\alpha}(\alpha^2+\hbar^2t^2/m^2)$, peak decaying like $1/t$.

## Check output (`IB_quantum-mechanics_sheet-1_q10_check.py`, exit 0)
```
0 [2.2220330802983546e-16, 2.220446049250313e-16, 0.0, 0.0]
0.7 [2.355138688025663e-16, 2.220446049250313e-16, 0.0, 0.0]
3.0 [2.0206364052201326e-16, 6.938893903907228e-17, 0.0, 3.552713678800501e-15]
PASS
```

## Confidence
High.
