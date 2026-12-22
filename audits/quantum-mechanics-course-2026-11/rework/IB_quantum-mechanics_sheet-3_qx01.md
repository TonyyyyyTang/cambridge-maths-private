Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/quantum-mechanics/sheet-3/qx01

Transcription against the print (2006-07 sheet 3, p. 1, Q3): ok.

## Solution

Let the particle have mass $m$ (for the deuteron, the reduced mass) and $\psi=\psi(r)$, $u=r\psi$. The hint turns the Schrödinger equation into
$$-\frac{\hbar^2}{2m}u''+U(r)u=Eu\quad(r>0),\qquad u(0)=0,\qquad \int_0^\infty|u|^2dr<\infty .$$
The condition $u(0)=0$ holds because otherwise $\psi\sim u(0)/r$, and $\nabla^2(1/r)=-4\pi\delta^3(\mathbf x)$ is not balanced by anything. $u$ and $u'$ are continuous at $r=a$ (finite jump in $U$), equivalently $\psi,\psi'$ are.

**Range of $E$.** If $E>0$, $u$ is a non-zero sinusoid for $r>a$ (zero there would force $u\equiv0$); if $E=0$, $u$ is linear there: neither is normalisable. If $E\le-U_0$, then $u\propto\sinh qr$ (or $r$) inside, with $u'/u>0$ at $a$, while outside $u\propto e^{-\kappa r}$ has $u'/u=-\kappa<0$: no match. So $-U_0<E<0$. Set
$$k=\frac{\sqrt{2m(U_0+E)}}\hbar>0,\qquad \kappa=\frac{\sqrt{-2mE}}\hbar>0 .$$

**Solutions.** $u=A\sin kr$ for $r<a$ (from $u(0)=0$), $u=Be^{-\kappa r}$ for $r>a$ (dropping $e^{\kappa r}$). Matching:
$$A\sin ka=Be^{-\kappa a},\qquad kA\cos ka=-\kappa Be^{-\kappa a}\ \Rightarrow\ \boxed{k\cot ka=-\kappa}$$
($\sin ka\ne0$, since otherwise $B=0$ and then $A=0$).

With $\xi=ka$, $\eta=\kappa a$:
$$\eta=-\xi\cot\xi,\qquad \xi^2+\eta^2=\xi_0^2:=\frac{2mU_0a^2}{\hbar^2},\qquad \xi,\eta>0 .\qquad(*)$$
Each intersection of the curve with the circle gives $E=-\hbar^2\eta^2/2ma^2=-U_0+\hbar^2\xi^2/2ma^2$ and
$$\psi(r)=\begin{cases}A\,\dfrac{\sin kr}{r}&r<a\\[2mm]A\sin(ka)\,\dfrac{e^{-\kappa(r-a)}}{r}&r>a\end{cases}\qquad |A|^2=\frac{\kappa}{2\pi(1+\kappa a)} .$$
(Normalisation: $4\pi\int_0^\infty|u|^2dr=1$; using $\cos ka=-\frac\kappa k\sin ka$ and $\sin^2ka=k^2/(k^2+\kappa^2)$ the integral is $\frac12|A|^2(a+1/\kappa)$.)

**Counting.** $-\xi\cot\xi>0$ exactly for $\xi\in((n+\frac12)\pi,(n+1)\pi)$, $n=0,1,2,\dots$ On each such interval its derivative is $(\xi-\sin\xi\cos\xi)/\sin^2\xi>0$, and it rises from $0$ to $\infty$. So $\xi^2+\xi^2\cot^2\xi$ increases strictly from $(n+\frac12)^2\pi^2$ to $\infty$, and there is exactly one solution of $(*)$ in the interval if $\xi_0>(n+\frac12)\pi$, none otherwise. The number of spherically symmetric bound states is the number of $n\ge0$ with $(n+\frac12)\pi<\xi_0$.

**Is there always a bound state?** No. One exists iff $\xi_0>\pi/2$, i.e.
$$U_0>\frac{\pi^2\hbar^2}{8ma^2}.$$
At equality the solution has $E=0$, $u$ constant outside, $\psi\propto1/r$, which is not normalisable, so this is not a bound state.

*Nor is there a non-spherical one when $U_0\le\pi^2\hbar^2/8ma^2$.* For a component with angular momentum $\ell$ and radial function $u$, $u(0)=0$,
$$\langle H\rangle=\int_0^\infty\left[\frac{\hbar^2}{2m}\left(|u'|^2+\frac{\ell(\ell+1)}{r^2}|u|^2\right)+U|u|^2\right]dr\ \ge\ \frac{\hbar^2}{2m}\int_0^a|u'|^2dr-U_0\int_0^a|u|^2dr\ \ge\ \left(\frac{\hbar^2\pi^2}{8ma^2}-U_0\right)\int_0^a|u|^2dr\ \ge0,$$
using $\int_0^a|u'|^2\ge(\pi/2a)^2\int_0^a|u|^2$ for $u(0)=0$ (the lowest eigenvalue of $-d^2/dr^2$ with $u(0)=u'(a)=0$). A bound state needs $\langle H\rangle=E<0$. This contrasts with the one-dimensional well, which always has an even bound state; here $u(0)=0$ selects only the odd states.

## Final answers
$u=r\psi$: $A\sin kr$ inside, $Be^{-\kappa r}$ outside; $k\cot ka=-\kappa$ with $k^2+\kappa^2=2mU_0/\hbar^2$. Not always a bound state: need $U_0>\pi^2\hbar^2/8ma^2$ (strict).

## Check output
```
threshold xi0 = pi/2; number of s states = ceil(xi0/pi - 1/2) checked against finite differences; norm OK
PASS qx01
```

Confidence: high.

Exposure: none.
