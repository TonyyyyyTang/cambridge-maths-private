# IB/quantum-mechanics/sheet-2/qx06: independent solution

Write $\kappa=2m/\hbar^2$. Both functions satisfy $\psi''=\kappa(V-E)\psi$ with $V$, $E$ real.

**The Wronskian is constant.** Let $W=\psi_1\psi_2'-\psi_2\psi_1'$. Then
$$W'=\psi_1\psi_2''-\psi_2\psi_1''=\kappa(V-E)(\psi_1\psi_2-\psi_2\psi_1)=0 .$$
(At a finite jump of $V$, $\psi_i,\psi_i'$ are continuous, so $W$ is. At a delta function in $V$, $[\psi_i']\propto\psi_i$ with the same constant, so the jump of $W$ is $\propto\psi_1\psi_2-\psi_2\psi_1=0$.) So $W$ is constant.

**The constant is zero.** For normalisable states $\psi_i\to0$ and $\psi_i'\to0$ as $x\to\infty$, so $W=0$.

*Justification of the limit.* Assume only that $V$ is bounded below for large $x$, so $\kappa(V-E)\ge-C$ for $x\ge X_0$. Let $r=|\psi|^2$. Then $r''=2|\psi'|^2+2\kappa(V-E)|\psi|^2\ge2|\psi'|^2-2Cr$, so
$$r'(X)\ge r'(X_0)+2\int_{X_0}^X|\psi'|^2dx-2C\int_{X_0}^{X}r\,dx .$$
The last integral is bounded. If $\int^\infty|\psi'|^2=\infty$ then $r'(X)\to\infty$, so $r\to\infty$, contradicting normalisability. Hence $\psi'$ as well as $\psi$ is square integrable near $+\infty$, and by Cauchy–Schwarz $W=\psi_1\psi_2'-\psi_2\psi_1'$ is integrable on $(X_0,\infty)$. A constant integrable on a half-line is $0$.

**Proportionality.** Fix a point $x_0$. $W(x_0)=0$ says the vectors $(\psi_1,\psi_1')$ and $(\psi_2,\psi_2')$ at $x_0$ are linearly dependent: there are constants $(\alpha,\beta)\ne(0,0)$ such that $\chi=\alpha\psi_1+\beta\psi_2$ has $\chi(x_0)=\chi'(x_0)=0$. As $\chi$ solves the same linear second-order ODE, uniqueness gives $\chi\equiv0$. Neither $\psi_i$ is identically zero, so $\alpha,\beta$ are both non-zero and $\psi_2=-(\alpha/\beta)\psi_1$. $\blacksquare$

(This avoids dividing by zeros of $\psi_1$; where $\psi_1\neq0$ it is the statement $(\psi_2/\psi_1)'=W/\psi_1^2=0$.)

**Physical meaning.** Proportional wavefunctions represent the same physical state (after normalisation they differ only by a constant phase, which affects no probability or expectation value). So bound-state energy levels in one dimension are **non-degenerate**: the energy fixes the bound state completely.

**Real wavefunctions: yes.** Take the complex conjugate of the equation; $V$ and $E$ are real, so $\psi^*$ is also a normalisable eigenfunction with energy $E$. By the result, $\psi^*=\lambda\psi$ with $\lambda$ constant; taking moduli $|\lambda|=1$, so $\lambda=e^{2i\alpha}$ with $\alpha$ real. Then $\phi=e^{i\alpha}\psi$ satisfies
$$\phi^*=e^{-i\alpha}\psi^*=e^{-i\alpha}e^{2i\alpha}\psi=\phi,$$
so $\phi$ is real, has the same norm, and represents the same state. (Hence the probability current is zero in a bound state.)

**Scope.**
- Normalisability is essential: the free particle has independent $e^{\pm ikx}$ at one energy, with $W\ne0$; these are not proportional to a real function.
- The potential must not cut the line into disconnected pieces. With an impenetrable barrier (infinite $V$ on an interval) between two identical wells, there are two independent bound states of equal energy; uniqueness through the barrier fails. (A real basis still exists.)
- $V$ must not tend to $-\infty$ too fast at both ends. For $V=-x^4$ (units $\hbar^2/2m=1$), $E=0$, both independent solutions, built from $\sqrt{|x|}J_{\pm1/6}(|x|^3/3)$, decay like $1/|x|$ and are square integrable, yet $W\neq0$. The usual course assumption (derivatives also vanish at infinity) excludes this; the argument above shows $V$ bounded below at one end suffices.

## Final results
- $W'=0$, $W\to0$, so $W\equiv0$ and $\psi_2=c\,\psi_1$.
- 1D bound-state levels are non-degenerate.
- Yes, $\psi$ can always be made real by a constant phase.

## Check output (`IB_quantum-mechanics_sheet-2_qx06_check.py`)
```
W'=0: ok
x^2: psi1(4)=3.355e-04 (bound) psi2(4)=3.856e+02 (grows); W(4)=1.000000
-x^4, data [1, 0] : sup|x psi| on [2,20]=1.157, int psi^2 to 5,10,20 = 1.6369 1.7036 1.7371
-x^4, data [0, 1] : sup|x psi| on [2,20]=1.728, int psi^2 to 5,10,20 = 1.6752 1.8250 1.8998
```

## Confidence
High.
