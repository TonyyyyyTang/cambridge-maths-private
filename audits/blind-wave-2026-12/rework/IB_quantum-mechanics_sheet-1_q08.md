# IB/quantum-mechanics/sheet-1/q08 - blind solution

**Ground state.** Let $\chi_0=C_0e^{-x^2/2\alpha}$. Then $\chi_0'=-\frac{x}{\alpha}\chi_0$ and $\chi_0''=\left(\frac{x^2}{\alpha^2}-\frac1\alpha\right)\chi_0$. The equation holds iff, for all $x$,
\[
-\frac{\hbar^2}{2m}\Big(\frac{x^2}{\alpha^2}-\frac1\alpha\Big)+\tfrac12Kx^2=E .
\]
The $x^2$ coefficient gives $\alpha^2=\hbar^2/(mK)$. Normalisability requires $\alpha>0$, so
\[
\alpha=\frac{\hbar}{\sqrt{mK}} .
\]
The constant term gives $E_0=\dfrac{\hbar^2}{2m\alpha}=\tfrac12\hbar\sqrt{K/m}$.

**First excited state.** Let $\chi_1=C_1xe^{-x^2/2\alpha}$. Then $\chi_1'=C_1\left(1-\frac{x^2}\alpha\right)e^{-x^2/2\alpha}$ and
\[
\chi_1''=C_1\Big(-\frac{2x}{\alpha}-\frac x\alpha+\frac{x^3}{\alpha^2}\Big)e^{-x^2/2\alpha}=\Big(\frac{x^2}{\alpha^2}-\frac3\alpha\Big)\chi_1 .
\]
The $x^2$ terms cancel for the same $\alpha$, leaving $E_1=\dfrac{3\hbar^2}{2m\alpha}=\tfrac32\hbar\sqrt{K/m}$.

Both functions are smooth, non-zero and square integrable (Gaussian decay), so they are genuine bound states. With $\omega=\sqrt{K/m}$: $E_0=\frac12\hbar\omega$, $E_1=\frac32\hbar\omega=3E_0$.

**Sketch** (taking $C_0,C_1>0$).
- $U=\frac12Kx^2$: upward parabola, minimum $0$ at $x=0$, even.
- $\chi_0$: even, positive, no zeros; single maximum $C_0$ at $x=0$; inflexions at $x=\pm\sqrt\alpha$; tends to $0$ as $|x|\to\infty$.
- $\chi_1$: odd, one zero at $x=0$; maximum $C_1\sqrt{\alpha/e}$ at $x=\sqrt\alpha$, minimum $-C_1\sqrt{\alpha/e}$ at $x=-\sqrt\alpha$; inflexions at $x=0,\pm\sqrt{3\alpha}$; tends to $0$.
- The outer inflexions are the classical turning points $U(x)=E$: $U(\pm\sqrt\alpha)=E_0$ and $U(\pm\sqrt{3\alpha})=E_1$. The wavefunctions oscillate inside them and decay outside.

## Final results
- $\alpha=\hbar/\sqrt{mK}$
- $E_0=\frac12\hbar\sqrt{K/m}$, $E_1=\frac32\hbar\sqrt{K/m}$

Confidence: high. Statement: no problem found (the sign of $\alpha$ is fixed by normalisability).

## Check output (IB_quantum-mechanics_sheet-1_q08_check.py)
```
numerical levels [1.12583243 3.37749612] predicted [1.1258330249197703, 3.3774990747593114]
stationary [-sqrt(hbar)/(K**(1/4)*m**(1/4)), sqrt(hbar)/(K**(1/4)*m**(1/4))] inflexion [0, -sqrt(3)*sqrt(hbar)/(K**(1/4)*m**(1/4)), sqrt(3)*sqrt(hbar)/(K**(1/4)*m**(1/4))]
PASS
```
