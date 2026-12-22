Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/quantum-mechanics/sheet-1/q09

Transcription: compared with page 2 of the archived PDF; ok. "Example 8" is printed on the same page and I read it there: TISE $-\frac{\hbar^2}{2m}\chi''+\frac12Kx^2\chi=E\chi$, with $\chi_0=C_0e^{-x^2/2\alpha}$ and $\chi_1=C_1xe^{-x^2/2\alpha}$.

## Solution

**Energies from Example 8.** For $\chi_0$: $\chi_0''=\left(\frac{x^2}{\alpha^2}-\frac1\alpha\right)\chi_0$. For $\chi_1$: $\chi_1''=\left(\frac{x^2}{\alpha^2}-\frac3\alpha\right)\chi_1$. The $x^2$ terms match when $\frac{\hbar^2}{2m\alpha^2}=\frac K2$, i.e. $\alpha=\hbar/\sqrt{mK}$. Then, with $\omega=\sqrt{K/m}$,
$$E_0=\frac{\hbar^2}{2m\alpha}=\tfrac12\hbar\omega,\qquad E_1=\frac{3\hbar^2}{2m\alpha}=\tfrac32\hbar\omega .$$

**Time-dependent equation.**
$$i\hbar\frac{\partial\psi}{\partial t}=-\frac{\hbar^2}{2m}\frac{\partial^2\psi}{\partial x^2}+\frac12Kx^2\psi .$$

If $\hat H\chi_n=E_n\chi_n$ then $\chi_ne^{-iE_nt/\hbar}$ solves this, and the equation is linear, so $\sum c_n\chi_ne^{-iE_nt/\hbar}$ is the solution with initial value $\sum c_n\chi_n$. Hence:

(i) $\psi=\chi_0(x)e^{-i\omega t/2}$.

(ii) $\psi=\chi_1(x)e^{-3i\omega t/2}$.

(iii) $\psi=\frac12\left(\sqrt3\,\chi_0(x)e^{-i\omega t/2}-i\chi_1(x)e^{-3i\omega t/2}\right)$.

**Recurrence in case (iii).** Two wavefunctions represent the same physical state exactly when one is a non-zero constant multiple of the other. So we need $\psi(x,T)=\lambda\psi(x,0)$ for all $x$. As $\chi_0$ (even) and $\chi_1$ (odd) are linearly independent and both coefficients are non-zero, this holds if and only if
$$e^{-i\omega T/2}=\lambda=e^{-3i\omega T/2}\iff e^{-i\omega T}=1\iff \omega T\in2\pi\mathbb Z .$$
The first positive time is
$$T=\frac{2\pi}\omega=2\pi\sqrt{\frac mK}=\frac{2\pi\hbar}{E_1-E_0},$$
the classical period. Then $\lambda=e^{-i\pi}=-1$, so $\psi(x,T)=-\psi(x,0)$: the same state, although the wavefunction itself first returns to its initial value at $2T$.

## Final answers
- TDSE as above; $E_0=\frac12\hbar\sqrt{K/m}$, $E_1=\frac32\hbar\sqrt{K/m}$.
- (i) $\chi_0e^{-i\omega t/2}$; (ii) $\chi_1e^{-3i\omega t/2}$; (iii) $\frac12(\sqrt3\chi_0e^{-i\omega t/2}-i\chi_1e^{-3i\omega t/2})$, $\omega=\sqrt{K/m}$.
- $T=2\pi\sqrt{m/K}$, with $\psi(x,T)=-\psi(x,0)$.

## Check output
```
PASS TDSE and initial data for (i)-(iii); first equivalent time T = 2 pi sqrt(m/K), psi(T) = -psi(0)
```

Confidence: high.

Exposure: none.
