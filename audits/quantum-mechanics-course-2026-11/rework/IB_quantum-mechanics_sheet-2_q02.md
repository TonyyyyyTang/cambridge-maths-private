Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

Transcription: ok (2025-26 sheet 2, page 1, question 2). The print reads $E<0$.

## Solution
The time-independent Schrödinger equation is
$$-\frac{\hbar^2}{2m}\chi''(x)-U\delta(x)\chi(x)=E\,\chi(x).$$
$\chi$ is continuous at $0$: a jump in $\chi$ would put a $\delta'$ in $\chi''$, which no other term could balance.

**Jump condition.** Integrating over $(-\epsilon,\epsilon)$,
$$-\frac{\hbar^2}{2m}[\chi'(\epsilon)-\chi'(-\epsilon)]-U\chi(0)=E\int_{-\epsilon}^{\epsilon}\chi\,dx.$$
$\chi$ is bounded near $0$, so the right side has modulus at most $2\epsilon|E|\sup|\chi|\to0$. Hence
$$\lim_{\epsilon\to0}[\chi'(\epsilon)-\chi'(-\epsilon)]=-\frac{2mU}{\hbar^2}\chi(0).$$

**Bound state.** For $x\ne0$, $\chi''=-\frac{2mE}{\hbar^2}\chi$. If $E\ge0$ the solutions on each half line are sinusoidal ($E>0$) or linear ($E=0$), and none but zero is normalisable. So $E=-\hbar^2\kappa^2/2m$ with $\kappa>0$, and $\chi$ is a combination of $e^{\pm\kappa x}$ on each side. Normalisability leaves $\chi=Be^{-\kappa x}$ for $x>0$ and $\chi=Ae^{\kappa x}$ for $x<0$. Continuity gives $A=B=\chi(0)$, and $A\neq0$ or else $\chi\equiv0$. The jump condition is
$$-2\kappa A=-\frac{2mU}{\hbar^2}A\quad\Longrightarrow\quad\kappa=\frac{mU}{\hbar^2}>0,$$
a single value, so there is exactly one bound state. Normalising, $1=2|A|^2\int_0^\infty e^{-2\kappa x}dx=|A|^2/\kappa$, so $A=\sqrt\kappa$ up to a phase.

## Final answers
$$\chi(x)=\frac{\sqrt{mU}}{\hbar}\,e^{-mU|x|/\hbar^2},\qquad E=-\frac{\hbar^2\kappa^2}{2m}=-\frac{mU^2}{2\hbar^2}.$$

## Check output
```
kappa = U*m/hbar**2  E = -U**2*m/(2*hbar**2)
PASS sheet-2 q02 delta well: unique bound state, energy, normalisation, square-well limit
```

Confidence: high.

Exposure: none.
