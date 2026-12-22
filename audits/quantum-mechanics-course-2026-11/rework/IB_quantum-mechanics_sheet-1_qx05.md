Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

Transcription: ok (2020-21 sheet 1, page 2, question 9). The print does read $-U<E<0$.

## Solution
The time-independent Schrödinger equation is
$$-\frac{\hbar^2}{2m}\psi''(x)-U\delta(x)\psi(x)=E\,\psi(x).$$
$\psi$ is continuous at $0$: a jump in $\psi$ would put a $\delta'$ in $\psi''$, which no other term could balance.

**Jump condition.** Integrating over $(-\epsilon,\epsilon)$,
$$-\frac{\hbar^2}{2m}[\psi'(\epsilon)-\psi'(-\epsilon)]-U\psi(0)=E\int_{-\epsilon}^{\epsilon}\psi\,dx.$$
$\psi$ is bounded near $0$, so the right side has modulus at most $2\epsilon|E|\sup|\psi|\to0$. Hence
$$\lim_{\epsilon\to0}[\psi'(\epsilon)-\psi'(-\epsilon)]=-\frac{2mU}{\hbar^2}\psi(0).$$

**Bound state.** For $x\ne0$, $\psi''=-\frac{2mE}{\hbar^2}\psi$. If $E\ge0$ the solutions on each half line are sinusoidal ($E>0$) or linear ($E=0$), and none but zero is normalisable. So $E=-\hbar^2\kappa^2/2m$ with $\kappa>0$, and $\psi$ is a combination of $e^{\pm\kappa x}$ on each side. Normalisability leaves $\psi=Be^{-\kappa x}$ for $x>0$ and $\psi=Ae^{\kappa x}$ for $x<0$. Continuity gives $A=B=\psi(0)$, and $A\neq0$ or else $\psi\equiv0$. The jump condition is
$$-2\kappa A=-\frac{2mU}{\hbar^2}A\quad\Longrightarrow\quad\kappa=\frac{mU}{\hbar^2}>0,$$
a single value, so there is exactly one bound state. Normalising, $1=2|A|^2\int_0^\infty e^{-2\kappa x}dx=|A|^2/\kappa$, so $A=\sqrt\kappa$ up to a phase.

**Remark on the printed range.** Since $\delta(x)$ has dimension 1/length, $U$ here is energy times length, so $-U<E$ is not dimensionally meaningful. As a comparison of numbers in chosen units it holds only when $mU<2\hbar^2$. The derivation uses and proves only $E<0$; the printed lower bound is an error in the question and does not affect the answer.

## Final answers
$$\psi(x)=\frac{\sqrt{mU}}{\hbar}\,e^{-mU|x|/\hbar^2},\qquad E=-\frac{\hbar^2\kappa^2}{2m}=-\frac{mU^2}{2\hbar^2}.$$

## Check output
```
kappa = U*m/hbar**2  E = -U**2*m/(2*hbar**2)
PASS delta well: unique bound state, energy, normalisation, square-well limit
```

Confidence: high.

Exposure: none.
