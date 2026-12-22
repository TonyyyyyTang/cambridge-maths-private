# IB Quantum Mechanics: whole-course audit, 2026-12-22

Claude Opus 5.6 auditing Codex (GPT) solutions, blind. Seed 20261202, 37 of 181 units.

| Measure | Rate |
|---|---|
| Substantive errors | 0/37 |
| Transcription errors | 0/37 |
| Minor issues | 10/37 |
| Of these, a step the question asks for is not carried out | 8/37 |

No full-course review is triggered. Repairs are pending; `report.yaml` has a drop-in fix for each question below.

## Questions to repair

- `IB/2002/P2/q9D` (requested step missing): All results are right: L_z F = hbar F and L^2 F = 6 hbar^2 F. The operator identity L^2 = -hbar^2 [r^2 Laplacian - D^2 - D] was rederived by hand and confirmed by sympy on a generic function; the stated breakdown (second-derivative terms r^2 Laplacian and -(D^2 - D), first-derivative terms D - 3D = -2D) is also right. The gap is that no derivative of F is ever computed, although the question asks to SHOW that F is an
- `IB/2006/P3/q16B` (requested step missing): All results are right. The general proof is valid: with u, v as defined, Im<u,v> = -(hbar/2) int (x-<x>)(|psi|^2)' dx = hbar/2, and the cutoff argument for the integration by parts is sound (the error is bounded by a constant times the integral of |psi|^2 over R<|x|<2R). Delta x = sqrt(1+hbar^2 t^2) and Delta p = hbar/2 were rederived by hand and with sympy. The question then says "hence verify explicitly that the un
- `IB/2011/P2/q17C` (requested step missing): All results are right and the proofs of hermiticity, of the inequality and of the equality case are valid. The gap is in the last request, to verify that the eigenvalues are consistent with BOTH results. The solution says:   "In the spherical-harmonic basis the difference of simultaneous eigenvalues is $\hbar^2[l(l+1)-m^2]\ge\hbar^2 l$, since $|m|\le l$. Equality is possible only at $l=0$, in agreement with the argum
- `IB/2017/P3/q16B` (requested step missing): All results are right: M=(hbar/2)|<x_2>|, L^2 psi = 2 hbar^2 psi, l=1, <L_3>=0. The commutator, every L_i x_j, L^2 psi and L_3 psi were rederived by hand and confirmed with sympy, and the Cauchy-Schwarz argument in (b) is valid. The gap is in (a), where the question says "Show that L_3 is Hermitian". The stored text only describes the calculation in words:   "integration by parts moves the derivatives to the conjugat
- `IB/2025/P4/q4C` (requested step missing): All results are right: E_{ijk}, the sine products, degeneracies 1 and 1 for a<b<c, and 1 and 2 for a<b=c. The question says "Derive the energy eigenvalues and eigenfunctions", and the derivation is only narrated:   "Separating variables makes each coordinate solve a one-dimensional Dirichlet problem. In a   side of length $L$ its nonzero eigenfunctions are $\sin(n\pi x/L)$ with positive integer $n$,   since a nonposi
- `IB/2026/P4/q15B` (requested step missing): All results are right. The amplitude D^{-1} = cos qa - (i/2)(k/q+q/k) sin qa, the values F = 1/3 and G = a sqrt(3m)/hbar, and the minima U_0 = hbar^2 pi^2 (n+1/2)^2/(3 m a^2) with T = 3/4 were rederived by hand. The transmission formula was also checked against a direct numerical solution of the four matching equations. The gap is in part (ii), which asks to SHOW the continuity equation. The stored text is   "Use $i\
- `IB/quantum-mechanics/sheet-1/qx05` (requested step missing): All results are right: kappa = mU/hbar^2, the normalised state and E = -mU^2/(2 hbar^2) were rederived by hand and confirmed in sympy, and the comment on the printed bound -U<E is correct (U=3, m=hbar=1 gives E=-9/2). The gap is in the first request, "Integrate the equation over the interval ... and hence deduce" the jump. The stored text is:   "Integration from $-\epsilon$ to $\epsilon$ then gives the stated derivat
- `IB/quantum-mechanics/sheet-3/q08` (requested step missing): All results are right: E=(2j+3/2) hbar omega for l=0; the equation for f; the powers l+1 and -l with E=(l+3/2) hbar omega and the inadmissible E=(1/2-l) hbar omega; the recurrence in s=y^2; E=(2n_r+l+3/2) hbar omega; and l=N,N-2,... The f equation, the reduction to g, and the Laguerre solutions (l,n_r = 0,1,2) were checked symbolically, and the growth argument for a non-terminating series is valid.
- `IB/2008/P2/q16A`: All results are right and every requested part is addressed, including the degenerate case b=0. The one unjustified step is the expansion on which the first inequality rests:   "write ... $c=i\langle[A,B]\rangle$ real. Then   $\|(A+i\lambda B)\psi\|^2=a+c\lambda+b\lambda^2\ge0$ for all real $\lambda$." Both the reality of c and the expansion are asserted. They hold only because A and B are Hermitian (the hypothesis g
- `IB/quantum-mechanics/sheet-3/q03`: All results are right, the hermiticity proof is valid, and the case b=0 is treated correctly. The gap is the expansion on which the whole deduction rests. The question says to consider ||(A+i lambda B)psi||^2 and deduce the inequality; the stored text only writes the outcome:   "For real $\lambda$,    \[0\leq\|(\hat A+i\lambda\hat B)\psi\|^2=a+\lambda c+\lambda^2 b .\]" The identity is true (checked by hand and on 20

Note: the suggested fix for `IB/quantum-mechanics/sheet-3/q08` is a set of list items; put it inside the solution's existing list. All other fixes pass the restricted-LaTeX check as they stand.
