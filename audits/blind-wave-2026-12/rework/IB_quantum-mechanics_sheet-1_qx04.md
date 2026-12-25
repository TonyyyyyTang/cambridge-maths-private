# IB/quantum-mechanics/sheet-1/qx04 — blind solution

**Sketch of $V$.** Even, negative, a single smooth well: minimum $V(0)=-\hbar^2/m$ (flat there), increasing with $|x|$ to $0$ from below, $V\sim-\frac{4\hbar^2}{m}e^{-2|x|}$. $(\operatorname{sech}^2x)''=4\operatorname{sech}^2x-6\operatorname{sech}^4x$, so the inflections are at $\operatorname{sech}^2x=\frac23$, $x\approx\pm0.66$, where $V=-\frac{2\hbar^2}{3m}$.

**Factorisation.** $-\frac{\hbar^2}{2m}\psi''-\frac{\hbar^2}{m}\operatorname{sech}^2x\,\psi=E\psi$; multiplying by $2m/\hbar^2$,
\[ -\psi''-2\operatorname{sech}^2x\,\psi=\mathcal E\psi. \]
And
\[ A^\dagger A\psi=\Big(-\tfrac{d}{dx}+\tanh x\Big)(\psi'+\tanh x\,\psi)=-\psi''-\operatorname{sech}^2x\,\psi-\tanh x\,\psi'+\tanh x\,\psi'+\tanh^2x\,\psi=-\psi''-2\operatorname{sech}^2x\,\psi+\psi. \]
So the Schrödinger equation is equivalent to $A^\dagger A\psi=(\mathcal E+1)\psi$.

**Integration by parts.** With $\phi=A\psi$,
\[ \int\psi^*A^\dagger\phi\,dx=\int\psi^*(-\phi'+\tanh x\,\phi)dx=-[\psi^*\phi]_{-\infty}^\infty+\int(\psi'^*+\tanh x\,\psi^*)\phi\,dx=\int(A\psi)^*(A\psi)dx, \]
since $\tanh x$ is real and $\psi,\psi'\to0$ at $\pm\infty$ for a normalisable wavefunction (the usual assumption).
For eigenfunctions the assumption can be proved: $\psi\in L^2$ and $\psi''=-(2\operatorname{sech}^2x+\mathcal E)\psi\in L^2$. Then $\int_0^R|\psi'|^2=[\mathrm{Re}\,\psi^*\psi']_0^R-\mathrm{Re}\int_0^R\psi^*\psi''$; if the left side tended to $\infty$ so would $\mathrm{Re}\,\psi^*\psi'=\frac12(|\psi|^2)'$, contradicting $\psi\in L^2$. So $\psi'\in L^2$ (similarly on the left). Hence $(|\psi|^2)'$ and $(|\psi'|^2)'$ are integrable, $|\psi|^2,|\psi'|^2$ have limits at $\pm\infty$, and these are $0$ by integrability.

**Eigenvalues.** If $A^\dagger A\psi=\lambda\psi$ with $\int|\psi|^2=1$, then
\[ \lambda=\int\psi^*A^\dagger A\psi\,dx=\int|A\psi|^2dx\ge0. \]
For an energy eigenstate $\lambda=\mathcal E+1$, so $\mathcal E\ge-1$ for every bound state, in particular for the ground state.

**$\mathcal E=-1$ iff $A\psi_0=0$.** ($\psi_0$ a normalised wavefunction.)
- If $A\psi_0=0$ then $A^\dagger A\psi_0=0=(\mathcal E+1)\psi_0$ with $\mathcal E=-1$.
- If $\mathcal E=-1$ then $\int|A\psi_0|^2dx=\mathcal E+1=0$; the integrand is continuous and non-negative, so $A\psi_0=0$, i.e. $\psi_0'+\tanh x\,\psi_0=0$.

(Normalisability matters: the second-order equation at $\mathcal E=-1$ also has the solution $\operatorname{sech}x\int_0^x\cosh^2t\,dt$, which grows like $e^{|x|}$ and has $A\psi\neq0$, but it is not a wavefunction.)

**Solution.** $(\cosh x\,\psi_0)'=\cosh x(\psi_0'+\tanh x\,\psi_0)=0$, so $\psi_0=N\operatorname{sech}x$. $\int\operatorname{sech}^2x\,dx=[\tanh x]=2$, so $|N|^2=\frac12$ and, up to a phase,
\[ \psi_0(x)=\tfrac1{\sqrt2}\operatorname{sech}x. \]
It is normalisable, so the bound is attained: this is the ground state (unique up to phase), $\mathcal E=-1$, $E=-\dfrac{\hbar^2}{2m}$.

**Sketch of $\psi_0$.** Even, positive, no nodes; maximum $1/\sqrt2\approx0.71$ at $x=0$; $\psi_0''=\psi_0(1-2\operatorname{sech}^2x)$, so inflections at $\cosh x=\sqrt2$, $x\approx\pm0.88$, height $\frac12$ (these are the classical turning points, $V=E$); tails $\sim\sqrt2e^{-|x|}$.

## Final results
- $A^\dagger A=-d^2/dx^2-2\operatorname{sech}^2x+1$; $\lambda=\int|A\psi|^2\ge0$; $\mathcal E\ge-1$.
- $\psi_0=\frac1{\sqrt2}\operatorname{sech}x$, $\mathcal E=-1$, $E=-\hbar^2/2m$.

## Check output
```
A+A = -d^2 - 2 sech^2 + 1: OK
A psi0 = 0, norm = 1.0
lowest numerical curly-E: [-1.00000097  0.00682956  0.0272995 ]  max |psi-psi0| = 1.06e-06
by parts: (2.890267682 + 0.0j) 2.890267682
```
Confidence: high. Statement: consistent; "wavefunction" must mean normalisable (and decaying) for the by-parts identity and the "iff".
