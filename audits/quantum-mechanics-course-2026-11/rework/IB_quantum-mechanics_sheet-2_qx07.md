Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/quantum-mechanics/sheet-2/qx07

Transcription against the print (2020-21 sheet 2, p. 2, Q9): ok.

## Solution

The $\chi_n$ are orthonormal (eigenstates of the hermitian $\hat H$; $E_1\ne E_2$ makes $\chi_1\perp\chi_2$, and within any degenerate level an orthogonal basis is taken) and complete.

**Eigenvalues.** Let $\psi=\sum c_n\chi_n\neq0$ and $\hat Q\psi=\lambda\psi$. Since $\hat Q\psi=c_1\chi_2+c_2\chi_1$, comparing coefficients gives
$$c_2=\lambda c_1,\quad c_1=\lambda c_2,\quad \lambda c_n=0\ (n>2).$$
If $\lambda\ne0$ then $c_n=0$ for $n>2$, and $c_1=\lambda^2c_1$ with $c_1\neq0$ (else $c_2=0$ too), so $\lambda=\pm1$ and $c_2=\pm c_1$. If $\lambda=0$ then $c_1=c_2=0$: the zero eigenspace is spanned by $\chi_n$, $n>2$. So the eigenvalues are $\pm1$, each non-degenerate, and $0$. As $\|\chi_1\pm\chi_2\|^2=2$,
$$\chi_\pm=\tfrac1{\sqrt2}(\chi_1\pm\chi_2)\quad\text{(up to a phase)}.$$

**Energy.** $\langle\hat H\rangle_\pm=\tfrac12(\chi_1\pm\chi_2,\,E_1\chi_1\pm E_2\chi_2)=\tfrac12(E_1+E_2)$ in both states.

**Repeated measurement.** The eigenvalue $+1$ is non-degenerate, so after the result $+1$ the state is $\Psi(0)=\chi_+$. Then
$$\Psi(t)=\tfrac1{\sqrt2}\left(e^{-iE_1t/\hbar}\chi_1+e^{-iE_2t/\hbar}\chi_2\right),\qquad (\chi_+,\Psi(t))=\tfrac12\left(e^{-iE_1t/\hbar}+e^{-iE_2t/\hbar}\right)=e^{-i(E_1+E_2)t/2\hbar}\cos\frac{(E_2-E_1)t}{2\hbar},$$
$$P(+1\text{ at }t)=\cos^2\frac{(E_2-E_1)t}{2\hbar}=\tfrac12\left[1+\cos\frac{(E_2-E_1)t}{\hbar}\right].$$
At $T=\pi\hbar/(E_2-E_1)$ this is $\cos^2(\pi/2)=0$. (Then $\Psi(T)=e^{-iE_1T/\hbar}\chi_-$, so the result is certainly $-1$.)

## Final answers
$\chi_\pm=(\chi_1\pm\chi_2)/\sqrt2$; $\langle\hat H\rangle=(E_1+E_2)/2$ in each; $P=\cos^2((E_2-E_1)t/2\hbar)$; $P(T)=0$.

## Check output
```
eigenvalues +1,-1,0; <H>=(E1+E2)/2; P=cos^2((E2-E1)t/2hbar); P(T)=0
PASS qx07
```

Confidence: high.

Exposure: none.
