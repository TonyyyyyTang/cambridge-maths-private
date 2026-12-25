# IB_quantum-mechanics_sheet-1_q06: blind solution

The $\chi_n$ are eigenstates of the Hermitian operator $\hat H$; take them orthonormal and complete (automatic orthogonality if the energies are distinct). 

**Eigenvalues.** Let $\psi=\sum c_n\chi_n\ne0$ with $\hat Q\psi=q\psi$. Since $\hat Q\psi=c_2\chi_1+c_1\chi_2$, comparing coefficients gives
$$c_2=qc_1,\quad c_1=qc_2,\quad 0=qc_n\ (n>2).$$
- If $q\neq0$: $c_n=0$ for $n>2$, and $c_1=q^2c_1$, $c_2=q^2c_2$. As $c_1,c_2$ are not both zero, $q^2=1$, so $q=\pm1$ and $c_2=\pm c_1$. Both values occur, and each eigenspace is one-dimensional.
- If $q=0$: $c_1=c_2=0$, so the zero eigenspace is spanned by $\chi_3,\chi_4,\dots$.

Normalising ($|c_1|^2+|c_2|^2=1$), up to an arbitrary phase,
$$\chi_\pm=\tfrac1{\sqrt2}(\chi_1\pm\chi_2),\qquad \hat Q\chi_\pm=\tfrac1{\sqrt2}(\chi_2\pm\chi_1)=\pm\chi_\pm .$$

**Energy expectation.** $\hat H\chi_\pm=\frac1{\sqrt2}(E_1\chi_1\pm E_2\chi_2)$, so by orthonormality
$$\langle\hat H\rangle_\pm=\tfrac12\left(E_1+(\pm1)^2E_2\right)=\tfrac12(E_1+E_2)\quad\text{in both states.}$$

**Repeated measurement.** The eigenvalue $+1$ is non-degenerate, so after the result $+1$ at time zero the state is $\Psi(0)=\chi_+$ (up to phase). Undisturbed evolution under $i\hbar\,\partial_t\Psi=\hat H\Psi$ gives
$$\Psi(t)=\tfrac1{\sqrt2}\left(e^{-iE_1t/\hbar}\chi_1+e^{-iE_2t/\hbar}\chi_2\right).$$
The amplitude for $+1$ is $(\chi_+,\Psi(t))=\frac12\left(e^{-iE_1t/\hbar}+e^{-iE_2t/\hbar}\right)=e^{-i(E_1+E_2)t/2\hbar}\cos\frac{(E_2-E_1)t}{2\hbar}$. Hence
$$P(+1\text{ at }t)=\cos^2\frac{(E_2-E_1)t}{2\hbar}=\tfrac12\Big(1+\cos\frac{(E_2-E_1)t}{\hbar}\Big).$$
At $T=\pi\hbar/(E_2-E_1)$ the argument is $\pi/2$ and the probability is $0$. (Then $\Psi(T)=e^{-iE_1T/\hbar}\chi_-$, since $e^{-i(E_2-E_1)T/\hbar}=-1$, so the result is certainly $-1$.) At $t=0$ the probability is 1, as it should be.

## Final results
- Eigenvalues $\pm1$ (each simple) and $0$; $\chi_\pm=(\chi_1\pm\chi_2)/\sqrt2$.
- $\langle\hat H\rangle=(E_1+E_2)/2$ in both.
- $P=\cos^2\big((E_2-E_1)t/2\hbar\big)$, zero at $T=\pi\hbar/(E_2-E_1)$.

Confidence: high. Statement: orthogonality of the $\chi_n$ is assumed, not stated (relevant only if energies are degenerate). No misprint found.

## Check output
```
eigenvalues of Q (5-level truncation): [-1.  0.  0.  0.  1.]
components chi+ [0.70710678 0.70710678 0.         0.         0.        ] chi- [-0.70710678  0.70710678  0.          0.          0.        ]
P(+1 at T) = 7.703719777548943e-32   P(-1 at T) = 0.9999999999999996
ALL PASS
```
