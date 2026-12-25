# IB/quantum-mechanics/sheet-2/qx03 — blind solution (Claude Opus 5.6)

Notation: $(\phi,\psi)=\int\phi^*\psi\,dx$ (or $d^3x$), linear in the second slot, antilinear in the first, with $(\phi,\psi)^*=(\psi,\phi)$. Wavefunctions are taken to be normalisable, in the domains of the operators and products used, and to vanish fast enough at infinity.

**Definition.** $A$ is Hermitian if $(\phi,A\psi)=(A\phi,\psi)$ for all such $\phi,\psi$, i.e. $\int\phi^*(A\psi)\,dx=\int(A\phi)^*\psi\,dx$; equivalently $A^\dagger=A$, where $(\phi,A\psi)=(A^\dagger\phi,\psi)$.

**Expectation is real.** For $\psi\neq0$, $\langle A\rangle_\psi=(\psi,A\psi)/(\psi,\psi)$, and $(\psi,\psi)>0$ is real. Then
$$(\psi,A\psi)^*=(A\psi,\psi)=(\psi,A\psi),$$
the first step by conjugate symmetry, the second by Hermiticity with $\phi=\psi$. So $\langle A\rangle_\psi\in\mathbb R$.

**$i[A_1,A_2]$ is Hermitian.** $A_1,A_2$ are linear and Hermitian. Applying Hermiticity twice,
$$(\phi,A_1A_2\psi)=(A_1\phi,A_2\psi)=(A_2A_1\phi,\psi),\qquad(\phi,A_2A_1\psi)=(A_1A_2\phi,\psi).$$
Subtract: $(\phi,[A_1,A_2]\psi)=(-[A_1,A_2]\phi,\psi)$. Multiply by $i$ and use $c(\chi,\psi)=(c^*\chi,\psi)$ with $c=i$, $c^*=-i$:
$$(\phi,i[A_1,A_2]\psi)=\big((-i)(-[A_1,A_2])\phi,\psi\big)=(i[A_1,A_2]\phi,\psi).$$
Hence $i[A_1,A_2]$ is Hermitian. (Without the $i$ the commutator is anti-Hermitian. Example: $i[x,p]=i(i\hbar)=-\hbar$, real as required.) $\square$

## Final results
- Condition: $(\phi,A\psi)=(A\phi,\psi)$ for all $\phi,\psi$, i.e. $A^\dagger=A$.
- $\langle A\rangle^*=\langle A\rangle$.
- $(i[A_1,A_2])^\dagger=i[A_1,A_2]$.

## Check output
Random Hermitian matrices of size 1–7: max violation 7.1e-15; without the factor $i$ the commutator always fails (min violation 0.34). Differential operators $i[x,p]$ and $i[x^2,p]$ symmetric on two complex test functions (exact SymPy).

## Confidence
High. No problem found in the statement.
