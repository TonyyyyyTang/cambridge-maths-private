Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/quantum-mechanics/sheet-3/q03

Transcription against the print (2025-26 sheet 3, p. 1, Q3): ok.

## Solution

(States are assumed to lie in the domains of the products used.)

**Hermiticity.** Using $(\hat X\hat Y)^\dagger=\hat Y^\dagger\hat X^\dagger$ and $(c\hat X)^\dagger=c^*\hat X^\dagger$,
$$(i[\hat A,\hat B])^\dagger=-i(\hat A\hat B-\hat B\hat A)^\dagger=-i(\hat B\hat A-\hat A\hat B)=i[\hat A,\hat B].$$
So its expectation value is real.

**Inequality.** For real $\lambda$, $(\hat A+i\lambda\hat B)^\dagger=\hat A-i\lambda\hat B$, so
$$0\le\|(\hat A+i\lambda\hat B)\psi\|^2=(\psi,(\hat A-i\lambda\hat B)(\hat A+i\lambda\hat B)\psi)=\langle\hat A^2\rangle+\lambda\langle i[\hat A,\hat B]\rangle+\lambda^2\langle\hat B^2\rangle .$$
All three coefficients are real, with $\langle\hat A^2\rangle=\|\hat A\psi\|^2\ge0$, $\langle\hat B^2\rangle=\|\hat B\psi\|^2\ge0$. Write $c=\langle i[\hat A,\hat B]\rangle$.

* If $\langle\hat B^2\rangle>0$: a real quadratic that is never negative has discriminant $\le0$, i.e. $c^2\le4\langle\hat A^2\rangle\langle\hat B^2\rangle$. (Equivalently put $\lambda=-c/2\langle\hat B^2\rangle$.)
* If $\langle\hat B^2\rangle=0$: $\langle\hat A^2\rangle+\lambda c\ge0$ for all real $\lambda$ forces $c=0$, and the inequality reads $0\ge0$.

Hence $\langle\hat A^2\rangle\langle\hat B^2\rangle\ge\frac14|\langle i[\hat A,\hat B]\rangle|^2$.

**Uncertainty relation.** Let $\hat A_0=\hat A-\langle\hat A\rangle$, $\hat B_0=\hat B-\langle\hat B\rangle$. The expectation values are real numbers, so $\hat A_0,\hat B_0$ are hermitian, and multiples of the identity commute with everything, so $[\hat A_0,\hat B_0]=[\hat A,\hat B]$. By definition $(\Delta A)^2=\langle\hat A_0^2\rangle$, $(\Delta B)^2=\langle\hat B_0^2\rangle$. Applying the inequality to $\hat A_0,\hat B_0$ in the same state,
$$(\Delta A)^2(\Delta B)^2\ge\tfrac14|\langle i[\hat A,\hat B]\rangle|^2=\tfrac14|\langle[\hat A,\hat B]\rangle|^2,$$
and taking non-negative square roots, $\Delta A\,\Delta B\ge\frac12|\langle[\hat A,\hat B]\rangle|$.

## Final answers
Proof question. Key expansion: $\|(\hat A+i\lambda\hat B)\psi\|^2=\langle\hat A^2\rangle+\lambda\langle i[\hat A,\hat B]\rangle+\lambda^2\langle\hat B^2\rangle\ge0$; discriminant; separate case $\langle\hat B^2\rangle=0$; then shift by the means.

## Check output
```
expansion, both inequalities, <B^2>=0 case and an equality case verified
PASS q03
```

Confidence: high.

Exposure: none.
