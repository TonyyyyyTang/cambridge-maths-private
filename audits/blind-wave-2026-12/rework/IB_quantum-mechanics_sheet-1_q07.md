# IB/quantum-mechanics/sheet-1/q07 — blind rework

**Set-up used (from question 6, read on page 1 of the archived sheet).** $\hat H\chi_n=E_n\chi_n$ with $\chi_n$ normalised; $\hat Q\chi_1=\chi_2$, $\hat Q\chi_2=\chi_1$, $\hat Q\chi_n=0$ for $n>2$; $E_2>E_1$ and $T=\pi\hbar/(E_2-E_1)$. The states $\chi_1,\chi_2$ are orthogonal since $E_1\ne E_2$ and $\hat H$ is Hermitian.

## Solution

**The state after a result $+1$.** On $\mathrm{span}(\chi_1,\chi_2)$, $\hat Q$ swaps the two states, and it is zero on the other $\chi_n$. The eigenvalue $+1$ is therefore non-degenerate, with normalised eigenstate $\chi_+=\frac1{\sqrt2}(\chi_1+\chi_2)$ (and $\chi_-=\frac1{\sqrt2}(\chi_1-\chi_2)$ for $-1$). By the projection postulate, the state just after a measurement giving $+1$ is $\chi_+$, up to an irrelevant phase.

**The amplitude.** The system then evolves undisturbed for time $T/n$, to
$$\psi=\tfrac1{\sqrt2}\left(\chi_1e^{-iE_1T/\hbar n}+\chi_2e^{-iE_2T/\hbar n}\right).$$
The amplitude for the next measurement to give $+1$ is, by orthonormality,
$$A_n=(\chi_+,\psi)=\tfrac12\left(e^{-iE_1T/\hbar n}+e^{-iE_2T/\hbar n}\right).$$
With $T,E_1,E_2$ fixed and $n\to\infty$, $e^{-iE_jT/\hbar n}=1-\dfrac{iE_jT}{\hbar n}+O(1/n^2)$, so
$$A_n=1-\frac{iT(E_1+E_2)}{2\hbar n}+O\!\left(\frac1{n^2}\right).$$

**The limit.** Write $A_n=1-\dfrac{ia}{n}+\rho_n$ with $a=T(E_1+E_2)/2\hbar$ real and $\rho_n=O(1/n^2)$. Then
$$|A_n|^2=(1+\operatorname{Re}\rho_n)^2+\left(-\frac an+\operatorname{Im}\rho_n\right)^2=1+r_n,\qquad |r_n|\le \frac C{n^2}$$
for some constant $C$. The point is that the $1/n$ term of $A_n$ is purely imaginary, so it contributes only at order $1/n^2$.

After each result $+1$ the state is again $\chi_+$, so each step has the same conditional probability $|A_n|^2$ and $P_n=(|A_n|^2)^n$. For $n$ large, $|r_n|\le\frac12$, and $|\log(1+r)|\le2|r|$ for $|r|\le\frac12$. Hence
$$|\log P_n|=n|\log(1+r_n)|\le\frac{2C}{n}\to0,\qquad\text{so } \lim_{n\to\infty}P_n=1.$$

**Exact form (a check).** $A_n=e^{-i(E_1+E_2)T/2\hbar n}\cos\dfrac{(E_2-E_1)T}{2\hbar n}$. With $T=\pi\hbar/(E_2-E_1)$ this gives
$$P_n=\cos^{2n}\!\left(\frac{\pi}{2n}\right)=1-\frac{\pi^2}{4n}+O\!\left(\frac1{n^2}\right)\to1 .$$
A single measurement at time $T$ has $P_1=0$: unobserved, the pot has certainly "boiled" by time $T$, while continual observation keeps it in $\chi_+$.

## Final results
- $A_n=\frac12(e^{-iE_1T/\hbar n}+e^{-iE_2T/\hbar n})=1-\frac{iT(E_1+E_2)}{2\hbar n}+O(1/n^2)$.
- $|A_n|^2=1+O(1/n^2)$, so $P_n\to1$. Exactly, $P_n=\cos^{2n}(\pi/2n)$ for the $T$ of question 6.

## Statement notes
No misprint. The question relies on question 6. $P_n$ is conditional on the result $+1$ at time zero, with the $n$ further measurements at $T/n,2T/n,\dots,T$. The limit holds for any fixed $T$, not only the value in question 6.

## Check output
Explicit 4-level matrix model with repeated projection, three choices of $(E_1,E_2)$: $P_1=0$, $P_2=0.25$, $P_{10}=0.780546$, $P_{100}=0.975627$, $P_{3000}=0.999178$, equal to $\cos^{2n}(\pi/2n)$. The remainder of $A_n$ times $n^2$ converges to $T^2(E_1^2+E_2^2)/4\hbar^2$. The symbolic limit is 1. `PASS q07`

Confidence: high.
