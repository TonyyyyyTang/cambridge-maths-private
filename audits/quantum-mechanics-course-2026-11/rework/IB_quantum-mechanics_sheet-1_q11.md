Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

Transcription: ok (2025-26 sheet 1, page 2, question 11).

## Solution
The eigenvalue equation is $-\frac{\hbar^2}{2m}\chi''+U\chi=E\chi$, i.e. $\chi''=\frac{2m}{\hbar^2}(U-E)\chi$, with $U$ and $E$ real ($E$ is real because $H$ is Hermitian).

**Decay lemma.** If $\chi$ is a normalisable eigenfunction then $\chi'\in L^2$ near $\pm\infty$ and $\chi\to0$.
For $x\ge R$, $U$ is bounded, so $\chi''\in L^2(R,\infty)$ and $\chi^*\chi''\in L^1(R,\infty)$. Now
$$\int_R^X|\chi'|^2dx=\tfrac12\big[(|\chi|^2)'\big]_R^X-\mathrm{Re}\int_R^X\chi^*\chi''dx.$$
If the left side diverged as $X\to\infty$, then $(|\chi|^2)'(X)\to\infty$ and so $|\chi|^2\to\infty$, contradicting normalisability. So $\chi'\in L^2$. Then $(|\chi|^2)'=2\mathrm{Re}(\chi^*\chi')\in L^1$, so $|\chi|^2$ has a limit, which must be $0$. The same works at $-\infty$.
(Less formally: far away $\chi''\approx-(2mE/\hbar^2)\chi$. A normalisable solution needs $E=-\hbar^2\kappa^2/2m<0$, and then $\chi,\chi'\sim e^{-\kappa|x|}$.)

**(i)** Let $W=\chi_1\chi_2'-\chi_2\chi_1'$. Then
$$W'=\chi_1\chi_2''-\chi_2\chi_1''=\tfrac{2m}{\hbar^2}(U-E)(\chi_1\chi_2-\chi_2\chi_1)=0,$$
so $W$ is constant. By the lemma and Cauchy-Schwarz, $W\in L^1$ near infinity, so the constant is $0$.

Choose $x_0$ with $\chi_1(x_0)\ne0$ and put $c=\chi_2(x_0)/\chi_1(x_0)$, $\phi=\chi_2-c\chi_1$. Then $\phi(x_0)=0$ and $\phi'(x_0)=W(x_0)/\chi_1(x_0)=0$. As $\phi$ solves the same second-order linear ODE, uniqueness gives $\phi\equiv0$, so $\chi_2=c\chi_1$ everywhere. (Integrating $(\chi_2/\chi_1)'=W/\chi_1^2=0$ only gives this between zeros of $\chi_1$; the uniqueness step takes it across the zeros.) Here $c\neq0$ since $\chi_2\not\equiv0$.

Physically: bound-state energy levels in one dimension are non-degenerate. Each bound energy has one physical state, since proportional wavefunctions describe the same state (after normalisation they differ by a phase).

**(ii)** Yes. As $U,E$ are real, $\chi^*$ is also a normalisable eigenfunction with energy $E$, so by (i) $\chi^*=c\chi$. Taking moduli, $|c|=1$; write $c=e^{2i\alpha}$. Then $u=e^{i\alpha}\chi$ has $u^*=e^{-i\alpha}e^{2i\alpha}\chi=u$, so $u$ is real, normalised, and represents the same state. (It is unique up to sign.)

**(iii)** Write $\chi=e^{-i\alpha}u$ with $u$ real and normalised. The phases cancel:
$$\langle\hat p\rangle_\chi=\int\chi^*(-i\hbar\chi')\,dx=-i\hbar\int uu'\,dx=-\tfrac{i\hbar}{2}\big[u^2\big]_{-\infty}^{\infty}=0,$$
using $u\to0$ at $\pm\infty$.

## Final answers
(i) $W$ is constant and equals $0$, so $\chi_2=c\chi_1$; bound states in one dimension are non-degenerate. (ii) Yes, by multiplying by a constant phase. (iii) $\langle\hat p\rangle_\chi=0$.

## Check output
```
levels [-4.77426182 -4.05397728 -1.48477143 -0.77349609]
PASS q11: Wronskian constant, levels simple, eigenfunctions real up to phase, <p>=0
```

Confidence: high.

Exposure: none.
