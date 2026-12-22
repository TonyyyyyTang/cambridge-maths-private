Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

Transcription: ok (2015-16 sheet 2, page 2, question 11).

## Solution
**$\langle T\rangle>0$.** As $\hat p$ is Hermitian,
$$\langle T\rangle=\frac1{2m}(\psi,\hat p^2\psi)=\frac1{2m}(\hat p\psi,\hat p\psi)=\frac{\hbar^2}{2m}\int|\psi'|^2dx\ge0.$$
Equality needs $\psi'\equiv0$, i.e. $\psi$ constant, which is not normalisable on the line. So $\langle T\rangle>0$ strictly.

**Lowest energy.** Let $\psi$ be the normalised lowest bound state, with energy $E_0$, and let $V_{\min}$ be the minimum of $V$. Then $\langle V\rangle=\int V|\psi|^2dx\ge V_{\min}$ and
$$E_0=\langle H\rangle=\langle T\rangle+\langle V\rangle>V_{\min}.$$
(The argument applies to every bound state.)

**$\langle[H,A]\rangle=0$.** With $H\psi=E\psi$, $E$ real and $H$ Hermitian,
$$\langle[H,A]\rangle=(\psi,HA\psi)-(\psi,AH\psi)=(H\psi,A\psi)-E(\psi,A\psi)=E(\psi,A\psi)-E(\psi,A\psi)=0.$$
As usual this assumes $A\psi$ is an admissible state, so that $H$ can be moved across with no boundary terms. That holds for the operators below when $\psi$ decays fast enough, as bound states of a confining potential do.

**$A=\hat x$.** $[V,\hat x]=0$ and $[\hat p^2,\hat x]=\hat p[\hat p,\hat x]+[\hat p,\hat x]\hat p=-2i\hbar\hat p$, so $[H,\hat x]=-\frac{i\hbar}{m}\hat p$. Hence $-\frac{i\hbar}m\langle\hat p\rangle=0$, so $\langle\hat p\rangle=0$.

**Virial theorem.** Take $A=\hat x\hat p$. First,
$$[T,\hat x\hat p]=[T,\hat x]\hat p=-\frac{i\hbar}m\hat p^2=-2i\hbar T.$$
Next, $[V,\hat p]\psi=-i\hbar V\psi'+i\hbar(V\psi)'=i\hbar V'\psi$, so
$$[V,\hat x\hat p]=\hat x[V,\hat p]=i\hbar\,\hat xV'(\hat x)=i\hbar\,\hat x\,kn\hat x^{n-1}=i\hbar nV.$$
So $0=\langle[H,\hat x\hat p]\rangle=-2i\hbar\langle T\rangle+i\hbar n\langle V\rangle$, i.e.
$$2\langle T\rangle=n\langle V\rangle.$$
Also $\langle T\rangle+\langle V\rangle=E$, so $2\langle T\rangle=n(E-\langle T\rangle)$, $(n+2)\langle T\rangle=nE$, and for $n\ne-2$
$$\langle T\rangle=\frac n{n+2}E,\qquad\langle V\rangle=\frac2{n+2}E.$$

**Special values.** For $n=0$ the theorem would give $\langle T\rangle=0$, contradicting $\langle T\rangle>0$: a constant potential has no bound states. For $n=-2$, $(n+2)\langle T\rangle=nE$ forces $E=0$, and the final division is not allowed.

**Second derivation (real $\psi$).** We have $(x\psi'^2)'=\psi'^2+x\frac{2m}{\hbar^2}(V-E)(\psi^2)'$. Integrating over the line, with the last term by parts and $(x(V-E))'=V+nV-E$, gives $\langle T\rangle=\langle V\rangle+n\langle V\rangle-E=n\langle V\rangle-\langle T\rangle$, the same result.

## Final answers
$\langle T\rangle=\frac{\hbar^2}{2m}\int|\psi'|^2dx>0$; $E_0>V_{\min}$; $\langle[H,A]\rangle=0$; $[H,\hat x]=-i\hbar\hat p/m$, so $\langle\hat p\rangle=0$; $[H,\hat x\hat p]=-2i\hbar T+i\hbar nV$, so $2\langle T\rangle=n\langle V\rangle$ and $\langle T\rangle=\frac n{n+2}E$ ($n\neq-2$).

## Check output
```
PASS sheet-2 qx05: commutators, virial theorem for n=1,2,4,6,-1, <T>>0
```

Confidence: high.

Exposure: none.
