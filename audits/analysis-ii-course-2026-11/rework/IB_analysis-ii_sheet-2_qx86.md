Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx86

Transcription against PDF page 2 (question 11): ok.

## Solution
Notation: $\|f\|_\infty=\sup_{[0,1]}|f|$, $\|f\|_1=\int_0^1|f|$, and $M=\sup_{[0,1]^2}|g|$. The square is closed and bounded, so $g$ is bounded ($M<\infty$) and uniformly continuous.

**$G$ is well defined.** Let $f\in C[0,1]$. For fixed $x$, $t\mapsto g(x,t)f(t)$ is continuous on $[0,1]$, so the integral exists. Given $\varepsilon>0$, uniform continuity gives $\delta>0$ with $|g(x,t)-g(x',t)|<\varepsilon$ for all $t$ whenever $|x-x'|<\delta$. For such $x,x'$,
$$|(Gf)(x)-(Gf)(x')|\le\int_0^1|g(x,t)-g(x',t)||f(t)|\,dt\le\varepsilon\|f\|_1 .$$
As $\|f\|_1$ is finite and does not depend on $\varepsilon$, $Gf$ is (uniformly) continuous, i.e. $Gf\in C[0,1]$.

**Linear.** For $\lambda,\mu\in\mathbb R$, $f_1,f_2\in C[0,1]$ and every $x$, linearity of the integral gives
$$G(\lambda f_1+\mu f_2)(x)=\int_0^1g(x,t)(\lambda f_1(t)+\mu f_2(t))dt=\lambda(Gf_1)(x)+\mu(Gf_2)(x).$$

**Basic estimate.** For every $x$,
$$|(Gf)(x)|\le\int_0^1|g(x,t)||f(t)|dt\le M\|f\|_1,\qquad\text{so}\quad\|Gf\|_\infty\le M\|f\|_1.\tag{1}$$

**Uniform norm.** $\|f\|_1\le\|f\|_\infty$, so $\|Gf\|_\infty\le M\|f\|_\infty$. By linearity $\|Gf-Gf_0\|_\infty=\|G(f-f_0)\|_\infty\le M\|f-f_0\|_\infty$, so $G$ is Lipschitz, hence continuous.

**$L^1$ norm.** Yes, it is continuous. Since $\|Gf\|_1\le\|Gf\|_\infty$, (1) gives $\|Gf\|_1\le M\|f\|_1$, and by linearity $\|Gf-Gf_0\|_1\le M\|f-f_0\|_1$. So $G$ is Lipschitz from $(C[0,1],\|\cdot\|_1)$ to itself. (Indeed (1) shows that it is even continuous from the $L^1$ norm to the uniform norm.) $\square$

## Final answers
* $Gf\in C[0,1]$, $G$ linear, $\|Gf\|_\infty\le M\|f\|_\infty$ with $M=\sup|g|$: continuous for the sup norm.
* Yes, $G$ is continuous for the $L^1$ norm: $\|Gf\|_1\le M\|f\|_1$.

## Check output
```
PASS: |Gf|_inf <= M|f|_1 <= M|f|_inf, |Gf|_1 <= M|f|_1, linearity, exact example
```

## Confidence and exposure
Confidence: high. Exposure: none.
