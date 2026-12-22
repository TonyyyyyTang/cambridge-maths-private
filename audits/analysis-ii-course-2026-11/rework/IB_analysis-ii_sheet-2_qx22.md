Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx22

Transcription: compared with question 11 on page 2 of the archived PDF; ok.

## Solution

If $X=\varnothing$ the only map $X\to X$ is the empty map, which is bijective. Let $X\neq\varnothing$.

**Injective.** If $f(x)=f(y)$ then $d(x,y)=d(f(x),f(y))=0$, so $x=y$.

**Surjective.** $f$ is continuous (take $\delta=\varepsilon$), so $f(X)$ is the continuous image of a compact space, hence compact, hence closed in the metric space $X$. Suppose there is $x\in X\setminus f(X)$. Since $f(X)$ is closed, there is $\delta>0$ with $d(x,z)\ge\delta$ for every $z\in f(X)$.

Put $x_0=x$ and $x_{n+1}=f(x_n)$, so $x_n=f^n(x)$. For $n>m\ge0$, applying the isometry property $m$ times,
$$d(x_m,x_n)=d\big(f^m(x),f^m(x_{n-m})\big)=d(x,x_{n-m})\ge\delta,$$
because $n-m\ge1$ gives $x_{n-m}\in f(X)$. So any two distinct terms of $(x_n)$ are at least $\delta$ apart, and no subsequence is Cauchy, hence none converges. This contradicts the sequential compactness of the compact metric space $X$. Therefore $f(X)=X$ and $f$ is bijective. $\square$

(Compactness is needed: $t\mapsto t+1$ on $[0,\infty)$ is an isometry onto $[1,\infty)$ only.)

## Final answers

Proved: $f$ is injective directly from the isometry property, and surjective by the $\delta$-separated orbit of a point outside the closed set $f(X)$.

## Check output

```
PASS 601 isometric self-maps of finite spaces all bijective; [0,oo) shift shows compactness is needed
```

The check covers finite instances only (where injectivity already suffices) and the orbit identity; the proof carries the general claim.

Confidence: high.

Exposure: none.
