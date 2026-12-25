# Blind rework: IB/analysis-ii/sheet-2/qx57

**Setup.** Suppose $f$ is not continuous at $x\in\mathbb R^n$. Then there are $\varepsilon>0$ and $x_k\to x$ with $|f(x_k)-f(x)|\ge\varepsilon$ for all $k\ge1$.

**Step 1 (path-connected sets).** Let $L_k$ be the closed segment from $x$ to $x_k$. It is path-connected, so $f(L_k)$ is path-connected, hence there is a path $\gamma:[0,1]\to f(L_k)$ from $f(x)$ to $f(x_k)$. The continuous real function $t\mapsto|\gamma(t)-f(x)|$ is $0$ at $t=0$ and $\ge\varepsilon$ at $t=1$. By the intermediate value theorem it takes every value in $[0,\varepsilon]$. So for
$$r_k=\frac\varepsilon2\Big(1+\frac1k\Big)\in\Big(\frac\varepsilon2,\varepsilon\Big]$$
there is $y_k\in L_k$ with $|f(y_k)-f(x)|=r_k$. Also $|y_k-x|\le|x_k-x|\to0$.

**Step 2 (closed bounded sets).** $C=\{x\}\cup\{y_k:k\ge1\}$ is a convergent sequence together with its limit, so it is closed and bounded. Hence $f(C)=\{f(x)\}\cup\{f(y_k):k\ge1\}$ is closed and bounded. By Bolzano–Weierstrass a subsequence $f(y_{k_j})$ converges to some $p\in\mathbb R^m$, and $p\in f(C)$ since $f(C)$ is closed. But
$$|p-f(x)|=\lim_j r_{k_j}=\varepsilon/2,$$
whereas every point $q$ of $f(C)$ has $|q-f(x)|\in\{0\}\cup\{r_k\}$, and $\varepsilon/2$ is not in this set ($r_k>\varepsilon/2>0$). Contradiction. So $f$ is continuous at every $x$. $\square$

**Remarks.** The $y_k$ need not be distinct for the argument (they are, since the $r_k$ are). Only segments, and convergent sequences with their limits, were used. Neither hypothesis alone suffices: $\sin(1/x)$ with value $0$ at $0$ preserves path-connectedness on $\mathbb R$ (images of intervals are intervals) but sends $\{0\}\cup\{1/(2k\pi+\pi/2+ 1/k)\}$ to a non-closed set; the indicator function of $\{0\}$ has finite, so compact, images but sends $\mathbb R$ to $\{0,1\}$.

## Final results
- $f$ is continuous (proved by contradiction using values $r_k\downarrow\varepsilon/2$ with $r_k\neq\varepsilon/2$).

## Check
No computable result; no script. The key points were rechecked by hand: $f(C)$ avoids the sphere of radius $\varepsilon/2$ about $f(x)$ but accumulates on it.

Confidence: high.
