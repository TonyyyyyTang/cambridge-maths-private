Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx84

Transcription against 2003-04 sheet-2.pdf page 2, question 7: ok.

## Solution

"Closed" means closed under limits of convergent sequences, equivalently having open complement. $B(x,r)$ is the open ball. In each part "whenever" quantifies over all subsets of the relevant space.

**(i) True.** Suppose preimages of closed sets are closed. Let $a\in\mathbb R^n$ and $\varepsilon>0$. The set $F=\mathbb R^p\setminus B(f(a),\varepsilon)$ is closed, so $f^{-1}(F)$ is closed. It does not contain $a$, since $f(a)\notin F$. Its complement is open and contains $a$, so there is $\delta>0$ with $B(a,\delta)\cap f^{-1}(F)=\emptyset$. That is, $\|x-a\|<\delta$ implies $\|f(x)-f(a)\|<\varepsilon$. So $f$ is continuous at every $a$. $\square$

**(ii) True.** Let $f$ be continuous and $F$ closed. Let $x_k\in f^{-1}(F)$ with $x_k\to x\in\mathbb R^n$. By continuity $f(x_k)\to f(x)$. Each $f(x_k)\in F$ and $F$ is closed, so $f(x)\in F$, that is $x\in f^{-1}(F)$. So $f^{-1}(F)$ is closed (trivially so if it is empty). $\square$

**(iii) False in general.** Take $n=p=1$, $f(x)=x^2$, $E=(-1,1)$. Then $f$ is continuous and $E$ is open, but $f(E)=[0,1)$ is not open: it contains $0$ but no negative number. (A constant function also works.)

**(iv) True.** Let $f$ be continuous and $E$ bounded, say $E\subseteq K=\{x\in\mathbb R^n:\|x\|\le R\}$. Suppose $f(E)$ is unbounded. Then for each $k\ge1$ there is $x_k\in E$ with $\|f(x_k)\|>k$. The sequence $(x_k)$ is bounded, so by Bolzano–Weierstrass a subsequence $x_{k_j}$ converges to some $x\in\mathbb R^n$. As $f$ is defined and continuous at $x$, even if $x\notin E$, $f(x_{k_j})\to f(x)$, so $(f(x_{k_j}))$ is bounded. This contradicts $\|f(x_{k_j})\|>k_j\to\infty$. So $f(E)$ is bounded. $\square$

(The proof uses that $f$ is continuous on all of $\mathbb R^n$. For a function continuous only on $E$ the claim fails, e.g. $1/x$ on $(0,1)$.)

**(v) False in general.** Take $n=p=1$, $f(x)=0$ for $x<0$ and $f(x)=1$ for $x\ge0$. Then $f(E)\subseteq\{0,1\}$ is bounded for every $E$, but $f(-1/k)=0\not\to1=f(0)$, so $f$ is not continuous at $0$.

## Final answers

(i) true; (ii) true; (iii) may be false ($x^2$ on $(-1,1)$ has image $[0,1)$); (iv) true; (v) may be false (step function at $0$).

## Check output

```
PASS IB/analysis-ii/sheet-2/qx84
```

## Confidence and exposure

Confidence: high. Exposure: none.
