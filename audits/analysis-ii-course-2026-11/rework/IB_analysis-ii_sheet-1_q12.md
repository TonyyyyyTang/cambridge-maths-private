Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-1/q12

Transcription compared with 2025-26 sheet-1.pdf page 2, question 12: ok.

## Uniform limits preserve uniform continuity

Let $\varepsilon>0$. Choose $N$ with $|f_N(x)-f(x)|<\varepsilon/3$ for all $x\in\mathbb R$. As $f_N$ is uniformly continuous there is $\delta>0$ such that $|f_N(x)-f_N(y)|<\varepsilon/3$ whenever $|x-y|<\delta$. Then, for all $x,y\in\mathbb R$ with $|x-y|<\delta$,
$$|f(x)-f(y)|\le|f(x)-f_N(x)|+|f_N(x)-f_N(y)|+|f_N(y)-f(y)|<\varepsilon .$$
$\delta$ depends only on $\varepsilon$ ($N$ was chosen from $\varepsilon$ alone), so $f$ is uniformly continuous. $\square$

## Example for pointwise convergence

Let
$$f_n(x)=\min(|x|,n)^2=\begin{cases}x^2,&|x|\le n,\\ n^2,&|x|>n.\end{cases}$$

*Each $f_n$ is uniformly continuous.* Let $\varphi_n(x)=\min(|x|,n)$. Then $0\le\varphi_n\le n$ and $|\varphi_n(x)-\varphi_n(y)|\le\bigl||x|-|y|\bigr|\le|x-y|$, so
$$|f_n(x)-f_n(y)|=|\varphi_n(x)-\varphi_n(y)|\,(\varphi_n(x)+\varphi_n(y))\le 2n|x-y| .$$
So $\delta=\varepsilon/(2n)$ works.

*Pointwise limit.* For fixed $x$, $f_n(x)=x^2$ for all $n\ge|x|$, so $f_n(x)\to f(x)=x^2$, which is continuous.

*$f$ is not uniformly continuous.* For $k\ge1$ the points $k$ and $k+1/k$ are at distance $1/k\to0$, but
$$f(k+1/k)-f(k)=2+1/k^2>2 .$$
So no $\delta$ works for $\varepsilon=2$. (Consistently with the first part, the convergence is not uniform: $f(2n)-f_n(2n)=3n^2$.) $\square$

## Final answers

- Uniform limit of uniformly continuous functions on R is uniformly continuous (eps/3).
- Example: f_n(x) = min(|x|,n)^2, 2n-Lipschitz, converges pointwise to f(x)=x^2, which is continuous and not uniformly continuous (points k, k+1/k; gap 2+1/k^2). Other valid examples exist.

## Check output (IB_analysis-ii_sheet-1_q12_check.py)

```
PASS f_n Lipschitz 2n, pointwise limit x^2, gap 2+1/N^2 at distance 1/N
```

Confidence: high.

Exposure: none.
