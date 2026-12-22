Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

Transcription: ok against private/raw/sheets/IB/analysis-ii/2012-13/sheet-2.pdf page 1, printed question 9.

## Solution

**Yes.** Take $\displaystyle\sum_{n=1}^\infty\frac{x^n}{n^2}$.

*Radius of convergence 1.* If $|x|\le1$ then $|x^n/n^2|\le1/n^2$ and $\sum1/n^2$ converges, so the series converges absolutely. If $|x|>1$ then $|x|^n/n^2\to\infty$, so the terms do not tend to $0$ and the series diverges. Hence the radius is exactly $1$.

*Uniform convergence on $(-1,1)$.* For all $x\in(-1,1)$ and $n\ge1$, $|x^n/n^2|\le M_n=1/n^2$, with $\sum M_n<\infty$. By the Weierstrass M-test the series converges uniformly on $(-1,1)$ (indeed on $[-1,1]$). Directly,
\[
\sup_{|x|<1}\Bigl|\sum_{n>N}\frac{x^n}{n^2}\Bigr|\le\sum_{n>N}\frac1{n^2}\to0 .\qquad\square
\]

(Not every series of radius 1 does this: for $\sum x^n$ consecutive partial sums differ by $x^n$, whose supremum on $(-1,1)$ is $1$.)

## Final answers
Yes; for example $\sum_{n\ge1}x^n/n^2$, by the M-test with $M_n=1/n^2$.

## Check output
```
PASS: sum x^n/n^2 has radius 1 and sup-tail at most sum_{n>N}1/n^2 < 1/N
```

Confidence: high. Exposure: none.
