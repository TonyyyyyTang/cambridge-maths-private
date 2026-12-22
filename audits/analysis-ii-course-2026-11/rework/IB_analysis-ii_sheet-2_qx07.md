Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx07

Transcription against 2012-13 sheet-2.pdf page 1, question 6: ok. (The missing space after "(i)" is in the print too.)

Here $\sin x^2$ means $\sin(x^2)$ and $\sin x^3$ means $\sin(x^3)$.

## Solution

**(i) $f(x)=\sin(x^2)$: bounded, not uniformly continuous.** $|f|\le1$. Let $a_n=\sqrt{2\pi n}$ and $b_n=\sqrt{2\pi n+\pi/2}$ for $n\ge1$. Then
$$0<b_n-a_n=\frac{\pi/2}{b_n+a_n}\to0,\qquad |f(b_n)-f(a_n)|=|1-0|=1.$$
So no $\delta$ works for $\varepsilon=1$.

**(ii) $f(x)=\inf\{|x-n^2|:n\in\mathbb N\}$: uniformly continuous, not bounded.** The set is non-empty and bounded below by $0$, so $f$ is well defined. For $x,y\ge0$ and $n\in\mathbb N$,
$$f(x)\le|x-n^2|\le|x-y|+|y-n^2|.$$
Taking the infimum over $n$ gives $f(x)\le|x-y|+f(y)$. By symmetry $|f(x)-f(y)|\le|x-y|$, so $\delta=\varepsilon$ works.

For $m\ge1$ let $x_m=m^2+m$, which lies between $m^2$ and $(m+1)^2$. If $n\le m$ then $|x_m-n^2|\ge x_m-m^2=m$. If $n\ge m+1$ then $|x_m-n^2|\ge(m+1)^2-x_m=m+1$. Equality holds at $n=m$, so $f(x_m)=m$ and $f$ is unbounded. This argument is the same whether or not $0\in\mathbb N$.

**(iii) $f(x)=\sin(x^3)/(x+1)$: uniformly continuous and bounded.** For $x\ge0$, $|f(x)|\le\frac1{x+1}\le1$, so $f$ is bounded and $f(x)\to0$ as $x\to\infty$.

Let $\varepsilon>0$ and choose $R>0$ with $\frac1{R+1}<\frac\varepsilon2$. As $f$ is continuous on the compact interval $[0,R+1]$, it is uniformly continuous there: there is $\delta\in(0,1)$ with $|f(x)-f(y)|<\varepsilon$ whenever $x,y\in[0,R+1]$ and $|x-y|<\delta$. Now let $x,y\ge0$ with $|x-y|<\delta$. If one of them is at most $R$, both lie in $[0,R+1]$ and $|f(x)-f(y)|<\varepsilon$. Otherwise both exceed $R$, and $|f(x)-f(y)|\le\frac1{x+1}+\frac1{y+1}<\varepsilon$. So $f$ is uniformly continuous on $[0,\infty)$. (Its derivative is unbounded, so a bounded-derivative argument would not work.) $\square$

## Final answers

| | uniformly continuous | bounded |
|---|---|---|
| (i) $\sin(x^2)$ | no | yes |
| (ii) $\inf_n\lvert x-n^2\rvert$ | yes (1-Lipschitz) | no ($f(m^2+m)=m$) |
| (iii) $\sin(x^3)/(x+1)$ | yes | yes |

## Check output

```
PASS IB/analysis-ii/sheet-2/qx07
```

## Confidence and exposure

Confidence: high. Exposure: none.
