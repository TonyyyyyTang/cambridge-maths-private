Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

Transcription: ok against private/raw/sheets/IB/analysis-ii/2025-26/sheet-1.pdf page 2 (printed inline, set as a list in the packet).

## Solution

**(i) $f(x)=\sin x^2$: bounded, not uniformly continuous.** $|f|\le1$. Let $x_n=\sqrt{2\pi n}$, $y_n=\sqrt{2\pi n+\pi/2}$ for $n\ge1$. Then
\[
0<y_n-x_n=\frac{\pi/2}{x_n+y_n}\to0,\qquad f(y_n)-f(x_n)=1-0=1 .
\]
So for $\varepsilon=1$ no $\delta$ works.

**(ii) $f(x)=\inf\{|x-n^2|:n\in\mathbb N\}$: uniformly continuous, unbounded.** For $x,y\ge0$ and every $n$, $f(x)\le|x-n^2|\le|x-y|+|y-n^2|$. Taking the infimum over $n$ gives $f(x)\le|x-y|+f(y)$. By symmetry $|f(x)-f(y)|\le|x-y|$, so $\delta=\varepsilon$ works for all points at once.

Let $m\ge1$ and $x=m^2+m$. If $n\le m$ then $x-n^2\ge m$; if $n\ge m+1$ then $n^2-x\ge(m+1)^2-m^2-m=m+1$. So $f(m^2+m)=m$ and $f$ is unbounded. None of this depends on whether $0\in\mathbb N$.

**(iii) $f(x)=(\sin x^3)/(x+1)$: uniformly continuous and bounded.** $|f(x)|\le1/(x+1)\le1$ on $[0,\infty)$. For uniform continuity, let $\varepsilon>0$ and choose $A>0$ with $1/(A+1)<\varepsilon/2$. $f$ is continuous on the closed bounded interval $[0,A+1]$, so it is uniformly continuous there: there is $\delta\in(0,1)$ with $|f(x)-f(y)|<\varepsilon$ whenever $x,y\in[0,A+1]$, $|x-y|<\delta$. Now let $x,y\ge0$ with $|x-y|<\delta$. Either both lie in $[0,A+1]$, and we are done, or one exceeds $A+1$ and so both exceed $A$ (as $\delta<1$), and $|f(x)-f(y)|\le|f(x)|+|f(y)|<\varepsilon/2+\varepsilon/2$. So $f$ is uniformly continuous.

(Its derivative is unbounded, so the mean value theorem would not settle (iii).)

## Final answers
| | uniformly continuous | bounded |
|---|---|---|
| (i) | no | yes |
| (ii) | yes (1-Lipschitz) | no |
| (iii) | yes | yes |

## Check output
```
PASS: (i) witness sequences, (ii) 1-Lipschitz and f(n^2+n)=n, (iii) |f|<=1/(x+1)
```

Confidence: high. Exposure: none.
