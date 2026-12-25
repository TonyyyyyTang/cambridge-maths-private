# IB/analysis-ii/sheet-2/qx13: blind solution

Metric on $C(X)$: $\|f-g\|=\sup_X|f-g|$, finite since $X$ is compact. If $X=\emptyset$ or $F=\emptyset$ all is trivial.

**(a)** Facts from lectures: (1) $C(X)$ is complete (a uniformly Cauchy sequence converges uniformly, and a uniform limit of continuous functions is continuous); (2) a subset of a complete metric space is complete iff it is closed; (3) a metric space is compact iff it is complete and totally bounded. Hence $F$ compact $\iff$ $F$ closed and totally bounded. If totally bounded $\iff$ (bounded and equicontinuous), this reads: $F$ compact $\iff$ closed, bounded and equicontinuous.

**(b)** Let $F$ be totally bounded. 
Bounded: take a finite 1-net $f_1,\dots,f_n$; for $f\in F$, $\|f\|\le1+\max_i\|f_i\|$. 
Equicontinuous: let $x\in X$, $\varepsilon>0$, and take a finite $\varepsilon/3$-net $f_1,\dots,f_n$. By continuity of each $f_i$ there is a neighbourhood $U_i$ of $x$ with $|f_i(x)-f_i(y)|<\varepsilon/3$ on $U_i$. $U_x=\bigcap_{i\le n}U_i$ is a neighbourhood, the intersection being finite. For $f\in F$ choose $i$ with $\|f-f_i\|<\varepsilon/3$; for $y\in U_x$
$$|f(x)-f(y)|\le|f(x)-f_i(x)|+|f_i(x)-f_i(y)|+|f_i(y)-f(y)|<\varepsilon .$$

**(c)** Let $F$ be equicontinuous with $\|f\|\le M$ for all $f\in F$, and let $\varepsilon>0$. For each $x$ choose an open $U_x\ni x$ with $|f(x)-f(y)|<\varepsilon/4$ for all $y\in U_x$, $f\in F$. By compactness $X=U_{x_1}\cup\dots\cup U_{x_m}$. Partition $[-M,M]$ into finitely many intervals $J_1,\dots,J_k$ of length $<\varepsilon/4$. For each $\theta:\{1,..,m\}\to\{1,..,k\}$ let $F_\theta=\{f\in F:f(x_i)\in J_{\theta(i)}\ \forall i\}$. These $k^m$ sets cover $F$. From each non-empty one pick $f_\theta\in F_\theta$: a finite subfamily of $F$. 
Given $f\in F$, say $f\in F_\theta$; for $y\in X$ choose $i$ with $y\in U_{x_i}$. Then
$$|f(y)-f_\theta(y)|\le|f(y)-f(x_i)|+|f(x_i)-f_\theta(x_i)|+|f_\theta(x_i)-f_\theta(y)|<\tfrac{3\varepsilon}4 .$$
So $\|f-f_\theta\|\le3\varepsilon/4<\varepsilon$, and $\{f_\theta\}$ is a finite $\varepsilon$-net. $F$ is totally bounded. $\square$

**(d)** $[a,b]$ is compact. $F=\{f_n:n\ge1\}$ is bounded and equicontinuous, so totally bounded by (c). Its closure $\bar F$ in $C[a,b]$ is totally bounded (a finite $\varepsilon/2$-net for $F$ is an $\varepsilon$-net for $\bar F$) and closed, hence compact by (a), hence sequentially compact. So $(f_n)$, a sequence in $\bar F$, has a subsequence converging in the uniform metric to some $f\in\bar F\subset C[a,b]$, i.e. uniformly on $[a,b]$. (This is unaffected if $F$ is a finite set: then some $f_n$ repeats infinitely often.)

*Comparison.* Sheet 1 is not part of the packet, so I cannot quote its question 13. The relevant points for comparison: this is the Arzelà-Ascoli theorem, and boundedness alone does not suffice. $f_n(x)=\sin(n\pi x)$ on $[0,1]$ is bounded with no uniformly convergent subsequence: a limit $f$ would be continuous with $f(0)=0$, but $f_{n}(1/(2n))=1$ along the subsequence gives $f(0)=1$. Equicontinuity supplies what is missing; for example it holds when the $f_n$ are differentiable with $|f_n'|\le L$ for all $n$, by the mean value theorem. The usual direct proof picks, by a diagonal argument, a subsequence converging at all rational points and then uses equicontinuity to upgrade to uniform convergence; here compactness in $C[a,b]$ does this work.

## Final results
- $F$ compact iff closed + totally bounded; totally bounded iff bounded + equicontinuous; hence Arzelà-Ascoli, and the subsequence statement in (d).

## Check output
The net construction of (c) was run on $\{c\sin(ax)\}$: the sup distance to the chosen representative was below $\varepsilon$ for $\varepsilon=0.8,0.4,0.2$. $\sin(n\pi x)$, $n\le40$, has pairwise sup distances at least 1. (Illustration only; the proof is above.)

## Remarks
Trivial slips in the statement: "if every $x\in X$" should be "if for every $x\in X$"; $\epsilon$ and $\varepsilon$ are the same. The reference to sheet 1 question 13 is not resolvable from the packet.
Confidence: high.
