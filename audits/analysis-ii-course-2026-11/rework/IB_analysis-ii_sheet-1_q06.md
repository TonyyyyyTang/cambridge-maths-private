Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-1/q06

Transcription: compared with 2025-26 sheet-1.pdf page 1 at 150 dpi: ok (the print has the small inline $\cup_{n=1}^\infty\cap_{j=n}^\infty$, typeset in the packet as big operators; same meaning).

## Solution

**(a)** We prove the contrapositive. Suppose $x\notin\bigcup_n\bigcap_{j\ge n}\mathcal D_j$. Then for every $n$ there is $j\ge n$ with $x\notin\mathcal D_j$, i.e. $f_j$ is continuous at $x$.

Let $\varepsilon>0$. By uniform convergence there is $N$ with $\sup_{[0,1]}|f_j-f|<\varepsilon/3$ for all $j\ge N$. Pick $j\ge N$ with $f_j$ continuous at $x$, and then $\delta>0$ such that $|f_j(y)-f_j(x)|<\varepsilon/3$ whenever $y\in[0,1]$, $|y-x|<\delta$. For such $y$,
$$|f(y)-f(x)|\le|f(y)-f_j(y)|+|f_j(y)-f_j(x)|+|f_j(x)-f(x)|<\varepsilon .$$
So $f$ is continuous at $x$, i.e. $x\notin\mathcal D$. Hence $\mathcal D\subseteq\bigcup_n\bigcap_{j\ge n}\mathcal D_j$.

**(b)** *$f$ is discontinuous at at most $k$ points.* Suppose $\mathcal D$ contained distinct points $x_1,\dots,x_{k+1}$. By (a), for each $i$ there is $n_i$ with $x_i\in\mathcal D_j$ for all $j\ge n_i$. With $j=\max_i n_i$, the set $\mathcal D_j$ contains all $k+1$ points, contradicting $|\mathcal D_j|\le k$. So $|\mathcal D|\le k$. Moreover, as $\mathcal D$ is finite, the same argument gives $\mathcal D\subseteq\mathcal D_j$ for all sufficiently large $j$.

*Nothing more can be said.* Any set $A\subset[0,1]$ with $|A|\le k$ occurs: take $f_n=f=1_A$. Since $A$ is finite, $1_A$ is continuous off $A$, and at $a\in A$ it is discontinuous since $1_A(a)=1$ while $1_A=0$ at points arbitrarily close to $a$. The number can also drop in the limit: $f_n=\frac1n1_A\to0$ uniformly. For $k=0$ the statement is that a uniform limit of continuous functions is continuous.

## Final answers
- (a) proved by the $\varepsilon/3$ argument, using $f_j$ continuous at $x$ for infinitely many $j$.
- (b) $\mathcal D$ is finite with at most $k$ points (and $\mathcal D\subseteq\mathcal D_j$ for all large $j$); the bound $k$ is attained, and $\mathcal D$ may be smaller, even empty.

## Check output
PASS: liminf of sets of size <= k has size <= k; example attains k; inclusion can be strict

Confidence: high.

Exposure: none.
