Blind audit rework (Claude Opus 5.5 fresh auditor subagent, 2026-12-13).

# IB/methods/sheet-3/qx13 — Sturm–Liouville theory revisited

## Transcription
Rendered `private/raw/sheets/IB/methods/2001-02/sheet-3.pdf` p. 2 at 150 and 300 dpi and compared word for word with the packet's question text (title, hypotheses $w\ge0$ on $[a,b]$, items (i)–(iii), final sentence and bracketed remark, every symbol).

**transcription: ok** (no discrepancy).

## Setting and conventions
Write
\[ F[y]=\int_a^b (p y'^2+q y^2)\,dx,\qquad G[y]=\int_a^b w y^2\,dx,\qquad Q[y]=F[y]/G[y]. \]
Assume the regular case: $p\in C^1$, $q,w\in C^0$, $p>0$, $w\ge0$ with $w\not\equiv0$, and admissible $y\in C^2[a,b]$ with $G[y]>0$ (so $Q$ is defined; in (ii) the constant is taken positive).

"Usual Sturm–Liouville boundary conditions" = homogeneous conditions defining a linear space $V$ of admissible functions such that
\[ \big[p\,u'\,v\big]_a^b=0\qquad\text{for all }u,v\in V. \tag{BC}\]
This holds for Dirichlet $y(a)=y(b)=0$, Neumann $y'(a)=y'(b)=0$, any mixture of these, periodic conditions with $p(a)=p(b)$, and singular endpoints where $p$ vanishes (with $y,y'$ bounded). (For Robin conditions $y'+\alpha y=0$ the functional needs the extra boundary term $[\alpha p y^2]$ for the same argument to work; I note this but follow the question's "usual" conditions.) Every $C^2$ function vanishing near $a$ and $b$ lies in $V$, and admissible variations are $\eta\in V$ (so that $y+\varepsilon\eta$ still satisfies the BCs).

## First variations
For $y,\eta\in V$, expanding exactly (the functionals are quadratic):
\[ F[y+\varepsilon\eta]=F[y]+2\varepsilon B(y,\eta)+\varepsilon^2F[\eta],\qquad B(y,\eta)=\int_a^b(p y'\eta'+q y\eta)\,dx, \]
\[ G[y+\varepsilon\eta]=G[y]+2\varepsilon\int_a^b w y\eta\,dx+\varepsilon^2G[\eta]. \]
Integrating by parts and using (BC),
\[ B(y,\eta)=\big[p y'\eta\big]_a^b+\int_a^b\big(-(py')'+qy\big)\eta\,dx=\int_a^b\big(-(py')'+qy\big)\eta\,dx. \]
So with $\mathcal L y:=-(py')'+qy$,
\[ \delta F=2\varepsilon\int_a^b(\mathcal L y)\eta\,dx,\qquad \delta G=2\varepsilon\int_a^b wy\eta\,dx. \]

**Fundamental lemma.** If $h$ is continuous and $\int_a^b h\eta=0$ for all $\eta\in V$, then $h\equiv0$: otherwise $h(x_0)\neq0$ at some interior $x_0$, so $h$ has one sign on some $(x_0-\delta,x_0+\delta)\subset(a,b)$; a smooth bump $\eta\ge0$ supported there (which lies in $V$) gives $\int h\eta\ne0$.

## (i) ⇔ (ii) (stationary version)
*Lagrange multiplier, proved.* Let $y\in V$ be stationary for $F$ subject to $G[y]=c>0$, i.e. $\frac{d}{d\varepsilon}F[y_\varepsilon]|_0=0$ for every smooth one-parameter family $y_\varepsilon\in V$ with $G[y_\varepsilon]=c$, $y_0=y$. Fix $\eta\in V$ and put $g(\varepsilon,\sigma)=G[y+\varepsilon\eta+\sigma y]$, a polynomial in $(\varepsilon,\sigma)$ with $g(0,0)=c$ and $\partial_\sigma g(0,0)=2\int wy^2=2c\neq0$. By the implicit function theorem there is a smooth $\sigma(\varepsilon)$, $\sigma(0)=0$, with $g(\varepsilon,\sigma(\varepsilon))=c$, and differentiating, $2\int wy\eta+2c\,\sigma'(0)=0$. The family $y_\varepsilon=y+\varepsilon\eta+\sigma(\varepsilon)y$ is admissible, so
\[ 0=\frac{d}{d\varepsilon}F[y_\varepsilon]\Big|_0=2B(y,\eta)+2\sigma'(0)B(y,y)=2B(y,\eta)-\frac{2F[y]}{c}\int_a^b wy\eta\,dx, \]
using $B(y,y)=F[y]$. Hence, with $\lambda:=F[y]/G[y]$,
\[ \int_a^b\big(\mathcal L y-\lambda wy\big)\eta\,dx=0\quad\forall\eta\in V\ \Longrightarrow\ (py')'-qy=-\lambda wy \]
by the fundamental lemma. So a constrained stationary point solves (i), and the multiplier is $\lambda=Q[y]$.

Conversely, if $y\in V$, $y\not\equiv0$ (with $G[y]=c>0$) solves (i), then for any admissible constrained family, $\frac{d}{d\varepsilon}(F-\lambda G)[y_\varepsilon]|_0=2\int(\mathcal Ly-\lambda wy)\dot y_0=0$ (with $\dot y_0\in V$), while $\frac{d}{d\varepsilon}G[y_\varepsilon]=0$; so $\frac{d}{d\varepsilon}F[y_\varepsilon]|_0=0$: $y$ is stationary in (ii).

## (i) ⇔ (iii)
For $\eta\in V$, $Q[y+\varepsilon\eta]$ is a smooth function of $\varepsilon$ near $0$ (since $G[y]>0$) and
\[ \frac{d}{d\varepsilon}Q[y+\varepsilon\eta]\Big|_0=\frac{2B(y,\eta)G[y]-2F[y]\int wy\eta}{G[y]^2}=\frac{2}{G[y]}\int_a^b\big(\mathcal Ly-Q[y]\,wy\big)\eta\,dx . \]
Thus $y$ is stationary for $Q$ iff (fundamental lemma) $(py')'-qy=-Q[y]\,wy$, i.e. iff $y$ solves (i) with $\lambda=Q[y]$. Conversely if $y$ solves (i) for some $\lambda$, multiply by $y$, integrate and use (BC):
\[ \int_a^b y(py')'\,dx-\int qy^2=-\lambda G[y],\qquad \int_a^b y(py')'=[pyy']_a^b-\int py'^2=-\int py'^2, \]
so $F[y]=\lambda G[y]$, i.e. $\lambda=Q[y]$, and then the derivative above vanishes for every $\eta$.

**(ii) ⇔ (iii) directly.** $Q[\alpha y]=Q[y]$ for $\alpha\ne0$, and on $\{G=c\}$, $F=cQ$. So $y$ is stationary/minimal for (iii) iff $\sqrt{c/G[y]}\,y$ is stationary/minimal for (ii). (Solutions of (iii) are determined only up to a scale factor; those of (ii) up to sign.)

## Extremal values of $Q$ are the eigenvalues
From the above: every stationary point $y$ of $Q$ is an eigenfunction with eigenvalue $\lambda=Q[y]$, and every eigenfunction $y_n$ (eigenvalue $\lambda_n$) is a stationary point of $Q$ with stationary value $Q[y_n]=\lambda_n$. So the set of stationary values of the Rayleigh quotient equals the set of SL eigenvalues.

**Which are minima.** "Minimise" in (ii),(iii) must be read as "make stationary" for the equivalence to hold for all eigenvalues:
* If $Q$ attains a minimum at $y_*$, then $y_*$ is stationary, so it is an eigenfunction with $\lambda_*=Q[y_*]$, and every eigenvalue satisfies $\lambda_n=Q[y_n]\ge Q[y_*]$. Hence $\min Q=\lambda_0$, the **lowest** eigenvalue. (For $p>0,w>0$, $Q\ge\min(q/w)$, so $Q$ is bounded below.)
* Exact second-order formula: for an eigenfunction $y_k$ and any $\eta\in V$, since $B(y_k,\eta)=\lambda_k\int wy_k\eta$, the linear terms cancel and
\[ Q[y_k+\varepsilon\eta]-\lambda_k=\varepsilon^2\,\frac{F[\eta]-\lambda_kG[\eta]}{G[y_k+\varepsilon\eta]}. \]
 Eigenfunctions with distinct eigenvalues are $w$-orthogonal ($(\lambda_m-\lambda_n)\int wy_my_n=B(y_m,y_n)-B(y_n,y_m)=0$) and satisfy $F[y_m]=\lambda_mG[y_m]$. For $k\ge1$, $\eta=y_0$ gives $F[\eta]-\lambda_kG[\eta]=(\lambda_0-\lambda_k)G[y_0]<0$, while $\eta=y_{k+1}$ gives $(\lambda_{k+1}-\lambda_k)G[y_{k+1}]>0$. So the higher eigenfunctions are **saddle points** of $Q$ (stationary, not minima); only $y_0$ is a minimum (assuming, as is standard for regular SL problems, completeness of the eigenfunctions: expanding $\eta=\sum c_ny_n$ gives $F[\eta]-\lambda_0G[\eta]=\sum(\lambda_n-\lambda_0)c_n^2G[y_n]\ge0$). The higher eigenvalues are minima of $Q$ under the extra constraints $\int wyy_0=\dots=\int wyy_{k-1}=0$.
* The same formula shows why the variational statement gives good estimates: a trial function with $O(\varepsilon)$ error gives $Q$ with only $O(\varepsilon^2)$ error, and $Q[\text{trial}]\ge\lambda_0$ always. Example: $-y''=\lambda y$ on $[0,\pi]$, $y(0)=y(\pi)=0$ ($\lambda_0=1$); trial $x(\pi-x)$ gives $Q=\frac{\pi^3/3}{\pi^5/30}=10/\pi^2\approx1.0132$.

## Final answers
1. Under (BC), the stationarity conditions of (ii) (with multiplier) and of (iii) are both exactly the SL equation (i); conversely every solution of (i) is stationary in (ii) and (iii). The multiplier/eigenvalue is $\lambda=Q[y]=F[y]/G[y]$.
2. The stationary values of $Q$ are precisely the eigenvalues; the minimum of $Q$ is the lowest eigenvalue $\lambda_0$, attained at $y_0$; higher eigenfunctions are saddle points (minima only under orthogonality constraints).

## Check output (`IB_methods_sheet-3_qx13_check.py`)
```
(1) EL of p y'^2 + q y^2 - lam w y^2 minus -2[(py')'-qy+lam w y]: 0
(5) Q[x(pi-x)] = 10/pi**2 = 1.0132118364233778 >= lambda_0 = 1
(2) shooting eigenvalues: [11.806053298999158, 45.21104444711441, 100.92782909568758, 178.9403714271087]
    lambda = 11.8060532990, Q[y] = 11.8060532990, diff = -1.83e-13
    lambda = 45.2110444471, Q[y] = 45.2110444471, diff = -6.82e-13
    lambda = 100.9278290957, Q[y] = 100.9278290957, diff = -1.35e-12
    lambda = 178.9403714271, Q[y] = 178.9403714271, diff = -7.96e-12
(3) Ritz N= 1: min Q over span = 11.9316534189 (>= lambda_0? True)
(3) Ritz N= 2: min Q over span = 11.8216008107 (>= lambda_0? True)
(3) Ritz N= 4: min Q over span = 11.8082740695 (>= lambda_0? True)
(3) Ritz N= 8: min Q over span = 11.8063731272 (>= lambda_0? True)
(3) Ritz N=12: min Q over span = 11.8061544008 (>= lambda_0? True)
(4) k=0, eta=y0     : Q-lambda_k = -1.829648e-13, formula = -4.133533e-16
(4) k=0, eta=y2     : Q-lambda_k = +2.466439e-02, formula = +2.466439e-02
(4) k=0, eta=x(1-x) : Q-lambda_k = +5.726193e-04, formula = +5.726193e-04
(4) k=1, eta=y0     : Q-lambda_k = -3.320928e-01, formula = -3.320928e-01
(4) k=1, eta=y2     : Q-lambda_k = +6.188100e-02, formula = +6.188100e-02
(4) k=1, eta=x(1-x) : Q-lambda_k = -3.378976e-01, formula = -3.378976e-01
```
Test problem in (2)–(4): $p=1+x$, $q=x$, $w=1+x^2$ on $[0,1]$, Dirichlet.

## Confidence
High for the mathematics. The only judgement call is interpretation: "minimise" in (ii)/(iii) is literally true only for $\lambda_0$; the equivalence is between (i) and *stationarity* of (ii)/(iii), which I state explicitly.
