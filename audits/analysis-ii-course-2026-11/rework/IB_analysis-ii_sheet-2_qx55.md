Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx55

**Transcription:** ok (compared with 2003-04/sheet-2.pdf page 1, question 3, starred; no discrepancy).

## Solution

Work in $X=\mathbb R^n$ (or any normed space). A set is *open* if it contains a ball about each of its points, and *closed* if it contains the limit of every convergent sequence of its points. These are complementary: $F$ is closed iff $X\setminus F$ is open. (If $X\setminus F$ is not open, some $x\notin F$ has a point $x_k\in F\cap B(x,1/k)$ for each $k$, and $x_k\to x$, so $F$ is not closed. If $X\setminus F$ is open and $x_k\in F$, $x_k\to x\notin F$, then a ball about $x$ misses $F$ but contains $x_k$ for large $k$, a contradiction.)

The same argument gives $(*)$: $x\in\overline E$ iff $B(x,\varepsilon)\cap E\ne\emptyset$ for every $\varepsilon>0$.

**(i)** Constant sequences give $E\subseteq\overline E$. Let $x_k\in\overline E$, $x_k\to x$. Choose $y_k\in E$ with $\|y_k-x_k\|<1/k$. Then $\|y_k-x\|\le1/k+\|x_k-x\|\to0$, so $x\in\overline E$ and $\overline E$ is closed. If $F$ is closed and $E\subseteq F$, any limit of points of $E$ is a limit of points of $F$, so lies in $F$: $\overline E\subseteq F$. So $\overline E$ is the smallest closed set containing $E$.

**(ii)** $E^\circ\subseteq E$ as $x\in B(x,\varepsilon)$. If $x\in E^\circ$ with $B(x,\varepsilon)\subseteq E$ and $y\in B(x,\varepsilon)$, then $B(y,\varepsilon-\|x-y\|)\subseteq B(x,\varepsilon)\subseteq E$, so $y\in E^\circ$. So $B(x,\varepsilon)\subseteq E^\circ$ and $E^\circ$ is open. If $U$ is open and $U\subseteq E$, each $x\in U$ has a ball in $U\subseteq E$, so $x\in E^\circ$: $U\subseteq E^\circ$. So $E^\circ$ is the largest open set contained in $E$.

**(iii)** By $(*)$, $x\in\overline{X\setminus E}$ iff every ball $B(x,\varepsilon)$ meets $X\setminus E$, iff no ball $B(x,\varepsilon)$ is contained in $E$, iff $x\notin E^\circ$.

**(iv)** Write $cE=\overline E$, $iE=E^\circ$. From (i) and (ii), both preserve inclusions, $iE\subseteq E\subseteq cE$, $cF=F$ for $F$ closed (so $cc=c$), and $iU=U$ for $U$ open (so $ii=i$).

*Claim:* $cici=ci$ and $icic=ic$.

- $iciE\subseteq ciE$, and applying $c$, $ciciE\subseteq cciE=ciE$. Also $iE$ is an open subset of $ciE$, so $iE\subseteq iciE$, and applying $c$, $ciE\subseteq ciciE$.
- $icE\subseteq cicE$ with $icE$ open, so $icE\subseteq icicE$. Also $icE\subseteq cE$ with $cE$ closed, so $cicE\subseteq cE$, and applying $i$, $icicE\subseteq icE$.

Any finite string of $c$'s and $i$'s reduces by $cc=c$, $ii=i$ to an alternating one, and an alternating string of length at least $4$ contains $cici$ or $icic$, so can be shortened. Hence the only sets obtainable are
$$E,\quad cE,\quad icE,\quad cicE,\quad iE,\quad ciE,\quad iciE,$$
at most seven. The inclusions among them are $iE\subseteq iciE\subseteq ciE\subseteq cicE\subseteq cE$, $iciE\subseteq icE\subseteq cicE$ and $iE\subseteq E\subseteq cE$.

**(v)** Let
$$E=(0,1)\cup(1,2)\cup\{3\}\cup(\mathbb Q\cap[4,5]).$$
Then

| set | value |
|---|---|
| $E$ | $(0,1)\cup(1,2)\cup\{3\}\cup(\mathbb Q\cap[4,5])$ |
| $\overline E$ | $[0,2]\cup\{3\}\cup[4,5]$ |
| $(\overline E)^\circ$ | $(0,2)\cup(4,5)$ |
| $\overline{(\overline E)^\circ}$ | $[0,2]\cup[4,5]$ |
| $E^\circ$ | $(0,1)\cup(1,2)$ |
| $\overline{E^\circ}$ | $[0,2]$ |
| $(\overline{E^\circ})^\circ$ | $(0,2)$ |

using that rationals and irrationals are dense. The seven are distinct: $E$ is the only one containing some but not all points of $(4,5)$. Of the rest, $\overline E$, $(\overline E)^\circ$, $\overline{(\overline E)^\circ}$ contain $(4,5)$ and are told apart by the points $3$ and $0$; $E^\circ$, $\overline{E^\circ}$, $(\overline{E^\circ})^\circ$ miss $(4,5)$ and are told apart by the points $1$ and $0$.

## Final answers
- $\overline{\mathbb R^n\setminus E}=\mathbb R^n\setminus E^\circ$; $cici=ci$, $icic=ic$; at most 7 sets.
- Example: $E=(0,1)\cup(1,2)\cup\{3\}\cup(\mathbb Q\cap[4,5])$, with the seven sets tabulated above (examples are not unique).

## Check output
`PASS: 18724 model sets satisfy (iii), the length-4 reductions and orbit <= 7; the example gives exactly 7`

Confidence: high. Exposure: none.
