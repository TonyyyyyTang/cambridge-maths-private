Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx37

Transcription against 2018-19 sheet 2, page 1, question 1: ok.

## Solution
Lipschitz equivalent means: there are $c,C>0$ with $c\|x\|\le\|x\|'\le C\|x\|$ for all $x\in V$.

**(a)** Suppose the norms are equivalent. If $\|x\|<1/C$ then $\|x\|'<1$; if $\|x\|'<1$ then $\|x\|\le\|x\|'/c<1/c$. So $r=1/C$, $R=1/c$ work.
Conversely let $B_r\subseteq B'_1\subseteq B_R$ and $x\ne0$. For $0<s<r$, $sx/\|x\|\in B_r\subseteq B'_1$, so $\|x\|'<\|x\|/s$; letting $s\uparrow r$, $\|x\|'\le\|x\|/r$. For $0<s<1$, $sx/\|x\|'\in B'_1\subseteq B_R$, so $s\|x\|<R\|x\|'$; letting $s\uparrow1$, $\|x\|\le R\|x\|'$. Hence $\frac1R\|x\|\le\|x\|'\le\frac1r\|x\|$, trivially also for $x=0$.

**(b)** If the norms are equivalent, $c\|x_n-x\|\le\|x_n-x\|'\le C\|x_n-x\|$, so $\|x_n-x\|\to0$ iff $\|x_n-x\|'\to0$.
Conversely assume the two notions of convergence agree. Suppose there is no $C$ with $\|x\|'\le C\|x\|$ for all $x$. Then for each $n$ there is $x_n$ with $\|x_n\|'>n\|x_n\|$; so $x_n\ne0$. Put $y_n=x_n/\|x_n\|'$. Then $\|y_n\|<1/n$, so $y_n\to0$ for $\|\cdot\|$, but $\|y_n\|'=1$, so $y_n\not\to0$ for $\|\cdot\|'$: contradiction. Exchanging the norms gives $C'>0$ with $\|x\|\le C'\|x\|'$; take $c=1/C'$.

**(c)** Let $N(x)=\|x\|+|\varphi(x)|$. $N\ge0$, and $N(x)=0$ forces $\|x\|=0$, so $x=0$; $N(0)=0$. $N(\lambda x)=|\lambda|\|x\|+|\lambda||\varphi(x)|=|\lambda|N(x)$. $N(x+y)\le\|x\|+\|y\|+|\varphi(x)|+|\varphi(y)|=N(x)+N(y)$. So $N$ is a norm.
If $N$ is Lipschitz equivalent to $\|\cdot\|$, then $N(x)\le C\|x\|$ for some $C$, so $|\varphi(x)-\varphi(y)|=|\varphi(x-y)|\le C\|x-y\|$ and $\varphi$ is continuous. Contrapositively, $\varphi$ not continuous implies not equivalent.

**(d) Yes.** Suppose $V$ is infinite dimensional. Choose linearly independent $e_1,e_2,\dots$, scaled so that $\|e_n\|=1$, and extend to a (Hamel) basis of $V$ (this uses the axiom of choice). Let $\varphi$ be the linear functional with $\varphi(e_n)=n$ for all $n$ and $\varphi=0$ on the other basis vectors. Then $e_n/n\to0$ but $\varphi(e_n/n)=1\not\to0=\varphi(0)$, so $\varphi$ is not continuous. By (c), $\|\cdot\|+|\varphi|$ is a norm on $V$ not Lipschitz equivalent to $\|\cdot\|$. So if every norm is equivalent to $\|\cdot\|$, $V$ is finite dimensional. (The converse is the standard theorem that all norms on a finite dimensional space are equivalent.)

## Final answers
(a) $r=1/C$, $R=1/c$; conversely $\frac1R\|x\|\le\|x\|'\le\frac1r\|x\|$. (b) Proved by the normalised sequence $y_n=x_n/\|x_n\|'$. (c) Norm; equivalence would give $|\varphi|\le C\|\cdot\|$, so $\varphi$ continuous. (d) Yes, via a discontinuous functional $\varphi(e_n)=n$, $\|e_n\|=1$, from a Hamel basis.

## Check output
```
PASS: ball constants, norm axioms, unbounded ratio 1+n for phi(e_n)=n
```

Confidence: high. Exposure: none.
