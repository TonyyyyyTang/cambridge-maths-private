Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx02

Transcription against 24sheet2 page 1, Question 1: ok. (The print has a missing bracket in $d'(f(x),f(y)<\epsilon$; the packet keeps it. It should read $d'(f(x),f(y))<\epsilon$.)

Conventions: $N\subset X$ is a neighbourhood of $x$ if there is an open $U$ with $x\in U\subset N$. In a metric space this holds iff $B(x,r)\subset N$ for some $r>0$: an open $U\ni x$ contains a ball about $x$ by definition of open, and conversely $B(x,r)$ is itself open, since $B(y,r-d(x,y))\subset B(x,r)$ for $y\in B(x,r)$ by the triangle inequality. A set is open iff it is a neighbourhood of each of its points; closed means that the complement is open.

The $\epsilon$-$\delta$ condition says exactly: for each $\epsilon>0$ there is $\delta>0$ with $B(x,\delta)\subset f^{-1}(B(f(x),\epsilon))$. (*)

## (a)

Suppose (*) holds and $V$ is a neighbourhood of $f(x)$. Take $\epsilon>0$ with $B(f(x),\epsilon)\subset V$, then $\delta$ from (*). Then $B(x,\delta)\subset f^{-1}(B(f(x),\epsilon))\subset f^{-1}(V)$, so $f^{-1}(V)$ is a neighbourhood of $x$.

Conversely suppose preimages of neighbourhoods of $f(x)$ are neighbourhoods of $x$. Given $\epsilon>0$, $V=B(f(x),\epsilon)$ is a neighbourhood of $f(x)$, so $f^{-1}(V)$ contains $B(x,\delta)$ for some $\delta>0$. This is (*).

## (b)

Suppose $f$ is continuous at every point, and $V\subset Y$ is open. If $x\in f^{-1}(V)$ then $f(x)\in V$, so $V$ is a neighbourhood of $f(x)$, and by (a) $f^{-1}(V)$ is a neighbourhood of $x$. This holds for each $x\in f^{-1}(V)$, so $f^{-1}(V)$ is open (trivially if it is empty).

Conversely suppose preimages of open sets are open. Let $x\in X$ and let $V$ be a neighbourhood of $f(x)$; take $W$ open with $f(x)\in W\subset V$. Then $f^{-1}(W)$ is open and $x\in f^{-1}(W)\subset f^{-1}(V)$, so $f^{-1}(V)$ is a neighbourhood of $x$. By (a), $f$ is continuous at $x$.

## (c)

For every $V\subset Y$, $f^{-1}(Y\setminus V)=X\setminus f^{-1}(V)$, since $f(x)\notin V$ iff $x\notin f^{-1}(V)$. (**)

If $f$ is continuous and $V$ is closed, then $Y\setminus V$ is open, so by (b) and (**) $X\setminus f^{-1}(V)$ is open, that is $f^{-1}(V)$ is closed. Conversely, if preimages of closed sets are closed and $W$ is open, then $Y\setminus W$ is closed, so $X\setminus f^{-1}(W)=f^{-1}(Y\setminus W)$ is closed and $f^{-1}(W)$ is open. By (b) $f$ is continuous.

## Final answers

All three equivalences proved. Key facts: continuity at $x$ is $B(x,\delta)\subset f^{-1}(B(f(x),\epsilon))$; open means neighbourhood of each point; preimages commute with complements.

## Check output

(The finite check covers the logic of (b) and (c) over all topologies on three points; it supplements the proof and does not replace it.)

```
PASS IB/analysis-ii/sheet-2/qx02: 22707 finite maps (9867 continuous) agree; real samples agree
```

Confidence: high.

Exposure: none.
