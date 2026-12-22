Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx56

Transcription: compared with 2013-14 sheet-2.pdf page 2, question 12, at 150 dpi: ok.

Here $\ell^\infty$ is the space of bounded real sequences with $d(a,b)=\sup_i|a_i-b_i|$.

## Solution

**1. A continuous surjection $\mathbb R\to\mathbb R^2$ exists.**

*Step 1: a continuous surjection $g:[0,1]\to[0,1]^2$ (Schoenberg's curve).* Let $\varphi:\mathbb R\to[0,1]$ be the continuous, even function of period 2 with $\varphi=0$ on $[0,\frac13]$, $\varphi=1$ on $[\frac23,1]$, and $\varphi$ linear on $[\frac13,\frac23]$. Define $g=(X,Y)$,
$$X(t)=\sum_{n=1}^\infty2^{-n}\varphi(3^{2n-2}t),\qquad Y(t)=\sum_{n=1}^\infty2^{-n}\varphi(3^{2n-1}t).$$
The terms are continuous and bounded by $2^{-n}$, so by the Weierstrass M-test the series converge uniformly and $X,Y$ are continuous, with values in $[0,1]$.

Let $(p,q)\in[0,1]^2$, and write binary expansions $p=\sum_{n\ge1}a_{2n-1}2^{-n}$, $q=\sum_{n\ge1}a_{2n}2^{-n}$ with each $a_i\in\{0,1\}$ (for $1$ take all digits 1). Let $t=\sum_{i\ge1}2a_i3^{-i}\in[0,1]$. For $m\ge0$,
$$3^mt=\sum_{i\le m}2a_i3^{m-i}+\frac{2a_{m+1}}3+s,\qquad 0\le s=\sum_{i\ge m+2}2a_i3^{m-i}\le\tfrac13 .$$
The first sum is an even integer. So modulo 2, $3^mt$ lies in $[0,\frac13]$ if $a_{m+1}=0$ and in $[\frac23,1]$ if $a_{m+1}=1$; thus $\varphi(3^mt)=a_{m+1}$. Taking $m=2n-2$ and $m=2n-1$ gives $X(t)=p$, $Y(t)=q$. So $g$ is onto.

*Step 2: from the square to the plane.* For $n\ge1$ and $t\in[2n,2n+1]$ let $f(t)=2n\,g(t-2n)-(n,n)$, a continuous map onto $[-n,n]^2$. On $[2n+1,2n+2]$ let $f$ be the affine path from $f(2n+1)$ to $f(2n+2)$, and let $f(t)=f(2)$ for $t\le2$. The pieces agree at the end points, so $f:\mathbb R\to\mathbb R^2$ is continuous, and its image contains $\bigcup_n[-n,n]^2=\mathbb R^2$.

**2. There is no continuous injection $f:\mathbb R^2\to\mathbb R$.** Suppose there is. $\mathbb R^2$ is path-connected, so $I=f(\mathbb R^2)$ is an interval, by the intermediate value theorem along paths. As $f$ is injective, $I$ has more than one point, so it has an interior point $c$, say $c=f(P)$, and there are $Q,R$ with $f(Q)<c<f(R)$. $\mathbb R^2\setminus\{P\}$ is path-connected (join two points by the segment, or if that meets $P$, by two segments through a third point off the line). So there is a path $\gamma$ from $Q$ to $R$ avoiding $P$. By the intermediate value theorem $f\circ\gamma$ takes the value $c$, at a point other than $P$. This contradicts injectivity.

**3. There is no continuous surjection $f:\mathbb R\to\ell^\infty$.** Suppose there is. For $S\subseteq\mathbb N$ let $e_S\in\ell^\infty$ be its indicator sequence. If $S\ne T$ then $d(e_S,e_T)=1$, so the open balls $B(e_S,\frac12)$ are pairwise disjoint (triangle inequality). Each $f^{-1}(B(e_S,\frac12))$ is open by continuity and non-empty by surjectivity, so contains a rational. These sets are disjoint, so choosing one rational in each gives an injection from the power set of $\mathbb N$ into $\mathbb Q$. That is impossible, as the power set of $\mathbb N$ is uncountable.

**4. There is no continuous injection $f:\ell^\infty\to\mathbb R$.** The map $\iota:\mathbb R^2\to\ell^\infty$, $\iota(a,b)=(a,b,0,0,\dots)$, is injective, and continuous since $d(\iota(a,b),\iota(a',b'))=\max(|a-a'|,|b-b'|)$ is at most the Euclidean distance. So $f\circ\iota$ would be a continuous injection $\mathbb R^2\to\mathbb R$, contradicting part 2.

## Final answers
- Continuous surjection $\mathbb R\to\mathbb R^2$: yes (space-filling curve). 
- Continuous injection $\mathbb R^2\to\mathbb R$: no.
- Continuous surjection $\mathbb R\to\ell^\infty$: no ($\ell^\infty$ is not separable).
- Continuous injection $\ell^\infty\to\mathbb R$: no (it contains a copy of $\mathbb R^2$).

## Check output
PASS: Schoenberg curve hits every tested binary target exactly; 0-1 sequences are 1-separated

Confidence: high.

Exposure: none.
