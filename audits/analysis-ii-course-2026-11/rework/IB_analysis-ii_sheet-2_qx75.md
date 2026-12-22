Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

## Solution

$I$ is path-connected if for all $x,y\in I$ there is a continuous $\gamma:[0,1]\to I$ with $\gamma(0)=x$, $\gamma(1)=y$. The empty set satisfies this vacuously, and it is an interval, $(a,a)$.

**Interval implies path-connected.** Each of the nine forms is the set of real $t$ satisfying a (possibly empty) list of conditions of the types $t>a$, $t\ge a$, $t<b$, $t\le b$. If $x\le t\le y$ and $x,y$ satisfy such a condition, so does $t$: lower conditions pass up from $x$, upper ones pass down from $y$. So

(B) if $x,y\in I$ and $x\le t\le y$ then $t\in I$.

Given $x,y\in I$, let $\gamma(s)=(1-s)x+sy$ for $s\in[0,1]$. It is continuous, runs from $x$ to $y$, and every $\gamma(s)$ lies between $x$ and $y$, so is in $I$ by (B). Hence $I$ is path-connected.

**Path-connected implies interval.** Let $I$ be path-connected. First, (B) holds. Let $x,y\in I$ and $x\le t\le y$, and take a path $\gamma:[0,1]\to I$ from $x$ to $y$. As $\gamma$ is a continuous real function with $\gamma(0)\le t\le\gamma(1)$, the intermediate value theorem gives $s$ with $\gamma(s)=t$. So $t\in I$.

Now a set with (B) is an interval. If $I=\emptyset$ then $I=(a,a)$. Otherwise let $\alpha=\inf I$, or $-\infty$ if $I$ is not bounded below, and $\beta=\sup I$, or $+\infty$ if $I$ is not bounded above. Then $\alpha\le\beta$.

If $\alpha<t<\beta$, then $t$ is not a lower bound of $I$, so some $x\in I$ has $x<t$; and $t$ is not an upper bound, so some $y\in I$ has $y>t$. By (B), $t\in I$. So $(\alpha,\beta)\subset I$. Also every point of $I$ lies between $\alpha$ and $\beta$ inclusive. Hence $I$ is $(\alpha,\beta)$ together with those of the finite endpoints $\alpha,\beta$ that belong to $I$:

- both infinite: $I=(-\infty,\infty)$;
- $\alpha=-\infty$, $\beta$ finite: $I=(-\infty,\beta)$ or $(-\infty,\beta]$;
- $\alpha$ finite, $\beta=+\infty$: $I=(\alpha,\infty)$ or $[\alpha,\infty)$;
- both finite, $\alpha<\beta$: $I$ is $(\alpha,\beta)$, $[\alpha,\beta)$, $(\alpha,\beta]$ or $[\alpha,\beta]$;
- $\alpha=\beta$ finite: $I$ is non-empty and contained in $\{\alpha\}$, so $I=\{\alpha\}=[\alpha,\alpha]$.

In every case $I$ is an interval. $\square$

## Final answers

- Interval implies path-connected: by the straight-line path, using (B).
- Path-connected implies interval: the intermediate value theorem gives (B); then $(\inf I,\sup I)\subset I\subset[\inf I,\sup I]\cap\mathbb R$ gives the nine forms. Empty and one-point sets are included.

## Check

`IB_analysis-ii_sheet-2_qx75_check.py` output:

```
PASS betweenness <=> one of the nine forms for all 128 unions of cells; 29 intervals
```

Transcription against the printed page: ok.

Confidence: high.

Exposure: none.
