Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx82

Transcription against an05-2 page 1, Question 5: ok.

## Solution

Suppose $E$ is open and closed but neither $\varnothing$ nor $\mathbb R^n$. Choose $x\in E$ and $y\in\mathbb R^n\setminus E$; so $x\ne y$. Let $\gamma(t)=tx+(1-t)y$ for $t\in[0,1]$, and let $f(t)=1$ if $\gamma(t)\in E$, $f(t)=0$ otherwise. Then $\gamma(1)=x$ and $\gamma(0)=y$, so $f(1)=1$, $f(0)=0$. Also $\|\gamma(s)-\gamma(t)\|=|s-t|\,\|x-y\|$.

**f is continuous.** Fix $t\in[0,1]$. Let $A=E$ if $\gamma(t)\in E$ and $A=\mathbb R^n\setminus E$ otherwise. $A$ is open: in the first case because $E$ is open, in the second because $E$ is closed. So there is $r>0$ with $B(\gamma(t),r)\subset A$. Put $\delta=r/\|x-y\|>0$. If $s\in[0,1]$ and $|s-t|<\delta$, then $\|\gamma(s)-\gamma(t)\|<r$, so $\gamma(s)\in A$ and $f(s)=f(t)$. Thus $f$ is constant near $t$, hence continuous at $t$.

**Contradiction.** By the intermediate value theorem on $[0,1]$, $f$ takes the value $\frac12$, but $f$ only takes the values $0$ and $1$. So $E=\varnothing$ or $E=\mathbb R^n$. $\square$

Remarks. Both sets are open and closed, so both cases occur. For $n=0$, $\mathbb R^0$ is one point and the claim is trivial.

## Final answers

$E=\mathbb R^n$ or $E=\varnothing$; the indicator $f$ is locally constant, hence continuous, with $f(0)=0$, $f(1)=1$, contradicting the intermediate value theorem.

## Check output

```
PASS IB/analysis-ii/sheet-2/qx82: segment identity and endpoint values; jump occurs at boundary for non-clopen sample
```

Confidence: high.

Exposure: none.
