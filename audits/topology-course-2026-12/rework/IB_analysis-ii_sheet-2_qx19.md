Blind audit rework (Claude Opus 5.5 fresh auditor subagent, 2026-12-16).

# IB/analysis-ii/sheet-2/qx19

## Transcription
transcription: ok. Rendered private/raw/sheets/IB/analysis-ii/2013-14/sheet-2.pdf page 2 at 150 dpi; question 8
reads word for word as the packet text ("Let d and d' denote the usual and discrete metrics respectively on R. Show
that all functions f from R with metric d' to R with metric d are continuous. What are the continuous functions from
R with metric d to R with metric d'?"). All symbols and the order (d', d) / (d, d') agree.

## Solution
Notation: d(x,y)=|x-y|; d'(x,y)=0 if x=y and 1 otherwise. A map f:(M,\rho)\to(N,\sigma) is continuous iff for every
x\in M and \varepsilon>0 there is \delta>0 with \rho(x,y)<\delta \Rightarrow \sigma(f(x),f(y))<\varepsilon.

### Part 1: every f:(R,d')\to(R,d) is continuous
Let f be any function, x\in R, \varepsilon>0. Take \delta=1/2. If d'(x,y)<1/2 then d'(x,y)=0, so y=x and
|f(y)-f(x)|=0<\varepsilon. Hence f is continuous at every x.
(Equivalently: every subset U of (R,d') is open, since for u\in U the ball B_{d'}(u,1/2)=\{u\}\subseteq U; so every
preimage f^{-1}(V) is open.)

### Part 2: continuous maps (R,d)\to(R,d') are exactly the constant maps
*Constants are continuous.* If f\equiv c then f^{-1}(V) is \emptyset (c\notin V) or R (c\in V), both open in (R,d).

*Continuous maps are constant.* Let f:(R,d)\to(R,d') be continuous.

Step 1 (locally constant). For x\in R apply continuity with \varepsilon=1/2: there is \delta_x>0 with
|y-x|<\delta_x \Rightarrow d'(f(y),f(x))<1/2, i.e. f(y)=f(x). So f is constant on (x-\delta_x,x+\delta_x).

Step 2 (constant). Suppose a<b. Let S=\{t\in[a,b] : f \text{ is constant on } [a,t]\}. Then a\in S, S\subseteq[a,b] is
bounded above, so s=\sup S exists and a\le s\le b (completeness of R). Also S is an interval [a,\cdot): if t\in S and
a\le t'\le t then t'\in S. Let \delta=\delta_s from Step 1. Choose t\in S with t>s-\delta (possible by the definition
of supremum; if s=a take t=a). Then t\in(s-\delta,s]. f is constant on [a,t] and constant on (s-\delta,s+\delta); these
two sets share the point t, so f is constant on their union, which contains [a,t'] where t'=\min(s+\delta/2,b).
Thus t'\in S, so t'\le s, which forces t'=b (as s+\delta/2>s), i.e. b\le s, so s=b and b=t'\in S. Hence f(b)=f(a).
Since a<b were arbitrary, f(a)=f(b) for all a,b: f is constant.

(Alternative view: each fibre f^{-1}(\{c\}) is open, as \{c\} is open in (R,d'), and its complement
f^{-1}(R\setminus\{c\}) is also open; (R,d) is connected, so each fibre is \emptyset or R. Step 2 is exactly the proof
that R is connected, specialised.)

## Final answers
- Every function (R,d')\to(R,d) is continuous (\delta=1/2 works; all subsets of a discrete space are open).
- The continuous functions (R,d)\to(R,d') are precisely the constant functions.

## Check output (python3 IB_analysis-ii_sheet-2_qx19_check.py)
```
discrete metric axioms: ok on 8000 triples
delta=1/2 works for sample (arbitrary) functions: ok
indicator of [0,oo): x_n=-1/n -> 0 but d'(g(x_n),g(0)) = 1 for n<=2000: ok
constant map preimages are empty or everything: ok
```

## Confidence
Very high. Elementary; the only substantive step is the connectedness (sup) argument, proved in full above.
