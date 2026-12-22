Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx49
Transcription against sheet-2.pdf page 2, question 15 (starred): ok.

Part (b) does not repeat it, but as printed it needs the hypothesis that the open sets $U_\alpha$ cover $C$; without it the claim is false (e.g. $C\ne\emptyset$ and every $U_\alpha=\emptyset$). I assume it. $B_\epsilon(\mathbf v)$ is the open ball in $V$. Sequentially compact: every sequence in $C$ has a subsequence converging to a point of $C$.

If $C=\emptyset$, the empty set of points and the empty subfamily work and any $\epsilon$ will do. Let $C\ne\emptyset$.

## (a)
Suppose no finite set of points of $C$ works for some $\epsilon>0$. Pick $\mathbf v_1\in C$. Given $\mathbf v_1,\dots,\mathbf v_k\in C$, the balls $B_\epsilon(\mathbf v_i)$, $i\le k$, do not cover $C$, so pick $\mathbf v_{k+1}\in C$ outside all of them. This gives a sequence in $C$ with $\|\mathbf v_i-\mathbf v_j\|\ge\epsilon$ for all $i\ne j$. No subsequence is Cauchy, so none converges, contradicting sequential compactness. QED

## (b) Existence of epsilon
Suppose no such $\epsilon$ exists. Then for each $n\ge1$, $\epsilon=1/n$ fails: there is $\mathbf v_n\in C$ with $B_{1/n}(\mathbf v_n)\not\subset U_\alpha$ for every $\alpha\in A$. Take a subsequence $\mathbf v_{n_j}\to\mathbf v\in C$. As the $U_\alpha$ cover $C$, $\mathbf v\in U_\beta$ for some $\beta$, and as $U_\beta$ is open there is $\delta>0$ with $B_\delta(\mathbf v)\subset U_\beta$. Choose $j$ with $\|\mathbf v_{n_j}-\mathbf v\|<\delta/2$ and $1/n_j<\delta/2$. If $\mathbf w\in B_{1/n_j}(\mathbf v_{n_j})$ then
$$\|\mathbf w-\mathbf v\|\le\|\mathbf w-\mathbf v_{n_j}\|+\|\mathbf v_{n_j}-\mathbf v\|<\delta .$$
So $B_{1/n_j}(\mathbf v_{n_j})\subset B_\delta(\mathbf v)\subset U_\beta$, a contradiction. QED

## (b) Finite subcover
Take this $\epsilon$. By (a) there are $\mathbf v_1,\dots,\mathbf v_n\in C$ with $C\subset\bigcup_iB_\epsilon(\mathbf v_i)$. For each $i$ choose $\alpha_i$ with $B_\epsilon(\mathbf v_i)\subset U_{\alpha_i}$. Then
$$C\subset\bigcup_{i=1}^nB_\epsilon(\mathbf v_i)\subset\bigcup_{i=1}^nU_{\alpha_i}.$$
(Repeated $\alpha_i$ are harmless.) QED

## Final answer
(a) Proved: otherwise there is an $\epsilon$-separated sequence with no convergent subsequence. (b) Proved: failure for every $1/n$ gives points $\mathbf v_n$ whose limit lies in some $U_\beta$, a contradiction; the finite subcover follows by combining this $\epsilon$ with (a). Standing assumption: the $U_\alpha$ cover $C$.

## Check output
```
PASS greedy nets finite and covering; Lebesgue number 0.075 gives finite subcover [0, 1, 2, 3]
```

## Confidence
Very high. The check only illustrates the constructions.

## Exposure
none
