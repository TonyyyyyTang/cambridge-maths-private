Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx14

Transcription against PDF page 1 (question 1): ok.

## Solution
The 7-adic metric on $\mathbb Z$ is $d(x,x)=0$ and, for $x\neq y$, $d(x,y)=7^{-k}$ where $7^k$ is the highest power of $7$ dividing $x-y$ (so $x-y=7^ka$ with $k\geq0$ and $7\nmid a$).

For $n\ge0$, $7^n-0=7^n\cdot1\ne0$ and $7\nmid1$, so the highest power of $7$ dividing $7^n-0$ is $7^n$ and
$$d(7^n,0)=7^{-n}.$$
Given $\varepsilon>0$ choose $N$ with $7^{-N}<\varepsilon$ (possible as $7^{-N}\to0$ in $\mathbb R$). For all $n\ge N$, $d(7^n,0)=7^{-n}\le7^{-N}<\varepsilon$. Hence $7^n\to0$ in $(\mathbb Z,d)$. $\square$

Remark: if the metric is normalised differently, $d(x,y)=c_k$ with $c_k>0$ and $c_k\to0$ (such as $c_k=1/(k+1)$ or $c^{k}$, $0<c<1$), the same computation gives $d(7^n,0)=c_n\to0$.

## Final answer
$d(7^n,0)=7^{-n}\to0$, so $7^n\to0$ in the 7-adic metric.

## Check output
```
PASS: d(7^n,0) = 7^-n for n < 200 and the tail estimate holds
```

## Confidence and exposure
Confidence: high. Exposure: none.
