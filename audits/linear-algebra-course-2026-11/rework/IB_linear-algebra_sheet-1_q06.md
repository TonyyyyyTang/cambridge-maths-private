Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-1/q06

Transcription against sheet-1.pdf page 1: ok, no discrepancies.

## Solution

Convention: $\alpha^0=\iota$, so $r_0=\dim V$, $\operatorname{im}\alpha^0=V$, $\ker\alpha^0=\{0\}$.

### (i)

Let $k\ge0$. If $v=\alpha^{k+1}(w)$ then $v=\alpha^k(\alpha(w))\in\operatorname{im}\alpha^k$. If $\alpha^k(v)=0$ then $\alpha^{k+1}(v)=\alpha(0)=0$. Images and kernels of linear maps are subspaces, so $\operatorname{im}\alpha^{k+1}\le\operatorname{im}\alpha^k$ and $\ker\alpha^k\le\ker\alpha^{k+1}$ for all $k\ge0$, which are the two chains.

Taking dimensions of the images, $r_k\ge r_{k+1}$.

The restriction of $\alpha$ to $\operatorname{im}\alpha^k$ has image $\alpha(\operatorname{im}\alpha^k)=\operatorname{im}\alpha^{k+1}$ and kernel $\ker\alpha\cap\operatorname{im}\alpha^k$. By rank-nullity,
$$r_k-r_{k+1}=\dim(\ker\alpha\cap\operatorname{im}\alpha^k).$$
Since $\operatorname{im}\alpha^{k+1}\le\operatorname{im}\alpha^k$, $\ker\alpha\cap\operatorname{im}\alpha^{k+1}\le\ker\alpha\cap\operatorname{im}\alpha^k$, so $r_{k+1}-r_{k+2}\le r_k-r_{k+1}$.

If $r_k=r_{k+1}$, then $0\le r_{k+1}-r_{k+2}\le r_k-r_{k+1}=0$, so $r_{k+1}=r_{k+2}$. By induction $r_{k+\ell}=r_{k+\ell+1}$ for all $\ell\ge0$, so $r_k=r_{k+\ell}$ for all $\ell\ge0$.

### (ii)

Here $r_0=5$, $r_3=0$ and $r_2\ge1$. By (i),
$$5-r_1\ \ge\ r_1-r_2\ \ge\ r_2-r_3=r_2\ \ge1 .$$
So $r_1\ge2r_2$ and $2r_1\le5+r_2$. Together $4r_2\le5+r_2$, so $r_2\le5/3$, i.e. $r_2=1$. Then $2\le r_1\le3$.

Both values occur, over any field. Let $e_1,\dots,e_5$ be a basis of $V$.
- $\alpha:e_3\mapsto e_2\mapsto e_1\mapsto0$, $e_4,e_5\mapsto0$. Then $\operatorname{im}\alpha=\langle e_1,e_2\rangle$, $\operatorname{im}\alpha^2=\langle e_1\rangle$, $\alpha^3=0$: ranks $(2,1)$.
- $\alpha:e_3\mapsto e_2\mapsto e_1\mapsto0$, $e_5\mapsto e_4\mapsto0$. Then $\operatorname{im}\alpha=\langle e_1,e_2,e_4\rangle$, $\operatorname{im}\alpha^2=\langle e_1\rangle$, $\alpha^3=0$: ranks $(3,1)$.

## Final answers
$(\operatorname{rk}\alpha,\operatorname{rk}\alpha^2)\in\{(2,1),(3,1)\}$, and both occur.

## Check output
```
(rk a, rk a^2) in [(2, 1), (3, 1)]
PASS IB/linear-algebra/sheet-1/q06
```
Confidence: high. Exposure: none.
