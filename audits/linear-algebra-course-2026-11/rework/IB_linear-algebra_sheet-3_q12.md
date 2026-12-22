Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-3/q12

Transcription: ok (compared word for word with page 2 of the archived PDF).

## Solution

**Existence of $\lambda$.** Let $p(\lambda)=\det(A+\lambda B)$. By the Leibniz formula it is a sum of products of $n$ entries $A_{ij}+\lambda B_{ij}$, so $p$ is a polynomial in $\lambda$, with real coefficients, of degree at most $n$. The formula is valid for every complex $\lambda$, and
$$p(i)=\det(A+iB)=\det C\neq0 .$$
So $p$ is not the zero polynomial. A nonzero polynomial of degree at most $n$ has at most $n$ roots, while $\mathbb R$ is infinite. So there is a real $\lambda$ (indeed one among $0,1,\dots,n$) with $p(\lambda)\ne0$, i.e. $A+\lambda B$ invertible. $\square$

**Similarity.** Let $P,Q$ be real $n\times n$ matrices similar over $\mathbb C$: there is an invertible complex $C$ with $Q=CPC^{-1}$, i.e. $CP=QC$. Write $C=A+iB$ with $A,B$ real. Then
$$AP+iBP=QA+iQB .$$
$AP,BP,QA,QB$ are all real because $P$ and $Q$ are, so comparing real and imaginary parts, $AP=QA$ and $BP=QB$. Hence for every real $\lambda$
$$(A+\lambda B)P=Q(A+\lambda B).$$
By the first part choose a real $\lambda$ with $D=A+\lambda B$ invertible. $D$ is real, and $DP=QD$ gives $Q=DPD^{-1}$. So $P$ and $Q$ are similar over $\mathbb R$. $\square$

*Remark.* A choice of $\lambda$ is really needed: $A=\mathrm{diag}(1,0)$, $B=\mathrm{diag}(0,1)$ are both singular, although $A+iB$ and $A+B$ are invertible.

## Final answer

$p(\lambda)=\det(A+\lambda B)$ is a real polynomial of degree $\le n$ with $p(i)=\det C\ne0$, so it has a real non-root $\lambda$. If $CP=QC$ then $AP=QA$, $BP=QB$, so the real invertible $D=A+\lambda B$ satisfies $Q=DPD^{-1}$.

## Check output

`IB_linear-algebra_sheet-3_q12_check.py`:

```
PASS: p(i)=det C, real lambda in 0..n found, and real similarity D P D^-1 = Q verified in 18 cases
```

Confidence: high.

Exposure: none.
