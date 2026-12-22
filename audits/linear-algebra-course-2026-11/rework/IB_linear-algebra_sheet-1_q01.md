Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-1/q01

Transcription against page 1 of the archived PDF: ok.

## Solution

Here $\dim V=n\ge1$, and each list has $n$ vectors. A list of $n$ vectors in an $n$-dimensional space is a basis if and only if it spans, and if and only if it is linearly independent.

**(a) Always a basis.** Let $W$ be the span of the list. Then $e_n\in W$. If $e_{i+1}\in W$ with $1\le i\le n-1$, then $e_i=(e_i+e_{i+1})-e_{i+1}\in W$. By downward induction $W$ contains every $e_i$, so the list spans $V$ and is a basis. (For $n=1$ the list is just $e_1$.)

**(b) A basis if and only if $n$ is odd.** Write $v_i=e_i+e_{i+1}$ for $1\le i\le n$, with indices modulo $n$, so $e_{n+1}=e_1$. Suppose $\sum_i\lambda_iv_i=0$. The coefficient of $e_i$ is $\lambda_i+\lambda_{i-1}$ (indices modulo $n$), so $\lambda_i=-\lambda_{i-1}$ for all $i$. Going once round the cycle, $\lambda_i=(-1)^{i-1}\lambda_1$ for $1\le i\le n$ and $\lambda_1=-\lambda_n=(-1)^n\lambda_1$.

- $n$ odd: $\lambda_1=-\lambda_1$, so $\lambda_1=0$ and all $\lambda_i=0$. The list is independent, hence a basis.
- $n$ even: $\sum_{i=1}^n(-1)^{i-1}v_i=0$, because $e_i$ occurs with coefficient $(-1)^{i-1}+(-1)^{i-2}=0$ for $i\ge2$, and $e_1$ with coefficient $1+(-1)^{n-1}=0$. This is a non-trivial relation, so the list is not a basis.

Small cases: for $n=1$ the list is $2e_1$, a basis; for $n=2$ it is $e_1+e_2$ twice, not a basis.

**(c) A basis if and only if $n$ is even.** The $j$th vector is $w_j=e_j+(-1)^je_{n+1-j}$ for $1\le j\le n$; this gives the printed first, second and last vectors. Put $k=n+1-j$, so $w_k=e_k+(-1)^ke_j$.

- $n$ even: $j+k=n+1$ is odd, so $j\ne k$ and $(-1)^k=-(-1)^j$. With $s=(-1)^j$,
$$w_j=e_j+se_k,\qquad w_k=e_k-se_j .$$
Then $w_j-sw_k=e_j+s^2e_j=2e_j$ and $sw_j+w_k=2e_k$. So the span contains $e_j$ for every $j$; the list spans and is a basis.
- $n$ odd: $j+k$ is even, so $(-1)^k=(-1)^j$. For $n\ge3$ take $j=1$, $k=n$: $w_n=e_n-e_1=-w_1$, so the list is linearly dependent and not a basis. For $n=1$ the list is the single vector $e_1-e_1=0$, which is not a basis either.

Remark: relative to $e_1,\dots,e_n$ the determinants are $1$ in (a), $1+(-1)^{n+1}$ in (b), and $2^{n/2}$ ($n$ even) or $0$ ($n$ odd) in (c).

## Final answers

- (a) basis for every $n$.
- (b) basis if and only if $n$ is odd.
- (c) basis if and only if $n$ is even.

## Check output

```
PASS IB/linear-algebra/sheet-1/q01: (a) always, (b) iff n odd, (c) iff n even, n=1..12
```

## Confidence and exposure

Confidence: high. Exposure: none.
