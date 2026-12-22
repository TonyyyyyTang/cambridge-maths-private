Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/linear-algebra/sheet-2/q11

**Transcription:** ok (compared with page 2).

## Solution

Let $\Phi:P^*\to\mathbb R^{\mathbb N}$, $\Phi(\xi)=(\xi(t^n))_{n\ge0}$ (indices start at 0).

*Linear:* $(\lambda\xi+\mu\eta)(t^n)=\lambda\xi(t^n)+\mu\eta(t^n)$ for each $n$.

*Injective:* if $\xi(t^n)=0$ for all $n$, then $\xi$ vanishes on the spanning set $\{t^n\}$ of $P$, so $\xi=0$.

*Surjective:* given $(a_n)$, each $p\in P$ is uniquely a finite sum $p=\sum_n c_nt^n$. Set $\xi(p)=\sum_nc_na_n$, a finite sum, so well defined for an arbitrary sequence. It is linear since the coefficients $c_n$ depend linearly on $p$, and $\xi(t^n)=a_n$.

So $\Phi$ is an isomorphism.

For linear $T:P\to P$, $T^*\xi=\xi\circ T$, so if $\xi\leftrightarrow(a_n)$ then $T^*\xi$ corresponds to the sequence with $n$th term $\xi(T(t^n))$.

**(a)** $D(t^n)=nt^{n-1}$ (and $D1=0$), so $D^*(a)_n=na_{n-1}$, with $0$th term $0$:
\[D^*(a_0,a_1,a_2,\dots)=(0,a_0,2a_1,3a_2,\dots).\]

**(b)** $S(t^n)=t^{2n}$, so $S^*(a)_n=a_{2n}$:
\[S^*(a_0,a_1,a_2,\dots)=(a_0,a_2,a_4,a_6,\dots).\]

**(c)** $DS(t^n)=D(t^{2n})=2nt^{2n-1}$ (zero for $n=0$), so $(DS)^*(a)_n=2na_{2n-1}$:
\[(DS)^*(a_0,a_1,a_2,\dots)=(0,2a_1,4a_3,6a_5,\dots).\]

**(d)** $SD(t^n)=S(nt^{n-1})=nt^{2n-2}$ (zero for $n=0$), so $(SD)^*(a)_n=na_{2n-2}$:
\[(SD)^*(a_0,a_1,a_2,\dots)=(0,a_0,2a_2,3a_4,\dots).\]

**Verification.** Let $b=D^*a$, so $b_0=0$, $b_m=ma_{m-1}$ for $m\ge1$. Then $(S^*D^*a)_n=b_{2n}$, which is $0$ for $n=0$ and $2na_{2n-1}$ for $n\geq1$. This is (c), so $(DS)^*=S^*D^*$.

Let $c=S^*a$, so $c_m=a_{2m}$. Then $(D^*S^*a)_n$ is $0$ for $n=0$ and $nc_{n-1}=na_{2n-2}$ for $n\ge1$. This is (d), so $(SD)^*=D^*S^*$.

(In general $(DS)^*\xi=\xi\circ D\circ S=S^*(D^*\xi)$, and similarly for $SD$.)

## Final answers
- $D^*$: $(0,a_0,2a_1,3a_2,\dots)$, $n$th term $na_{n-1}$.
- $S^*$: $(a_0,a_2,a_4,\dots)$, $n$th term $a_{2n}$.
- $(DS)^*$: $(0,2a_1,4a_3,6a_5,\dots)$, $n$th term $2na_{2n-1}$.
- $(SD)^*$: $(0,a_0,2a_2,3a_4,\dots)$, $n$th term $na_{2n-2}$.

## Check output
`PASS: D*, S*, (DS)*=S*D*, (SD)*=D*S* on t^n for n < 40`

Confidence: high. Exposure: none.
