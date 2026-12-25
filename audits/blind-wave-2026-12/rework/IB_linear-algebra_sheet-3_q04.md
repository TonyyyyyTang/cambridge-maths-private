# IB/linear-algebra/sheet-3/q04: blind solution

The sheet does not reproduce the statement ("stated in lectures"; checked against the page). I prove the standard version, plus the usual equivalent descriptions of the summands so that any common variant is covered.

**Theorem.** Let $V$ be a finite-dimensional complex vector space, $\alpha\in\mathrm{End}(V)$, with minimal polynomial $m_\alpha(t)=\prod_{i=1}^k(t-\lambda_i)^{c_i}$, the $\lambda_i$ distinct and $c_i\ge1$. Let $V_j=\ker(\alpha-\lambda_j\iota)^{c_j}$. Then
$$V=V_1\oplus\cdots\oplus V_k .$$
Each $V_j$ is $\alpha$-invariant.

(Over any field the same proof works if $m_\alpha$ splits into linear factors. Take $V\neq0$; if $V=0$ there is nothing to prove.)

**Proof.** Put $p_j(t)=\prod_{i\ne j}(t-\lambda_i)^{c_i}$, so $m_\alpha=(t-\lambda_j)^{c_j}p_j$. No $\lambda_i$ is a root of all the $p_j$ (as $p_i(\lambda_i)\neq0$), and every root of $p_1$ (when $k>1$) is some $\lambda_i$, so $p_1,\dots,p_k$ have no common non-constant factor (if $k=1$, $p_1=1$). By Euclid's algorithm in $\mathbb C[t]$ there are polynomials $q_j$ with $\sum_jq_jp_j=1$. Let
$$\pi_j=q_j(\alpha)p_j(\alpha),\qquad\text{so}\qquad\sum_{j=1}^k\pi_j=\iota .$$

*Image.* Polynomials in $\alpha$ commute, so $(\alpha-\lambda_j\iota)^{c_j}\pi_j=q_j(\alpha)m_\alpha(\alpha)=0$. Hence $\operatorname{Im}\pi_j\subseteq V_j$.

*Sum.* For $v\in V$, $v=\sum_j\pi_j(v)$ with $\pi_j(v)\in V_j$. So $V=\sum_jV_j$.

*Directness.* If $i\ne j$, $(t-\lambda_j)^{c_j}$ divides $p_i$, so $\pi_i$ vanishes on $V_j$. Hence for $v\in V_j$, $v=\sum_i\pi_i(v)=\pi_j(v)$. If $\sum_jv_j=0$ with $v_j\in V_j$, applying $\pi_i$ gives $v_i=0$, for every $i$. So the sum is direct (and $\pi_j$ is the projection onto $V_j$ along the others).

*Invariance.* If $v\in V_j$ then $(\alpha-\lambda_j\iota)^{c_j}\alpha v=\alpha(\alpha-\lambda_j\iota)^{c_j}v=0$. $\qquad\blacksquare$

**Complements.** Let $n=\dim V$ and $\chi_\alpha(t)=\prod(t-\lambda_i)^{a_i}$ (the roots of $m_\alpha$ and $\chi_\alpha$ are the same, namely the eigenvalues).

1. *$\alpha|_{V_j}$ has minimal polynomial $(t-\lambda_j)^{c_j}$; in particular $V_j\ne0$.* It is $(t-\lambda_j)^d$ with $d\le c_j$, since $(t-\lambda_j)^{c_j}$ annihilates $\alpha|_{V_j}$. Then $(t-\lambda_j)^dp_j(t)$ evaluated at $\alpha$ kills $V_j$ and every other $V_i$, hence $V$; so $m_\alpha$ divides it and $d\ge c_j$.
2. *$V_j=\ker(\alpha-\lambda_j\iota)^r$ for every $r\ge c_j$; in particular $V_j=\ker(\alpha-\lambda_j\iota)^n=\{v:(\alpha-\lambda_j\iota)^rv=0\text{ for some }r\}$.* "$\subseteq$" is clear. Conversely let $(\alpha-\lambda_j\iota)^rv=0$ and $v=\sum v_i$, $v_i\in V_i$. By invariance and directness $(\alpha-\lambda_j\iota)^rv_i=0$ for each $i$. If $i\ne j$, $\alpha-\lambda_j\iota$ is injective on $V_i$: if $w\in V_i$ and $\alpha w=\lambda_jw$ then $0=(\alpha-\lambda_i\iota)^{c_i}w=(\lambda_j-\lambda_i)^{c_i}w$, so $w=0$. Hence $v_i=0$ for $i\neq j$, and $v=v_j\in V_j$. (By Cayley–Hamilton $c_j\le a_j\le n$, so $r=n$ is allowed; and an arbitrary $r$ may be increased to at least $c_j$.)
3. *$\dim V_j=a_j$.* By 1 the only eigenvalue of $\alpha|_{V_j}$ is $\lambda_j$, so its characteristic polynomial is $(t-\lambda_j)^{\dim V_j}$. In a basis adapted to $V=\bigoplus V_j$ the matrix of $\alpha$ is block diagonal, so $\chi_\alpha=\prod(t-\lambda_j)^{\dim V_j}$; compare exponents.

## Final results
- $V=\bigoplus_j\ker(\alpha-\lambda_j\iota)^{c_j}$, summands $\alpha$-invariant, projections $\pi_j=q_j(\alpha)p_j(\alpha)$ polynomials in $\alpha$.
- $\ker(\alpha-\lambda_j\iota)^{c_j}=\ker(\alpha-\lambda_j\iota)^{n}$, of dimension the algebraic multiplicity $a_j$.

## Check output (`IB_linear-algebra_sheet-3_q04_check.py`)
```
projections, direct sum, dim V_j=a_j, exponent c_j exact: all OK
```

## Confidence
High for the proof. The exact lecture wording of the theorem is not on the sheet, so the statement proved is the standard one.
