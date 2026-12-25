# IB/linear-algebra/sheet-2/q05: blind solution

Let $n=\dim V$.

**(i)** *Existence of $v$.* Suppose $v,\alpha(v)$ are dependent for every $v$. Then for each $v\ne0$, $\alpha(v)=\lambda_vv$ for a scalar $\lambda_v$. All $\lambda_v$ are equal: if $v,w$ are dependent and non-zero, $w=cv$ and $\lambda_w=\lambda_v$ by linearity; if independent, $\lambda_{v+w}(v+w)=\alpha(v+w)=\lambda_vv+\lambda_ww$ gives $\lambda_v=\lambda_{v+w}=\lambda_w$. So $\alpha=\lambda\,\mathrm{id}$, and $0=\operatorname{tr}\alpha=n\lambda$. Since $n\geq1$ (if $n=0$ then $\alpha=0$) and the field is $\mathbb R$, $\lambda=0$ and $\alpha=0$. Contrapositive: if $\alpha\ne0$ some $v$ has $v,\alpha(v)$ independent.

*Basis.* Induct on $n$. If $\alpha=0$ any basis works; this covers $n\le1$, where trace zero forces $\alpha=0$. Let $n\ge2$, $\alpha\neq0$. Choose $v$ as above, set $e_1=v,\ e_2=\alpha(v)$ and extend to a basis $e_1,\dots,e_n$. Let $W=\langle e_2,\dots,e_n\rangle$, so $V=\langle e_1\rangle\oplus W$, let $\pi:V\to W$ be projection along $e_1$, and $\alpha_W=\pi\alpha|_W:W\to W$. Since $\alpha(e_1)=e_2\in W$, the matrix of $\alpha$ is
$$\begin{pmatrix}0&r\\ c&B\end{pmatrix},\qquad B=[\alpha_W],$$
so $\operatorname{tr}\alpha_W=\operatorname{tr}\alpha-0=0$. By induction $W$ has a basis $f_2,\dots,f_n$ in which $\alpha_W$ has zero diagonal. In the basis $e_1,f_2,\dots,f_n$ of $V$: $\alpha(e_1)=e_2\in W$ has zero $e_1$-coefficient, and $\alpha(f_j)=r_je_1+\alpha_W(f_j)$ has zero $f_j$-coefficient. All diagonal entries are $0$. $\square$

**(ii)** In a basis as in (i), let $A=(a_{ij})$ with $a_{ii}=0$. Let $\beta,\gamma$ have matrices
$$D=\operatorname{diag}(1,2,\dots,n),\qquad C_{ij}=\frac{a_{ij}}{i-j}\ (i\ne j),\quad C_{ii}=0 .$$
Then $(DC-CD)_{ij}=iC_{ij}-C_{ij}j=(i-j)C_{ij}=a_{ij}$ for $i\neq j$, and it is $0=a_{ii}$ for $i=j$. So $\alpha=\beta\gamma-\gamma\beta$. $\square$

## Final results
- (i) proved by "all vectors eigenvectors implies scalar" and induction via projection to a complement.
- (ii) $\beta=\operatorname{diag}(1,\dots,n)$, $\gamma_{ij}=a_{ij}/(i-j)$, zero diagonal.

## Check output
`46 exact trace-zero matrices: zero-diagonal basis found and A=bc-cb verified` (sizes 1 to 5, exact rationals, running the algorithm of the proof).

Confidence: high. No problem with the statement.
