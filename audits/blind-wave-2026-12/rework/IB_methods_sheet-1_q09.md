# IB/methods/sheet-1/q09 — blind solution

Write $u=u_n=(x^2-1)^n$ and $c_n=1/(2^nn!)$, so $q_n=c_nu^{(n)}$. ($n=0$ gives $q_0=1$, consistent with everything below.)

**(a)(i)** $u=x^{2n}+(\text{lower powers})$, so $u^{(n)}=\frac{(2n)!}{n!}x^n+(\text{lower})$. Hence $q_n$ is a polynomial with leading coefficient $\frac{(2n)!}{2^n(n!)^2}\neq0$: its degree is exactly $n$.

**(a)(ii)** $u=(x-1)^n(x+1)^n$. By Leibniz, $u^{(n)}=\sum_r\binom nr[(x-1)^n]^{(r)}[(x+1)^n]^{(n-r)}$. At $x=1$ every term with $r<n$ has a factor $(x-1)$ and vanishes; the term $r=n$ gives $n!\,2^n$. So $q_n(1)=1$.

**(a)(iii)** $u'=2nx(x^2-1)^{n-1}$, so $(x^2-1)u'-2nxu=0$. Differentiate $n+1$ times (Leibniz; $x^2-1$ has three non-zero derivatives of order 0,1,2, and $x$ two):
\[
(x^2-1)u^{(n+2)}+2(n+1)xu^{(n+1)}+n(n+1)u^{(n)}-2nxu^{(n+1)}-2n(n+1)u^{(n)}=0,
\]
i.e. $(x^2-1)u^{(n+2)}+2xu^{(n+1)}-n(n+1)u^{(n)}=0$. Multiplying by $-c_n$,
\[(1-x^2)q_n''-2xq_n'+n(n+1)q_n=0 .\]

**(b)(i)** $P_n$ is by definition the polynomial solution of this equation (parameter $n(n+1)$) with $P_n(1)=1$. Let $W=q_nP_n'-q_n'P_n$. From the two equations $\big((1-x^2)W\big)'=q_n\big((1-x^2)P_n'\big)'-P_n\big((1-x^2)q_n'\big)'=-n(n+1)(q_nP_n-P_nq_n)=0$. So $(1-x^2)W$ is constant, and it is $0$ at $x=1$ since $W$ is a polynomial. Thus $W=0$ on $(-1,1)$, where the ODE is regular, and the two non-zero solutions are proportional there, hence identically (polynomials). Their values at $1$ are both 1, so $q_n=P_n$.

**Boundary fact.** $u$ has zeros of order $n$ at $x=\pm1$, so $u^{(k)}(\pm1)=0$ for $0\le k\le n-1$. $(*)$

**(b)(iii)** Let $m<n$. Integrate by parts $m$ times, moving derivatives to $x^m$; the boundary terms contain $u^{(n-1)},\dots,u^{(n-m)}$ and vanish by $(*)$. So
\[
\int_{-1}^1x^mu^{(n)}dx=(-1)^mm!\int_{-1}^1u^{(n-m)}dx=(-1)^mm!\,\big[u^{(n-m-1)}\big]_{-1}^1=0,
\]
as $0\le n-m-1\le n-1$. Hence $\int_{-1}^1x^mP_n\,dx=0$.

**(b)(ii)** Integrate by parts $n$ times; again all boundary terms vanish by $(*)$, and $u^{(2n)}=(2n)!$:
\[
\int_{-1}^1P_n^2dx=c_n^2(-1)^n\int_{-1}^1u\,u^{(2n)}dx=\frac{(2n)!}{2^{2n}(n!)^2}I_n,\qquad I_n=\int_{-1}^1(1-x^2)^ndx .
\]
For $n\ge1$, parts gives $I_n=2n\int x^2(1-x^2)^{n-1}dx=2n(I_{n-1}-I_n)$, so $I_n=\frac{2n}{2n+1}I_{n-1}$, $I_0=2$. Therefore
\[
I_n=2\prod_{r=1}^n\frac{2r}{2r+1}=\frac{2\,(2^nn!)^2}{(2n+1)!},\qquad
\int_{-1}^1P_n^2dx=\frac{(2n)!}{2^{2n}(n!)^2}\cdot\frac{2^{2n+1}(n!)^2}{(2n+1)!}=\frac2{2n+1}.
\]

## Final results
- $\deg q_n=n$, leading coefficient $(2n)!/(2^n n!^2)$; $q_n(1)=1$; $(1-x^2)q_n''-2xq_n'+n(n+1)q_n=0$.
- $q_n=P_n$; $\int P_n^2=2/(2n+1)$; $\int x^mP_n=0$ for $m<n$.

## Check output
`n=0..10: degree, leading coeff, q_n(1)=1, Legendre ODE, q_n=P_n, norm 2/(2n+1), moments: OK` (P_n built independently from the ODE's power series.)

Confidence: high. Statement: no problem (it tacitly uses the definition of $P_n$ as the polynomial solution with $P_n(1)=1$).
