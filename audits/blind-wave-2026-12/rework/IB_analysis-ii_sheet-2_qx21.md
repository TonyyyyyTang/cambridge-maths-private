# Blind rework: IB/analysis-ii/sheet-2/qx21

Original page checked: transcription agrees ("at least on of" is the sheet's typo for "one of").

Notation: $x_0\in X$ arbitrary, $x_n=f^n(x_0)$. Let $J=2$ in (a), $J=3$ in (b); the hypothesis is
$$(H_J)\quad \forall x,y\ \exists t\in\{1,\dots,J\}:\ d(f^t x,f^t y)\le K\,d(x,y).$$

**Fact 0 (iteration).** For $a,b\ge0$ there are $0=t_0<t_1<\cdots$ with $t_{k+1}-t_k\in\{1,\dots,J\}$ and $d(x_{a+t_k},x_{b+t_k})\le K^k d(x_a,x_b)$ (apply $(H_J)$ repeatedly). Hence if $s\ge kJ$, the window $\{s,\dots,s+J-1\}$ contains some $t$ with $d(x_{a+t},x_{b+t})\le K^k d(x_a,x_b)$: take the least $t_i\ge s$; since $t_{i-1}\le s-1$ (or $i=0$, $s=0$), $t_i\le s+J-1$; since $t_i\ge kJ\ge t_k$, $i\ge k$.

## (a) Direct proof ($J=2$)
Let $a_n=d(x_n,x_{n+1})$, $b_n=d(x_n,x_{n+2})$. By Fact 0 with $(a,b)=(0,1)$ and $(0,2)$: for each $\varepsilon>0$ there is $N$ with $\min(a_n,a_{n+1})<\varepsilon$ and $\min(b_n,b_{n+1})<\varepsilon$ for all $n\ge N$.

*$a_n\to0$.* Suppose $a_m\ge2\varepsilon$ with $m\ge N+1$. Then $a_{m-1}<\varepsilon$ and $a_{m+1}<\varepsilon$. So $b_{m-1}\ge a_m-a_{m-1}>\varepsilon$ and $b_m\ge a_m-a_{m+1}>\varepsilon$, contradicting $\min(b_{m-1},b_m)<\varepsilon$. So $a_m<2\varepsilon$ for all $m\ge N+1$.

*Cauchy.* Given $\delta>0$ let $a_n<\delta$ for $n\ge N'$. For $n,m\ge N'$ pick $t\in\{1,2\}$ with $d(x_{n+t},x_{m+t})\le Kd(x_n,x_m)$. Then
$d(x_n,x_m)\le d(x_n,x_{n+t})+d(x_{n+t},x_{m+t})+d(x_{m+t},x_m)\le 4\delta+Kd(x_n,x_m)$, so $d(x_n,x_m)\le4\delta/(1-K)$.

By completeness $x_n\to z$; by continuity $f(z)=\lim f(x_n)=\lim x_{n+1}=z$. $\square$

## (b) Yes. (Proof valid for every $J$; used with $J=3$.)
For $J=3$ the steps $a_n$ need not obviously tend to $0$, so we find a convergent subsequence instead.

**Step 1.** Let $M=\max_{1\le t\le J}d(x_0,x_t)$, $R=M/(1-K)$, $S=\{n\ge0:d(x_0,x_n)\le R\}$. Then $0\in S$, and if $n\in S$, choosing $t$ for the pair $(x_0,x_n)$,
$d(x_0,x_{n+t})\le d(x_0,x_t)+d(x_t,x_{n+t})\le M+KR=R$, so $n+t\in S$. Hence $S$ meets every block of $J$ consecutive non-negative integers.

**Step 2.** *For each $\delta>0$ there is $T(\delta)\ge J$ such that for all $n,m\ge T(\delta)$ there are $i,j\in I:=\{-(J-1),\dots,J-1\}$ with $d(x_{n+i},x_{m+j})\le\delta$.*
Choose $k$ with $2RK^k\le\delta$, $s=kJ$, $T=s+J$. Pick $a\in S\cap[n-s-J+1,n-s]$ and $b\in S\cap[m-s-J+1,m-s]$. Then $d(x_a,x_b)\le2R$, so by Fact 0 some $t\in[s,s+J-1]$ has $d(x_{a+t},x_{b+t})\le\delta$; and $a+t-n,\ b+t-m\in I$.

**Step 3 (Ramsey).** Take $n_1<n_2<\cdots$ with $n_k\ge T(2^{-k})$. For $k<l$, both $n_k,n_l\ge T(2^{-k})$, so colour $\{k,l\}$ by some $(i,j)\in I^2$ with $d(x_{n_k+i},x_{n_l+j})\le2^{-k}$. There are finitely many colours, so by the infinite Ramsey theorem some infinite $A\subset\mathbb N$ has all pairs of one colour $(i,j)$. Let $y_k=x_{n_k+i}$, $k\in A$. For $k<l$ in $A$ take $r\in A$, $r>l$:
$$d(y_k,y_l)\le d(x_{n_k+i},x_{n_r+j})+d(x_{n_l+i},x_{n_r+j})\le2^{-k}+2^{-l}.$$
So $(y_k)_{k\in A}$ is Cauchy, and $y_k\to z\in X$.

(Ramsey, for completeness: choose inductively $k_1<k_2<\dots$ and infinite sets $A_1\supset A_2\supset\cdots$, with $k_{q+1}\in A_q$, so that $\{k_q,l\}$ has the same colour $c_q$ for all $l\in A_q$, $l>k_q$; some colour is $c_q$ for infinitely many $q$; keep those $k_q$.)

**Step 4.** By Fact 0 with $(a,b)=(0,1)$, for each $k\in A$ there is $u_k\in\{0,\dots,J-1\}$ with $d(x_{n_k+i+u_k},x_{n_k+i+u_k+1})\le\eta_k$, $\eta_k\to0$. Some $u$ equals $u_k$ for infinitely many $k$. Along these $k$, $d(f^u(y_k),f^{u+1}(y_k))\to0$, while $f^u,f^{u+1}$ are continuous and $y_k\to z$. So $d(f^u z,f^{u+1}z)=0$, i.e. $w=f^u(z)$ satisfies $f(w)=w$. $\square$

(The fixed point is unique in both parts: for fixed $w,w'$, $(H_J)$ gives $d(w,w')\le Kd(w,w')$.)

## Final results
- (a) $f$ has a (unique) fixed point; every orbit converges to it.
- (b) **Yes**, $f$ must have a (unique) fixed point (true for any fixed number $J$ of iterates).

## Check
`IB_analysis-ii_sheet-2_qx21_check.py`: all self-maps of random finite metric spaces of size 2 to 5 (supporting evidence only), and a linear example with $J=3$.
```
maps satisfying J=1,2,3 hypotheses: {1: 1305, 2: 6642, 3: 10897} ; without fixed point: 0
part (a) isolated large step always contradicts b-window property: ok
f^3= [0.36 0.36 0.36]
dist to fixed point after 400 steps: 3.580791979123119e-15
```
Confidence: high (the proof is complete; checked line by line).
