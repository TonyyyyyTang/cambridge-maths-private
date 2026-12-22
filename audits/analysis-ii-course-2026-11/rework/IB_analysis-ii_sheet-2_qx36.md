Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/analysis-ii/sheet-2/qx36

Transcription against question 12 on page 2 of sheet-2.pdf: ok.

"The first part of the previous question" (question 11 on the same page) is: if $M$ is a non-empty complete metric space and some $k$-fold composite of $T:M\to M$ is a contraction, then $T$ has a unique fixed point. It is proved below for completeness.

## Solution

$B:=B_R(y_0)$ is the **closed** ball $\{x:\|x-y_0\|\le R\}$ (see the remark at the end).

**Previous question.** Let $S=T^k$ be a contraction of $M$. By the contraction mapping theorem $S$ has a unique fixed point $z$. $S(Tz)=T^{k+1}z=T(Sz)=Tz$, so $Tz$ is a fixed point of $S$, and $Tz=z$. If $Tw=w$ then $Sw=w$, so $w=z$.

**The space.** Let $M=C([a,b],B)$, the continuous $f:[a,b]\to\mathbb R^n$ with values in $B$, with the uniform metric $D(f,g)=\sup_t\|f(t)-g(t)\|$. $M\ne\emptyset$ (constant function $y_0$). $C([a,b],\mathbb R^n)$ is complete in $D$, and $M$ is closed in it: a uniform limit is a pointwise limit and $B$ is closed. So $M$ is complete.

**Integral form.** For $f\in M$ the function $s\mapsto\varphi(s,f(s))$ is continuous, so define
$$(Tf)(t)=y_0+\int_{t_0}^t\varphi(s,f(s))\,ds,\qquad t\in[a,b].$$
*$f:[a,b]\to B$ solves the initial value problem iff $f\in M$ and $Tf=f$.* If $f$ is a solution, it is differentiable, hence continuous, so $f\in M$; $f'(t)=\varphi(t,f(t))$ is continuous, and the fundamental theorem of calculus (componentwise) gives $f(t)-y_0=\int_{t_0}^tf'$, i.e. $f=Tf$. Conversely, if $f=Tf$ then $f(t_0)=y_0$ and, by the fundamental theorem, $f'(t)=\varphi(t,f(t))$ on $[a,b]$ (one-sided at $a$, $b$). A solution must take values in $B$ for $\varphi(t,f(t))$ to make sense, so nothing is lost by working in $M$.

**$T$ maps $M$ to $M$.** $Tf$ is continuous (even $C^1$). Using $\|\int u\|\le|\int\|u\||$,
$$\|(Tf)(t)-y_0\|\le|t-t_0|\cdot\frac R{b-a}\le R .$$

**A power of $T$ is a contraction.** Claim: for $f,g\in M$, $k\ge0$, $t\in[a,b]$,
$$\|(T^kf)(t)-(T^kg)(t)\|\le\frac{K^k|t-t_0|^k}{k!}D(f,g).$$
$k=0$ is the definition of $D$. If true for $k$, then
$$\|(T^{k+1}f)(t)-(T^{k+1}g)(t)\|\le\left|\int_{t_0}^tK\|(T^kf)(s)-(T^kg)(s)\|ds\right|\le\frac{K^{k+1}}{k!}D(f,g)\left|\int_{t_0}^t|s-t_0|^kds\right|=\frac{K^{k+1}|t-t_0|^{k+1}}{(k+1)!}D(f,g),$$
for $t\ge t_0$ and $t<t_0$ alike. So
$$D(T^kf,T^kg)\le\frac{(K(b-a))^k}{k!}D(f,g).$$
The coefficient tends to $0$ as $k\to\infty$ (terms of the convergent series for $e^{K(b-a)}$), so it is $<1$ for some $k\ge1$, and that $T^k$ is a contraction of $M$.

**Conclusion.** By the previous question $T$ has exactly one fixed point in $M$, so the initial value problem has exactly one solution on the whole of $[a,b]$. $\square$

**Remark (closed ball is needed).** For an open ball the statement is false: $n=1$, $t_0=a$, $\varphi\equiv R/(b-a)$ satisfies every hypothesis, but the only candidate $f(t)=y_0+R(t-a)/(b-a)$ has $f(b)=y_0+R$, outside the open ball. So $B_R(y_0)$ must be the closed ball, as in the course's notation.

## Final answers

- $M=C([a,b],B_R(y_0))$, $Tf(t)=y_0+\int_{t_0}^t\varphi(s,f(s))ds$, $D(T^kf,T^kg)\le\frac{(K(b-a))^k}{k!}D(f,g)$; unique solution on $[a,b]$.

## Check output

```
PASS sheet-2/qx36: |T^kf-T^kg|<=(K|t-t0|)^k/k! D(f,g); first contracting power here k = 10
```

Confidence: high.

Exposure: none.
