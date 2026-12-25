# IB/analysis-ii/sheet-2/qx47 (blind solution)

Scalars $\mathbb F=\mathbb R$ or $\mathbb C$. Write $x=(v_n)$, $y=(w_n)$ for elements of $C_V$.

## (a)
By the reverse triangle inequality $\big|\|v_n\|-\|v_m\|\big|\le\|v_n-v_m\|$, so $(\|v_n\|)$ is Cauchy in $\mathbb R$, hence convergent.

## (b)
Put $N(x)=\lim\|v_n\|\ge0$. Taking limits in $\|\lambda v_n\|=|\lambda|\|v_n\|$ and $\|v_n+w_n\|\le\|v_n\|+\|w_n\|$,
$$N(\lambda x)=|\lambda|N(x),\qquad N(x+y)\le N(x)+N(y).$$
So $N$ is a seminorm on $C_V$ (not a norm if $V\neq0$: $(v,0,0,\dots)$ has $N=0$). Now $0\in C_0$, and if $x,y\in C_0$ then $0\le N(\lambda x+\mu y)\le|\lambda|N(x)+|\mu|N(y)=0$. So $C_0$ is a linear subspace; it consists of the sequences tending to $0$.

## (c)
**Norm on $\overline V$.** Set $\|x+C_0\|=N(x)$. Well defined: if $x-x'\in C_0$ then $|N(x)-N(x')|\le N(x-x')=0$. Homogeneity and the triangle inequality come from (b), and $\|x+C_0\|=0$ iff $x\in C_0$ iff $x+C_0=0$. So it is a norm.

**$V$ is a subspace.** Let $\iota(v)=(v,v,v,\dots)+C_0$. This is linear with $\|\iota(v)\|=\|v\|$, so it is an isometric (hence injective) embedding; identify $V$ with $\iota(V)$.

**Density.** Let $\xi=(v_n)+C_0$ and $\varepsilon>0$. Choose $M$ with $\|v_n-v_m\|\leq\varepsilon$ for $n,m\ge M$. For $m\geq M$,
$$\|\xi-\iota(v_m)\|=\lim_{n\to\infty}\|v_n-v_m\|\le\varepsilon.$$
So $\iota(v_m)\to\xi$; in particular $\iota(V)$ is dense. (*)

**Completeness.** Let $(\xi_k)_{k\ge1}$ be Cauchy in $\overline V$. By density pick $v_k\in V$ with $\|\xi_k-\iota(v_k)\|<1/k$. Then
$$\|v_k-v_l\|=\|\iota(v_k)-\iota(v_l)\|\le\tfrac1k+\|\xi_k-\xi_l\|+\tfrac1l\to0\quad(k,l\to\infty),$$
so $(v_k)\in C_V$. Let $\xi=(v_k)+C_0$. By (*), $\iota(v_k)\to\xi$, so $\|\xi_k-\xi\|\le\frac1k+\|\iota(v_k)-\xi\|\to0$. Hence $\overline V$ is complete.

**Uniqueness.** Let $W$ be a complete normed space with a linear isometric embedding $j:V\to W$ with dense image. For $(v_n)\in C_V$, $(j(v_n))$ is Cauchy in $W$, so converges. Define $\Phi:C_V\to W$, $\Phi((v_n))=\lim j(v_n)$.
- $\Phi$ is linear, by continuity of the operations in $W$.
- $\|\Phi((v_n))\|=\lim\|j(v_n)\|=\lim\|v_n\|=N((v_n))$. So $\ker\Phi=C_0$.
- $\Phi$ is onto: given $w\in W$, density gives $v_n\in V$ with $j(v_n)\to w$; $(j(v_n))$ is Cauchy, so $(v_n)$ is Cauchy as $j$ is isometric, and $\Phi((v_n))=w$.

So $\Phi$ induces a linear bijection $\bar\Phi:\overline V\to W$ with $\|\bar\Phi(\xi)\|=\|\xi\|$: an isometric isomorphism, and $\bar\Phi\circ\iota=j$, i.e. it is the identity on $V$. (It is the unique continuous map with this property, as $\iota(V)$ is dense.) Hence $W\simeq\overline V$. $\square$

## Final results
- (a) limit exists; (b) $C_0$ is the null space of a seminorm, a subspace; (c) $\overline V$ is a complete normed space, $v\mapsto[(v,v,\dots)]$ is an isometric dense embedding, and any other completion is isometrically isomorphic to $\overline V$ by a map fixing $V$.

## Notes
The question calls $\|(\mathbf v_n)\|$ a "norm" on $C_V$ only by notation; it is a seminorm. "Containing $V$" for $W$ is read as: the norm of $W$ restricts to that of $V$ (needed for an isometric isomorphism).

Check: nothing to compute (pure proof). Confidence: high.
