# IB/methods/sheet-2/qx21 — blind solution

Assume $\phi$ is $C^1$ and $f$ continuous. Property used: $\int_\alpha^\beta g(u)\delta(u)du=g(0)$ if $\alpha<0<\beta$ and $g$ is continuous at $0$, and $\delta(u)=0$ away from $u=0$.

**Increasing.** $\phi'\ge0$ and $\phi'(c)\ne0$, so $\phi'(c)>0$. By continuity $\phi'>0$ on some $[c-\epsilon,c+\epsilon]\subset(a,b)$; outside it, monotonicity gives $\phi\le\phi(c-\epsilon)<0$ or $\phi\ge\phi(c+\epsilon)>0$, so $\delta[\phi(x)]=0$ there. On the small interval $\phi$ has a $C^1$ inverse; put $u=\phi(x)$, $dx=du/\phi'(x(u))$, $x(0)=c$:
$$\int_a^bf\,\delta[\phi]\,dx=\int_{\phi(c-\epsilon)}^{\phi(c+\epsilon)}\frac{f(x(u))}{\phi'(x(u))}\delta(u)\,du=\frac{f(c)}{\phi'(c)}=\frac{f(c)}{|\phi'(c)|}.$$

**Decreasing.** Now $\phi'(c)<0$ and $\phi(c-\epsilon)>0>\phi(c+\epsilon)$. The same substitution gives limits in reversed order:
$$\int_{\phi(c-\epsilon)}^{\phi(c+\epsilon)}\frac{f(x(u))}{\phi'(x(u))}\delta(u)du=-\int_{\phi(c+\epsilon)}^{\phi(c-\epsilon)}\frac{f(x(u))}{\phi'(x(u))}\delta(u)du=-\frac{f(c)}{\phi'(c)}=\frac{f(c)}{|\phi'(c)|}.$$

**General $\phi$, simple zeros.** Simple zeros are isolated, so a bounded interval $[a,b]$ contains finitely many, $x_1,\dots,x_N$; suppose none is an endpoint. Around each, $\phi'\neq0$ and has constant sign, so $\phi$ is monotone on a small interval $I_i$, the $I_i$ being disjoint. Off $\bigcup I_i$, $|\phi|$ is bounded below by a positive constant, so $\delta[\phi]=0$. Adding the contributions,
$$\int_a^bf(x)\delta[\phi(x)]dx=\sum_{i:\,a<x_i<b}\frac{f(x_i)}{|\phi'(x_i)|},\qquad\text{i.e.}\quad \delta[\phi(x)]=\sum_i\frac{\delta(x-x_i)}{|\phi'(x_i)|}.$$

**Scaling.** $\phi(t)=at$, $a\neq0$: only zero $t=0$, $\phi'=a$. So $\int f(t)\delta(at)dt=f(0)/|a|=\int f(t)\frac{\delta(t)}{|a|}dt$ for every test function $f$, i.e. $\delta(at)=\delta(t)/|a|$.

**Last integral** ($a$ real, $a\ne0$). $\phi=x^2-a^2$ has simple zeros $x=\pm a$ with $|\phi'(\pm a)|=2|a|$, and $|\phi|\to\infty$ as $|x|\to\infty$, so nothing comes from infinity:
$$\int_{-\infty}^\infty|x|\,\delta(x^2-a^2)dx=\frac{|a|}{2|a|}+\frac{|-a|}{2|a|}=1.\qquad\square$$
Direct check: by evenness it is $2\int_0^\infty x\,\delta(x^2-a^2)dx=\int_{-a^2}^\infty\delta(u)du=1$ since $-a^2<0$.

## Final results
- $\int_a^bf\,\delta[\phi]dx=f(c)/|\phi'(c)|$ for either monotonicity.
- $\delta[\phi(x)]=\sum_i\delta(x-x_i)/|\phi'(x_i)|$ over the simple zeros.
- $\delta(at)=\delta(t)/|a|$; $\int|x|\delta(x^2-a^2)dx=1$.

## Statement remark
The last integral needs $a\ne0$ (not repeated there in the question). For $a=0$ the zero is double and the value becomes $\int_0^\infty\delta(u)du$, which is ambiguous ($1/2$ for an even regularisation).

Confidence: high.

## Check output (`IB_methods_sheet-2_qx21_check.py`)
```
increasing x^3+x-0.625: numeric 0.6443329 exact 0.6443329
decreasing 0.625-x-x^3: numeric 0.6443329 exact 0.6443329
general sin x on [-4,7]: numeric 59.2176267 exact 59.2176264
general x(x-1)(x+2): numeric 1.6107430 exact 1.6107430
delta(at), a=3: numeric 0.3333333 exact 0.3333333
delta(at), a=-0.4: numeric 2.5000001 exact 2.5000000
|x| delta(x^2-a^2), a=0.5: numeric 1.0000000 exact 1.0000000
|x| delta(x^2-a^2), a=-1.7: numeric 1.0000000 exact 1.0000000
a=0, even regularisation: 0.5 (not 1, so a!=0 is needed)
```
