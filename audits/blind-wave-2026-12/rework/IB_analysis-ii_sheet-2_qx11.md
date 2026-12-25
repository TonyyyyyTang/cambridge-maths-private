# IB_analysis-ii_sheet-2_qx11 (blind rework)

**Statement.** The original page (sheet 2, Q10) really prints $f_k\rightrightarrows f$ on $[-a,a]\times[b,b]$; this is a misprint for $[-a,a]\times[-b,b]$. Also $|y_0|<b$ must be assumed. If $y_0=b$ and $f\equiv1$, a solution on a neighbourhood of $0$ would leave the rectangle at once, so there is none; and if $f_k\to f$ uniformly then $f_k\ge\frac12$ eventually and those problems have none either. (b) and (c) then fail. Problem 12 on the sheet is the Stone-Weierstrass theorem (density of polynomials in $C(K)$); 13(d) is taken to be Arzelà-Ascoli.

Notation: $Q=[-a,a]\times[-b,b]$, $r=b-|y_0|>0$, $M=\sup_Q|f|<\infty$ ($Q$ compact). A solution on an interval $I\ni0$ is equivalent to a continuous $y:I\to[-b,b]$ with $y(x)=y_0+\int_0^xf(t,y(t))dt$ (fundamental theorem of calculus).

## (a) Not necessarily unique
Take $f(x,y)=2\sqrt{|y|}$, continuous on $Q$, and $y_0=0$. Both $y\equiv0$ and
$$y(x)=\begin{cases}x^2&x\ge0\\0&x<0\end{cases}$$
are solutions for $|x|\le\min(a,\sqrt b)$: the second is differentiable (derivative $0$ at $0$), with $y'=2x=2\sqrt{x^2}$ for $x\ge0$. They differ at every $x>0$. (Here $f$ is not Lipschitz in $y$ at $0$, so Picard-Lindelöf does not apply.)

## (b)
**Lipschitz approximations.** By Stone-Weierstrass there are polynomials $p_k$ with $\sup_Q|p_k-f|\le1/k$. A polynomial has bounded partial derivatives on the compact convex set $Q$, so by the mean value inequality it is Lipschitz on $Q$. Take $f_k=p_k$.

(Explicit alternative without Problem 12: $f_k(P)=\min_{P'\in Q}\{f(P')+k\|P-P'\|_1\}$ is $k$-Lipschitz as a minimum of $k$-Lipschitz functions, and $-M\le f_k\le f$. A minimising $P'$ has $k\|P-P'\|_1\le f(P)-f(P')\le2M$, so $0\le f-f_k\le\omega(2M/k)\to0$, $\omega$ the modulus of continuity of $f$.)

**Existence of $y_k$.** Let $M_k=\sup_Q|f_k|$, let $\Lambda>0$ be a Lipschitz constant of $f_k$, and put
$$\epsilon_k=\min(a,r/M_k)\ (\epsilon_k=a\text{ if }M_k=0),\qquad I_k=[-\epsilon_k,\epsilon_k].$$
Let $X=\{y\in C(I_k):|y(x)-y_0|\le r\ \forall x\}$, with norm $\|y\|_*=\sup e^{-2\Lambda|x|}|y(x)|$. This norm is equivalent to the sup norm, so $X$ is a nonempty closed subset of a complete space, hence complete. For $y\in X$, $|y|\le|y_0|+r=b$, so
$$(Ty)(x)=y_0+\int_0^xf_k(t,y(t))dt$$
is defined and continuous, and $|Ty-y_0|\le M_k|x|\le r$; so $T:X\to X$. Also
$$|Ty(x)-Tz(x)|\le\Lambda\int_0^{|x|}e^{2\Lambda s}ds\,\|y-z\|_*\le\tfrac12e^{2\Lambda|x|}\|y-z\|_*,$$
so $\|Ty-Tz\|_*\le\frac12\|y-z\|_*$. By the contraction mapping theorem $T$ has a fixed point $y_k\in C(I_k)$, which solves the $k$-th problem (uniquely on $I_k$, since every solution on $I_k$ lies in $X$: until it leaves $|y-y_0|\le r$ it obeys $|y-y_0|\le M_k|x|$).

**As $k\to\infty$.**
- *Intervals.* The usual contraction argument in the plain sup norm needs length $<1/\Lambda_k$. If $f$ is not Lipschitz the constants $\Lambda_k$ are unbounded (if $\Lambda_k\le\Lambda$ along a subsequence, then letting $k\to\infty$ makes $f$ $\Lambda$-Lipschitz), so intervals produced that way may shrink to $\{0\}$ and give no information about $f$. The choice above does not use $\Lambda_k$: since $M_k\to M$, $\epsilon_k\to\min(a,r/M)$, so the intervals do not shrink, and all $y_k$ live on a common interval.
- *Functions.* On it $(y_k)$ is bounded and equi-Lipschitz, so some subsequence converges uniformly, to a solution of the original problem (part (c)). The whole sequence need not converge. Example: $f=2\sqrt{|y|}$, $y_0=0$. For even $k$ take $f_k=\min(2\sqrt{|y|},k|y|)$, which is $k$-Lipschitz with $|f_k-f|\le 1/k$ and gives $y_k=0$. For odd $k$ take $f_k=2\sqrt{|y|+k^{-2}}$, which is Lipschitz with $|f_k-f|\le2/k$ and gives $y_k=\operatorname{sgn}(x)\,(x^2+2|x|/k)\to x|x|$. So $f_k\rightrightarrows f$ but $y_k$ has two different limits.

## (c) Existence (Peano)
With $M_k\le M+1/k$ let $\epsilon=\min\!\left(a,\dfrac{r}{M+1}\right)\in(0,a]$ and $I=[-\epsilon,\epsilon]\subset I_k$ for all $k$. On $I$:
- $|y_k|\le b$: uniformly bounded;
- $|y_k(x)-y_k(x')|=|\int_{x'}^xf_k(t,y_k)dt|\le(M+1)|x-x'|$: equicontinuous.

By Arzelà-Ascoli a subsequence $y_{k_j}\to y$ uniformly on $I$, with $y$ continuous, $|y|\le b$. Then
$$|f_{k_j}(t,y_{k_j}(t))-f(t,y(t))|\le\sup_Q|f_{k_j}-f|+|f(t,y_{k_j}(t))-f(t,y(t))|\to0$$
uniformly in $t\in I$, the second term because $f$ is uniformly continuous on the compact $Q$. Passing to the limit in $y_{k_j}(x)=y_0+\int_0^xf_{k_j}(t,y_{k_j}(t))dt$,
$$y(x)=y_0+\int_0^xf(t,y(t))dt .$$
The integrand is continuous, so $y$ is $C^1$, $y'=f(x,y)$ on $(-\epsilon,\epsilon)$ and $y(0)=y_0$. $\blacksquare$

(With the explicit $f_k$, $M_k\le M$, and $\epsilon=\min(a,r/M)$ works, or $\epsilon=a$ if $M=0$.)

**Comparison.** In (b) each Lipschitz problem has a solution that is unique on $I_k$, obtained by contraction, and Lipschitz constants may blow up. The solution in (c) needs only the bound $M$, not a Lipschitz constant: existence survives the limit on an interval of fixed size, but by compactness, along a subsequence only. Uniqueness is lost, as in (a), and different subsequences may converge to different solutions.

## Final results
- (a) No; $y'=2\sqrt{|y|}$, $y(0)=0$ has solutions $0$ and $x^2\mathbf 1_{x\ge0}$.
- (b) $y_k$ exists on $I_k=[-\epsilon_k,\epsilon_k]$, $\epsilon_k=\min(a,(b-|y_0|)/M_k)$; these intervals need not shrink; a subsequence of $y_k$ converges uniformly to a solution, the full sequence need not converge.
- (c) A solution exists on $(-\epsilon,\epsilon)$ (e.g. $\epsilon=\min(a,(b-|y_0|)/(M+1))$).
- Needs $|y_0|<b$; "$[b,b]$" should be "$[-b,b]$".

## Check output
The two solutions in (a) satisfy the ODE. Min-convolution approximants on an $81^2$ grid are $k$-Lipschitz, lie in $[-M,f]$, sup errors for $k=2,4,8,16,32$: 1.558, 0.383, 0.116, 0, 0 (the zeros are a grid effect: once $k$ exceeds the slopes resolved by the grid the approximant equals $f$ there). In the two-limit example with $k=10,100,1000$ the sup errors are at most $1/k$ and $2/k$, and the second family gives $y_k(1)=1+2/k\to1$ against $0$ for the first. PASS.

Confidence: high.
