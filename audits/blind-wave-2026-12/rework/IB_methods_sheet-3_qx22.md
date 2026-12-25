# IB/methods/sheet-3/qx22 — blind solution

Page checked: the statement is as transcribed. Nothing is said about $p$; it must be a real non-zero constant ($\delta(0\cdot x)$ has no meaning).

## Answer: yes
**Same distribution.** Let $\phi$ be a test function on $[-\pi,\pi]$. Put $u=px$. For $p>0$,
$$\int_{-\pi}^{\pi}|p|\,\delta(px)\phi(x)dx=\int_{-p\pi}^{p\pi}\delta(u)\phi(u/p)\,du=\phi(0).$$
For $p<0$, $dx=du/p$ and the limits are reversed; reversing them back gives the factor $|p|/|p|=1$ and the same value $\phi(0)$. The point $u=0$ is interior to the range for every $p\neq0$, and $px=0$ only at $x=0$. So $|p|\delta(px)=\delta(x)$ on $[-\pi,\pi]$.

**Same coefficients.** Fourier coefficients are integrals against $\phi=e^{-inx}$, so for both
$$c_n=\frac1{2\pi}\int_{-\pi}^{\pi}|p|\delta(px)e^{-inx}dx=\frac1{2\pi}\quad\text{for all }n,\qquad
\delta(x)=|p|\delta(px)\sim\frac1{2\pi}\sum_{n\in\mathbb Z}e^{inx}=\frac1{2\pi}+\frac1\pi\sum_{n\ge1}\cos nx.$$
(The series converges in the sense of distributions, not pointwise.)

## The apparent paradox
Putting $px$ for $x$ in the series and multiplying by $|p|$ gives $\frac{|p|}{2\pi}\sum_ne^{inpx}$, which looks different. There is no contradiction. The series $\frac1{2\pi}\sum e^{inx}$ equals $\delta(x)$ only for $x\in[-\pi,\pi]$; on all of $\mathbb R$ it is the periodic comb $\delta_{2\pi}(x)=\sum_k\delta(x-2\pi k)$. So
$$\frac{|p|}{2\pi}\sum_ne^{inpx}=|p|\,\delta_{2\pi}(px)=\sum_{k\in\mathbb Z}\delta\left(x-\frac{2\pi k}p\right).$$
- If $|p|<2$ only $k=0$ gives a spike in $[-\pi,\pi]$, and the sum is again $\delta(x)$ there. (For non-integer $p$ it is not a Fourier series on $[-\pi,\pi]$ at all, as its terms are not $2\pi$-periodic.)
- If $|p|\ge2$ there are further spikes in $[-\pi,\pi]$. For integer $|p|\ge2$ the sum is a genuine Fourier series, with $c_n=|p|/2\pi$ when $p\mid n$ and $0$ otherwise: that of the *comb* $|p|\delta_{2\pi}(px)$, not of $|p|\delta(px)$.

So the series agree if $\delta$ is the ordinary delta function, as in the question. They would differ (for integer $|p|\geq2$) only if $\delta$ were taken to be the $2\pi$-periodic comb *before* rescaling its argument.

## Final results
- Yes, for every real $p\ne0$: $|p|\delta(px)=\delta(x)$, all $c_n=1/2\pi$, series $\frac1{2\pi}\sum e^{inx}$.
- Replacing $x$ by $px$ in the series gives instead a comb with spikes at $2\pi k/p$.

## Check output (`IB_methods_sheet-3_qx22_check.py`)
```
1/2pi = 0.15915494309189535
single delta p= 0.3 [0.15915 0.15915 0.15914 0.15912 0.1591 ]
single delta p= -1 [0.15915 0.15915 0.15915 0.15915 0.15915]
single delta p= 2 [0.15915 0.15915 0.15915 0.15915 0.15915]
single delta p= 3 [0.15915 0.15915 0.15915 0.15915 0.15915]
single delta p= -2.5 [0.15915 0.15915 0.15915 0.15915 0.15915]
comb p=3: [0.47746 0.      0.      0.47746 0.      0.      0.47746] (3/2pi = 0.47746 )
exit 0
```

## Confidence
High.
