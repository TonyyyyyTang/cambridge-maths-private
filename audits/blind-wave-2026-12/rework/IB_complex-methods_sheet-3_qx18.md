# IB/complex-methods/sheet-3/qx18: blind rework

Statement compared with the original page 2 (question 6): agrees. Convention: $\widehat f(k)=\int_{\mathbb R}f(x)e^{-ikx}dx$.

## Unstated assumption
The hypotheses as printed do not by themselves give pointwise equality with the Fourier series. Let $G$ be a continuous $2\pi$-periodic function whose Fourier series diverges at $0$ (such functions exist), and $\varphi(x)=\max(0,1-|x|/2\pi)$, for which $\sum_k\varphi(x+2\pi k)=1$. Then $f=G\varphi$ is continuous and integrable with compact support, the sum defining $g$ is locally finite, $g=G$, and $\frac1{2\pi}\widehat f(n)$ are the Fourier coefficients of $G$, so $\sum\widehat f(n)$ diverges. The question therefore tacitly assumes $g$ is regular enough to equal its Fourier series. Either of these suffices:
- (A) $f$ is continuous and $\sum|\widehat f(n)|<\infty$;
- (B) $g$ is continuous and piecewise $C^1$ (Dirichlet conditions).

## Proof
**Periodicity.** If the series converges at $x$ then, re-indexing $k\to k+1$ in a convergent two-sided series,
$$g(x+2\pi)=\sum_kf(x+2\pi(k+1))=\sum_kf(x+2\pi k)=g(x).$$
So convergence on $[0,2\pi]$ gives convergence on all of $\mathbb R$, and $g$ is $2\pi$-periodic. (If $f$ is continuous, so is $g$, by uniform convergence.)

**Fourier coefficients.** With $g(x)=\sum_nc_ne^{inx}$, uniform convergence on $[0,2\pi]$ (preserved on multiplying by $e^{-inx}$, of modulus 1) permits termwise integration:
$$c_n=\frac1{2\pi}\int_0^{2\pi}g(x)e^{-inx}dx=\frac1{2\pi}\sum_k\int_0^{2\pi}f(x+2\pi k)e^{-inx}dx=\frac1{2\pi}\sum_k\int_{2\pi k}^{2\pi(k+1)}f(u)e^{-inu}du,$$
using $u=x+2\pi k$ and $e^{2\pi ikn}=1$. Since $\int|f|<\infty$ the intervals add up to the absolutely convergent integral over $\mathbb R$, so $c_n=\frac1{2\pi}\widehat f(n)$.

**Equality.** Under (B) this is the standard convergence theorem for Fourier series. Under (A), $h(x)=\frac1{2\pi}\sum\widehat f(n)e^{inx}$ converges uniformly (Weierstrass), so $h$ is continuous with the same Fourier coefficients as the continuous function $g$; by uniqueness (Parseval applied to $g-h$) $g=h$ everywhere. Hence
$$g(x)=\frac1{2\pi}\sum_{n=-\infty}^\infty\widehat f(n)e^{inx}.$$
Putting $x=0$: $\ \sum_nf(2\pi n)=\frac1{2\pi}\sum_n\widehat f(n)$. $\square$

## The sum
$f(x)=e^{-|x|}$ is continuous with $\int|f|=2$. For $x\in[0,2\pi]$, $|k|\ge1$, $|x+2\pi k|\ge2\pi(|k|-1)$, so $|f(x+2\pi k)|\le e^{-2\pi(|k|-1)}$, and the series converges uniformly by the M-test. Also
$$\widehat f(n)=\int_0^\infty e^{-(1+in)x}dx+\int_0^\infty e^{-(1-in)x}dx=\frac1{1+in}+\frac1{1-in}=\frac2{1+n^2},$$
which is absolutely summable, so (A) holds. Therefore
$$\frac1{2\pi}\sum_n\frac2{1+n^2}=\sum_ne^{-2\pi|n|}=1+\frac{2e^{-2\pi}}{1-e^{-2\pi}}=\frac{1+e^{-2\pi}}{1-e^{-2\pi}}=\coth\pi,$$
$$\boxed{\sum_{n=-\infty}^\infty\frac1{n^2+1}=\pi\coth\pi\approx3.15335.}$$

## Final results
- $g$ is $2\pi$-periodic, $c_n=\widehat f(n)/2\pi$, and Poisson summation follows at $x=0$, given that $g$ equals its Fourier series.
- $\sum_{n\in\mathbb Z}1/(n^2+1)=\pi\coth\pi$.

## Check output (`IB_complex-methods_sheet-3_qx18_check.py`, passed)
```
fhat(n)=2/(1+n^2) ok
direct sum 3.15334809493716 pi coth pi 3.15334809493716
0.4 0.674365281768186 0.674365285633093 0.674365281768186
2.0 0.149412942456156 0.149412942683076 0.149412942456156
5.5 0.46189750899884 0.461897507709662 0.46189750899884
OK
```

## Confidence
High. The proof needs the regularity assumption stated above.
