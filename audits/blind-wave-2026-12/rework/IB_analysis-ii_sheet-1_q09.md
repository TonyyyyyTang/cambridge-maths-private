# Blind rework: IB/analysis-ii/sheet-1/q09

Original page checked. The sheet does print $\sum_{n=1}^\infty a_nx^n$ in (a), then $\sum_{n=0}^\infty$; the lower limit is immaterial for convergence (probable slip). "Exist" for $f'(1)$ is read as: the finite left-hand derivative exists.

## (a)
$\sum a_n$ converges, so $a_n\to0$ and $|a_n|\le C$ for some $C$. For $|x|<1$, $|a_nx^n|\le C|x|^n$, so $\sum a_nx^n$ converges absolutely.

*Differentiability.* Fix $|x|<1$ and $\rho$ with $|x|<\rho<1$. The series $g(x)=\sum_{n\ge1}na_nx^{n-1}$ and $\sum n(n-1)C\rho^{n-2}$ converge (ratio test). For $0<|h|\le\rho-|x|$ and $n\ge 2$, the binomial expansion gives
$$\left|\frac{(x+h)^n-x^n}{h}-nx^{n-1}\right|=\Big|\sum_{k=2}^n\binom nk h^{k-1}x^{n-k}\Big|\le|h|\frac{n(n-1)}2\sum_{k=2}^n\binom{n-2}{k-2}|h|^{k-2}|x|^{n-k}\le|h|\frac{n(n-1)}2\rho^{n-2},$$
using $\binom nk=\frac{n(n-1)}{k(k-1)}\binom{n-2}{k-2}\le\frac{n(n-1)}2\binom{n-2}{k-2}$ (for $n=0,1$ the left side is $0$). Multiply by $a_n$ and sum:
$\left|\frac{f(x+h)-f(x)}h-g(x)\right|\le\frac{C|h|}2\sum n(n-1)\rho^{n-2}\to0$. So $f'(x)=\sum_{n\ge1}na_nx^{n-1}$.

## (b)
**Identity.** Put $s_{-1}=0$, $s=\sum a_n$. $(s_n)$ is bounded, so $\sum s_nx^n$ converges for $|x|<1$ and
$(1-x)\sum_{n\ge0}s_nx^n=\sum_{n\ge0}(s_n-s_{n-1})x^n=\sum a_nx^n=f(x)$.

**Continuity at 1.** Since $(1-x)\sum x^n=1$, $f(x)-s=(1-x)\sum_{n\ge0}(s_n-s)x^n$. Given $\varepsilon>0$ choose $N$ with $|s_n-s|<\varepsilon$ for $n\ge N$. For $0\le x<1$,
$$|f(x)-s|\le(1-x)\sum_{n<N}|s_n-s|+\varepsilon(1-x)\sum_{n\ge N}x^n\le(1-x)\sum_{n<N}|s_n-s|+\varepsilon,$$
which is $<2\varepsilon$ for $x$ close to 1. So $f(x)\to s$ as $x\uparrow1$. By (a) $f$ is continuous on $(-1,1)$, so setting $f(1)=s$ gives a continuous function on $(-1,1]$.

**Uniform convergence on $[r,1]$.** Given $\varepsilon>0$ choose $N\ge1$ with $|A_{m,k}|\le\varepsilon$ for $k\ge m\ge N$, where $A_{m,k}=\sum_{j=m}^ka_j$. For $x\in[0,1]$ and $n\ge m\ge N$, summation by parts gives
$$\Big|\sum_{k=m}^na_kx^k\Big|=\Big|A_{m,n}x^n+\sum_{k=m}^{n-1}A_{m,k}(x^k-x^{k+1})\Big|\le\varepsilon x^n+\varepsilon(x^m-x^n)=\varepsilon x^m\le\varepsilon,$$
since $x^k-x^{k+1}\ge0$. So the series is uniformly Cauchy, hence uniformly convergent, on $[0,1]$. If $r<0$, on $[r,0]$ we have $|a_kx^k|\le C|r|^k$ with $|r|<1$, so the convergence there is uniform by the M-test. A series uniformly convergent on $[r,0]$ and on $[0,1]$ is so on the union.

**$f'(1)$ need not exist.** Take $a_0=0$, $a_n=1/n^2$ $(n\ge1)$. For $0<x<1$ and every $N$, all terms being non-negative,
$$\frac{f(1)-f(x)}{1-x}=\sum_{n\ge1}\frac{1+x+\cdots+x^{n-1}}{n^2}\ge\sum_{n=1}^N\frac{1+\cdots+x^{n-1}}{n^2}\xrightarrow[x\uparrow1]{}\sum_{n=1}^N\frac1n.$$
So the $\liminf$ of the quotient is at least $\sum_{n\le N}1/n$ for every $N$, i.e. the quotient tends to $+\infty$, and there is no (finite) one-sided derivative at 1.

## Final results
- (a) convergent (absolutely) on $(-1,1)$, $f'(x)=\sum na_nx^{n-1}$.
- (b) $\lim_{x\uparrow1}f(x)=\sum a_n$; uniform convergence on $[r,1]$; **No**, $f'(1)$ need not exist, e.g. $a_n=1/n^2$ (quotient $\to+\infty$).

## Check
```
hint identity ok; f(1-)= 0.69314718006 log2= 0.69314718056
max partial tail on [0,1] 0.0196078431372549 <= sup|A_k| 0.0196078431372549
1 3.452193438 1.1496083
2 5.630861877 1.0256917
3 7.911461572 1.0037063
4 10.21082592 1.0004855
5 12.51298553 1.0000601
6 14.81551772 1.0000072
7 17.11809648 1.0000008
8 19.42068084 1.0000001
```
(Last table: $a_n=1/n^2$, difference quotient at $h=10^{-e}$, and quotient minus $\log(1/h)$, which tends to 1.)

Confidence: high.
