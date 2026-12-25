# IB/methods/sheet-1/qx01: independent solution

Convention: $f\sim\frac12a_0+\sum_{n\ge1}(a_n\cos n\theta+b_n\sin n\theta)$, $a_n=\frac1\pi\int_{-\pi}^{\pi}f\cos n\theta\,d\theta$, etc.; complex coefficients $c_n=\frac1{2\pi}\int_{-\pi}^{\pi}fe^{-in\theta}d\theta$.

## (a)
**Sketch.** Even, non-negative; maximum $\pi^4$ at $\theta=2k\pi$; zero at $\theta=(2k+1)\pi$, where it touches the axis. $f'=4\theta(\theta^2-\pi^2)$ vanishes at $0,\pm\pi$, so the periodic extension is $C^1$ (smooth-looking humps, no corners). $f''=12\theta^2-4\pi^2$: inflections at $\theta=\pm\pi/\sqrt3$, and $f''(\pm\pi)=8\pi^2$ from both sides; $f'''=24\theta$ jumps from $24\pi$ to $-24\pi$ at $\pi$.

**Series.** $f$ even, so $b_n=0$.
$$\tfrac12a_0=\frac1\pi\int_0^\pi(\theta^4-2\pi^2\theta^2+\pi^4)d\theta=\pi^4\left(\tfrac15-\tfrac23+1\right)=\frac{8\pi^4}{15}.$$
For $n\ge1$ integrate by parts four times. The boundary terms with $f$, $f'$ vanish at $\pm\pi$ (those with a $\sin n\theta$ factor vanish anyway), so
$$a_n=-\frac1{\pi n^2}\int_{-\pi}^\pi f''\cos n\theta\,d\theta=\frac1{\pi n^3}\int_{-\pi}^{\pi}f'''\sin n\theta\,d\theta=\frac{24}{\pi n^3}\int_{-\pi}^{\pi}\theta\sin n\theta\,d\theta=\frac{24}{\pi n^3}\cdot\frac{2\pi(-1)^{n+1}}{n}.$$
$$\boxed{f(\theta)=\frac{8\pi^4}{15}+48\sum_{n=1}^\infty\frac{(-1)^{n+1}}{n^4}\cos n\theta}$$

**Convergence.** The periodic function is continuous everywhere (including at odd multiples of $\pi$) and piecewise smooth, so by Dirichlet's theorem the series converges to $f(\theta)$ for **all** real $\theta$; convergence is absolute and uniform since $\sum n^{-4}<\infty$. (At $\theta=\pi$: $\frac{8\pi^4}{15}-48\cdot\frac{\pi^4}{90}=0$.)

## (b)
$$c_n=\frac1{2\pi}\left[\frac{e^{(1-in)\theta}}{1-in}\right]_{-\pi}^{\pi}=\frac{(-1)^n\sinh\pi}{\pi(1-in)}=\frac{(-1)^n\sinh\pi}{\pi}\frac{1+in}{1+n^2}.$$
With $a_n=2\operatorname{Re}c_n$, $b_n=-2\operatorname{Im}c_n$,
$$\boxed{e^\theta\sim\frac{\sinh\pi}{\pi}\left[1+2\sum_{n=1}^\infty\frac{(-1)^n}{1+n^2}(\cos n\theta-n\sin n\theta)\right]}$$
with equality for $-\pi<\theta<\pi$. At $\theta=\pi$ the periodic function jumps from $e^{\pi}$ to $e^{-\pi}$, so (Dirichlet) the series converges to the mean $\frac12(e^\pi+e^{-\pi})=\cosh\pi$, not to $f$. There $\cos n\pi=(-1)^n$, $\sin n\pi=0$:
$$\cosh\pi=\frac{\sinh\pi}\pi\left[1+2\sum_{n\ge1}\frac1{1+n^2}\right]\ \Rightarrow\ \sum_{n=1}^\infty\frac1{1+n^2}=\tfrac12(\pi\coth\pi-1).\ \blacksquare$$

## (c)
Take $f(\theta)=\theta e^{i\theta}$ on $[-\pi,\pi)$, extended $2\pi$-periodically (interval not restated in the question, but it is the one used in (a), (b)). For an integer $k\neq0$, $\frac1{2\pi}\int_{-\pi}^\pi\theta e^{-ik\theta}d\theta=\frac{1}{2\pi}\left[\frac{\theta e^{-ik\theta}}{-ik}\right]_{-\pi}^{\pi}+0=\frac{i(-1)^k}{k}$, and for $k=0$ it is $0$. With $k=n-1$,
$$\boxed{\theta e^{i\theta}\sim\sum_{n\ne1}\frac{i(-1)^{n-1}}{n-1}e^{in\theta}}\qquad(c_1=0).$$

Real part (as $\operatorname{Re}(ie^{in\theta})=-\sin n\theta$): $\theta\cos\theta=\sum_{n\neq1}\frac{(-1)^n}{n-1}\sin n\theta$. The $n=0$ term is $0$, $n=-1$ gives $\frac{-1}{-2}\sin(-\theta)=-\frac12\sin\theta$, and pairing $\pm n$ for $n\ge2$ gives $(-1)^n\left[\frac1{n-1}+\frac1{n+1}\right]$:
$$\boxed{\theta\cos\theta=-\tfrac12\sin\theta+\sum_{n=2}^\infty\frac{2n(-1)^n}{n^2-1}\sin n\theta}\quad(-\pi<\theta<\pi).$$

Imaginary part ($\operatorname{Im}(ie^{in\theta})=\cos n\theta$): $\theta\sin\theta=\sum_{n\ne1}\frac{(-1)^{n-1}}{n-1}\cos n\theta$. $n=0$ gives $1$, $n=-1$ gives $-\frac12\cos\theta$, and $\pm n$, $n\ge2$, give $(-1)^{n-1}\left[\frac1{n-1}-\frac1{n+1}\right]$:
$$\boxed{\theta\sin\theta=1-\tfrac12\cos\theta+2\sum_{n=2}^\infty\frac{(-1)^{n+1}}{n^2-1}\cos n\theta}\quad(-\pi\le\theta\le\pi).$$
At $\theta=\pm\pi$ the periodic $\theta\cos\theta$ jumps between $-\pi$ and $\pi$ and its series gives $0$; the periodic $\theta\sin\theta$ is continuous, so its series is valid there too.

## Final results
The boxed formulae; (a) converges to $f$ for all $\theta$; (b) sum $=\frac12(\pi\coth\pi-1)\approx1.0766740$.

## Check output (`IB_methods_sheet-1_qx01_check.py`)
```
a max coefficient error n<=8: 1.4210854715202004e-14
b max coefficient error n<=8: 1.6792123247455493e-15
tcos max coefficient error n<=8: 3.3306690738754696e-16
tsin max coefficient error n<=8: 1.6653345369377348e-16
complex coefficients (c): ok
sum 1/(1+n^2): 1.0766740474685812 1.076674047468581
(a) at theta=pi: -7.105427357601002e-15
(b) at pi: 11.59191651483432 average cosh pi 11.591953275521519
theta sin theta series at pi: 9.999975000507533e-06
```

## Confidence
High.
