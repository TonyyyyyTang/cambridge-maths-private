# IB/methods/sheet-1/qx19: blind rework

Question 6 on the original page 2 agrees with the packet. The sheet defines, just above the question (not in the packet), $\tilde f(k)=\int_{-\infty}^\infty f(x)e^{-ikx}dx$, so $f(x)=\frac1{2\pi}\int\tilde f(k)e^{ikx}dk$. Take $n>0$, and $D,t>0$.

## Transform of the Gaussian
$|\partial_k(e^{-n^2x^2}e^{-ikx})|=|x|e^{-n^2x^2}$ is integrable and independent of $k$, so we may differentiate under the integral. Using $xe^{-n^2x^2}=-\frac1{2n^2}\frac{d}{dx}e^{-n^2x^2}$ and integrating by parts (boundary terms vanish),
$$\tilde f'(k)=-i\int xe^{-n^2x^2}e^{-ikx}dx=\frac i{2n^2}\int\Big(\frac{d}{dx}e^{-n^2x^2}\Big)e^{-ikx}dx=\frac i{2n^2}(ik)\tilde f(k)=-\frac k{2n^2}\tilde f(k).$$
So $\tilde f(k)=\tilde f(0)e^{-k^2/4n^2}$, and $\tilde f(0)=\int e^{-n^2x^2}dx=\sqrt\pi/n$. Hence
$$\tilde f(k)=\frac{\sqrt\pi}n\exp\Big[-\frac{k^2}{4n^2}\Big].$$
*Normalisation note.* For $n=1/\sqrt2$: $e^{-x^2/2}\mapsto\sqrt{2\pi}\,e^{-k^2/2}$. With the symmetric convention (factor $1/\sqrt{2\pi}$ in both the transform and its inverse) $e^{-x^2/2}$ is its own transform.

## Shifted Gaussian
Put $u=x-\mu$: $\int e^{-n^2(x-\mu)^2}e^{-ikx}dx=e^{-ik\mu}\int e^{-n^2u^2}e^{-iku}du$, so
$$\tilde f(k)=\frac{\sqrt\pi}n\exp\Big[-ik\mu-\frac{k^2}{4n^2}\Big].$$

## Inverse transform of $e^{-Dk^2t}$
Choose $1/(4n^2)=Dt$, i.e. $n=1/(2\sqrt{Dt})$. Then $e^{-Dk^2t}=\frac n{\sqrt\pi}\tilde f(k)$, so by linearity and inversion
$$g(x)=\frac n{\sqrt\pi}e^{-n^2x^2}=\frac1{\sqrt{4\pi Dt}}\exp\Big[-\frac{x^2}{4Dt}\Big],$$
the fundamental solution of the diffusion equation. (For $t=0$, $\tilde g=1$ and $g=\delta$.)

## The family $\delta_n$
$$\delta_n(x)=\frac n{\sqrt\pi}e^{-n^2x^2},\qquad\tilde\delta_n(k)=e^{-k^2/4n^2}.$$

Sketches. Both are even, positive bell curves with a single maximum at the origin.

| | $\delta_n(x)$: height; half-width at $1/e$ | $\tilde\delta_n(k)$: height; half-width at $1/e$ |
|---|---|---|
| general | $n/\sqrt\pi$; $1/n$ | $1$; $2n$ |
| small $n$ | low and very broad | height 1, narrow spike about $k=0$ |
| large $n$ | tall and narrow | height 1, very broad, nearly flat |

```
        delta_n(x)                         tilde delta_n(k)
            |                                    1
           /|\   large n                  _____--|--_____   large n
           |||                        ---       /|\      ---
           |||                                  |||
   ___---__|||__---___  small n                 |||  small n
  _________/|\_________ x            __________/ | \__________ k
```

The curves $\delta_n$ all enclose area
$$\int_{-\infty}^\infty\delta_n(x)dx=\tilde\delta_n(0)=1\quad\text{for every }n,$$
while the $\tilde\delta_n$ all pass through height $1$ at $k=0$. The product of the widths is $\frac1n\cdot2n=2$, independent of $n$.

**As $n\to\infty$.** $\delta_n(0)\to\infty$, $\delta_n(x)\to0$ for each $x\ne0$, and the area stays 1. For $g$ bounded and continuous, substituting $s=nx$,
$$\int\delta_n(x)g(x)dx=\frac1{\sqrt\pi}\int e^{-s^2}g(s/n)ds\to g(0)$$
by dominated convergence. So $\delta_n\to\delta$, the Dirac delta, in the sense of distributions (not as an ordinary function). Correspondingly $\tilde\delta_n(k)\to1$ for each fixed $k$, consistent with $\tilde\delta(k)=\int\delta(x)e^{-ikx}dx=1$ and $\delta(x)=\frac1{2\pi}\int e^{ikx}dk$. (As $n\to0$ the roles reverse: $\delta_n\to0$ pointwise and $\frac1{2\pi}\cdot\frac{\sqrt\pi}{n}\tilde\delta_n(k)\to\delta(k)$.)

## Final results
- $\tilde f=\frac{\sqrt\pi}ne^{-k^2/4n^2}$; shifted: $\frac{\sqrt\pi}ne^{-ik\mu-k^2/4n^2}$.
- Inverse of $e^{-Dk^2t}$: $(4\pi Dt)^{-1/2}e^{-x^2/4Dt}$.
- $\tilde\delta_n=e^{-k^2/4n^2}$, $\int\delta_n=1$, $\delta_n\to\delta$ and $\tilde\delta_n\to1$ as $n\to\infty$.

## Check output (`IB_methods_sheet-1_qx19_check.py`, passed)
```
n 0.5 int delta_n 1.0
n 0.7071 int delta_n 1.0
n 2.0 int delta_n 1.0
inverse transform ok
n 1 int delta_n g 0.7788007831 -> g(0)=1
n 10 int delta_n g 0.9975031224 -> g(0)=1
n 100 int delta_n g 0.9999750003 -> g(0)=1
OK
```

## Confidence
High.
