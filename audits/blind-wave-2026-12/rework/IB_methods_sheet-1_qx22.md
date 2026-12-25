# IB/methods/sheet-1/qx22: blind solution

Convention: $\tilde f(k)=\int_{-\infty}^\infty f(x)e^{-ikx}dx$, Parseval $\int|f|^2dx=\frac1{2\pi}\int|\tilde f|^2dk$ for $f\in L^1\cap L^2$.

## Transform of f
$f$ is even, so for $k\ne\pm1$
$$\tilde f(k)=\int_{-\pi/2}^{\pi/2}\cos x\cos kx\,dx=\frac{\sin\frac{(1+k)\pi}2}{1+k}+\frac{\sin\frac{(1-k)\pi}2}{1-k}=\cos\tfrac{k\pi}2\Big(\frac1{1+k}+\frac1{1-k}\Big)=\frac{2\cos(\pi k/2)}{1-k^2}.$$
At $k=\pm1$ the singularity is removable (value $\pi/2$), so $\tilde f$ is continuous.

## Transform of f'
$f$ is continuous, since $\cos(\pm\pi/2)=0$, and piecewise $C^1$. So $f'(x)=-\sin x$ for $|x|<\pi/2$ and $0$ for $|x|>\pi/2$, with no delta functions at $\pm\pi/2$. Integrating by parts,
$$\widetilde{f'}(k)=\big[\cos x\,e^{-ikx}\big]_{-\pi/2}^{\pi/2}+ik\int_{-\pi/2}^{\pi/2}\cos x\,e^{-ikx}dx=ik\tilde f(k).$$

## Parseval
$\int f^2=\int_{-\pi/2}^{\pi/2}\cos^2x\,dx=\frac\pi2$ and $\int f'^2=\int_{-\pi/2}^{\pi/2}\sin^2x\,dx=\frac\pi2$. Both $f,f'$ are bounded with compact support, so Parseval applies. The integrands in $k$ are even, so
$$\frac\pi2=\frac1\pi\int_0^\infty\frac{4\cos^2(\pi k/2)}{(1-k^2)^2}dk,\qquad \frac\pi2=\frac1\pi\int_0^\infty\frac{4k^2\cos^2(\pi k/2)}{(1-k^2)^2}dk,$$
i.e. both $k$-integrals equal $\pi^2/8$.

Put $t=\pi k/2$: $dk=\frac2\pi dt$ and $1-k^2=\frac4{\pi^2}\big(\frac{\pi^2}4-t^2\big)$. Then
$$\frac{\pi^2}8=\frac{\pi^4}{16}\cdot\frac2\pi\int_0^\infty\frac{\cos^2t}{(\frac{\pi^2}4-t^2)^2}dt=\frac{\pi^3}8\int_0^\infty\frac{\cos^2t}{(\frac{\pi^2}4-t^2)^2}dt ,$$
so $\int_0^\infty\frac{\cos^2t}{(\pi^2/4-t^2)^2}dt=\frac1\pi$, and multiplying by $\pi^2/4$ gives $\pi/4$.
In the second integral $k^2=\frac{4}{\pi^2}t^2$, so $\frac{\pi^2}8=\frac{\pi^3}8\cdot\frac4{\pi^2}\int_0^\infty\frac{t^2\cos^2t}{(\pi^2/4-t^2)^2}dt$, giving $\pi/4$ again. Hence
$$\int_0^\infty\frac{t^2\cos^2t}{(\frac{\pi^2}4-t^2)^2}dt=\int_0^\infty\frac{\frac{\pi^2}4\cos^2t}{(\frac{\pi^2}4-t^2)^2}dt=\frac\pi4.\qquad\blacksquare$$

Convergence: at $t=\pi/2$ the double zero of $\cos^2t$ cancels the double pole; at infinity the integrands are $O(t^{-2})$ and $O(t^{-4})$.

## Final results
- $\tilde f(k)=2\cos(\pi k/2)/(1-k^2)$ and $\widetilde{f'}=ik\tilde f$ (no boundary deltas).
- Both integrals equal $\pi/4$, as stated. No problem found in the statement.

## Check output (IB_methods_sheet-1_qx22_check.py)
```
t^2 integral      0.78539816339744830962
pi^2/4 integral   0.78539816339744830961
pi/4              0.78539816339744830962
PASS
```

Confidence: high.
