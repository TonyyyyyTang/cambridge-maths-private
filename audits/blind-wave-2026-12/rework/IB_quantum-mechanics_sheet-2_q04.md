# IB/quantum-mechanics/sheet-2/q04 — blind solution

## Sketch of $U$
Even, negative, smooth single well. Minimum $U(0)=-\hbar^2/m$; increasing for $x>0$; $U\sim-\frac{4\hbar^2}{m}e^{-2|x|}\to0^-$. Inflections where $(\operatorname{sech}^2x)''=4\operatorname{sech}^2x-6\operatorname{sech}^4x=0$, i.e. $\operatorname{sech}^2x=\frac23$: $x=\pm\sinh^{-1}(1/\sqrt2)\approx\pm0.66$, $U=-2\hbar^2/3m$.
```
 U
 0 ----------------------------+---------------------------- x
   ''''-----.....              |              .....-----''''
                 '-.           |           .-'
                    \          |          /
                     \         |         /
                      '.       |       .'
                        '-.____|____.-'      min -hbar^2/m at x=0
```

## Factorised form
$-\frac{\hbar^2}{2m}\chi''-\frac{\hbar^2}m\operatorname{sech}^2x\,\chi=E\chi$; multiply by $2m/\hbar^2$: $\ -\chi''-2\operatorname{sech}^2x\,\chi=\mathcal E\chi$. And
$$\hat A^\dagger\hat A\chi=\left(-\tfrac{d}{dx}+\tanh x\right)(\chi'+\tanh x\,\chi)=-\chi''-\operatorname{sech}^2x\,\chi-\tanh x\,\chi'+\tanh x\,\chi'+\tanh^2x\,\chi=-\chi''-2\operatorname{sech}^2x\,\chi+\chi,$$
using $\tanh^2=1-\operatorname{sech}^2$. So the equation is equivalent to $\hat A^\dagger\hat A\chi=(\mathcal E+1)\chi$.

## Integration by parts
Let $\phi=\hat A\chi$. As $\tanh x$ is real,
$$\int\chi^*\hat A^\dagger\phi\,dx=\int(-\chi^*\phi'+\tanh x\,\chi^*\phi)dx=-[\chi^*\phi]_{-\infty}^\infty+\int(\chi'^*+\tanh x\,\chi^*)\phi\,dx=\int(\hat A\chi)^*(\hat A\chi)dx.$$
The boundary term is $\chi^*\chi'+\tanh x|\chi|^2$ and vanishes as $\chi\to0$ with $\chi'$ bounded, as is required of a normalisable wavefunction.

*For eigenfunctions this is automatic.* If $\int|\chi|^2<\infty$ and $\chi''=-(2\operatorname{sech}^2x+\mathcal E)\chi$, then $\chi''\in L^2$. Integrating, $\int_0^X|\chi'|^2=\operatorname{Re}[\chi^*\chi']_0^X-\operatorname{Re}\int_0^X\chi^*\chi''$, the last integral being bounded. If the left side were unbounded, $\frac12\frac{d}{dX}|\chi|^2=\operatorname{Re}\chi^*\chi'\to\infty$, so $|\chi|^2\to\infty$, contradicting normalisability. So $\chi'\in L^2$. Then $|\chi|^2$ and $|\chi'|^2$ are integrable with integrable derivatives, so both $\to0$; similarly at $-\infty$.

## Non-negative eigenvalues
If $\hat A^\dagger\hat A\chi=\lambda\chi$ with $\int|\chi|^2=1$, then
$$\lambda=\int\chi^*\hat A^\dagger\hat A\chi\,dx=\int|\hat A\chi|^2dx\ge0.$$
For an energy eigenstate $\lambda=\mathcal E+1$, so every energy eigenvalue, in particular the ground state's, has $\mathcal E\ge-1$, i.e. $E\ge-\hbar^2/2m$.

## $\mathcal E=-1$ iff $\hat A\chi_0=0$
($\chi_0$ is a normalised wavefunction.) If $\hat A\chi_0=0$ then $\hat A^\dagger\hat A\chi_0=0$, so $\mathcal E+1=0$. Conversely if $\mathcal E=-1$ then $\int|\hat A\chi_0|^2dx=\lambda=0$; the integrand is continuous and non-negative, so $\hat A\chi_0=\chi_0'+\tanh x\,\chi_0=0$ everywhere.

(Normalisability matters: $\sinh x+x\operatorname{sech}x$ also solves the $\mathcal E=-1$ equation but $\hat A$ of it is $2\cosh x\neq0$. It grows at infinity and is not a state.)

## $\chi_0$
$(\chi_0\cosh x)'=\cosh x(\chi_0'+\tanh x\,\chi_0)=0$, so $\chi_0=N\operatorname{sech}x$. This is normalisable: $\int\operatorname{sech}^2x\,dx=2$, so
$$\boxed{\chi_0(x)=\tfrac1{\sqrt2}\operatorname{sech}x}\quad(\text{up to a phase}),\qquad\mathcal E=-1,\quad E_0=-\frac{\hbar^2}{2m}.$$
Hence the bound is attained: this is the ground state, and it is non-degenerate.

**Sketch.** Even, positive, no nodes; maximum $1/\sqrt2\approx0.71$ at $x=0$; decays as $\sqrt2e^{-|x|}$; inflections where $\operatorname{sech}^2x=\frac12$ ($\chi_0''=(1-2\operatorname{sech}^2x)\chi_0$), $x=\pm\cosh^{-1}\sqrt2\approx\pm0.88$, height $\frac12$: exactly the classical turning points $U=E_0$.
```
                          0.71
                         .-"-.
                       .'  |  '.
                      /    |    \        inflections x=+-0.88
                   .-'     |     '-.
        ___....--''        |        ''--....___
   ------------------------+------------------------ x
```

## Final results
$\hat A^\dagger\hat A=-d^2/dx^2-2\operatorname{sech}^2x+1$; eigenvalues $\mathcal E+1=\int|\hat A\chi|^2\ge0$; $\mathcal E\geq-1$, attained only by $\chi_0=\frac1{\sqrt2}\operatorname{sech}x$, $E_0=-\hbar^2/2m$.

## Check output (`IB_quantum-mechanics_sheet-2_q04_check.py`)
```
A^dagger A = -d^2-2sech^2+1: ok
A sech=0; H sech=-sech: ok
second epsilon=-1 solution sinh+x sech: ok, A of it = 2cosh x (not zero, not normalisable)
norm of sech/sqrt2: 0.9999999999999999
parts identity: (3.8437584206506035+1.5201210613450297e-16j) (3.8437584206506035-9.031211356150336e-20j)
lowest eps in box |x|<15: [-1.00000097  0.01258113]
exit 0
```

## Confidence
High.
