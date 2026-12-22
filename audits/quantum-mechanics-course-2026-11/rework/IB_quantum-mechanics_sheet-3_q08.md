Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/quantum-mechanics/sheet-3/q08

Transcription against the print (2025-26 sheet 3, p. 2, Q8): ok.

## Solution

### (a)
Quoted: $-\hbar^2\nabla^2\chi=-\frac{\hbar^2}{r}\partial_r^2(r\chi)+\frac1{r^2}\hat L^2\chi$, where $\hat L^2$ acts only on $\theta,\varphi$; and the eigenvalues of $\hat L^2$ on regular functions on the sphere are $\hbar^2\ell(\ell+1)$, $\ell=0,1,2,\dots$

For $\chi(\mathbf x)=R(r)Y(\theta,\varphi)$ (not identically zero), $\hat H\chi=E\chi$ is, for $r>0$,
$$-\frac{\hbar^2}{2\mu r}(rR)''\,Y+\frac{R}{2\mu r^2}\hat L^2Y+URY=ERY.\qquad(1)$$

*Only if.* Multiply (1) by $2\mu r^2$:
$$R(r)\,\hat L^2Y=g(r)\,Y,\qquad g(r)=\hbar^2r(rR)''+2\mu r^2(E-U)R .$$
Choose $r_0$ with $R(r_0)\ne0$: $\hat L^2Y=\lambda Y$ with the constant $\lambda=g(r_0)/R(r_0)$. So $Y$ is an eigenfunction, $\lambda=\hbar^2\ell(\ell+1)$: this is (i). Put this back in (1) and evaluate at a direction where $Y\ne0$; multiplying by $r$, with $\chi(r)=rR(r)$,
$$-\frac{\hbar^2}{2\mu}\chi''+\left[U(r)+\frac{\hbar^2\ell(\ell+1)}{2\mu r^2}\right]\chi=E\chi,\qquad(2)$$
which is (ii).

*If.* Given (i) and (ii), multiply (2) by $Y/r$ and use $\hat L^2Y=\hbar^2\ell(\ell+1)Y$: this is (1), so $\hat H\chi=E\chi$ with the same $E$.

*Conditions.* Normalisability $\int|\chi|^2d^3x<\infty$ is equivalent to $\int_0^\infty|\chi(r)|^2dr<\infty$. At the origin (2) must be taken with $\chi(0)=0$ (for potentials less singular than $1/r^2$ there): for $\ell=0$ the behaviour $R\sim1/r$ would give $\nabla^2(1/r)=-4\pi\delta^3(\mathbf x)$, so (1) would fail at $r=0$; for $\ell\ge1$ the bad solution $R\sim r^{-\ell-1}$ is not normalisable.

### (b)
**$\ell=0$.** (2) is $-\frac{\hbar^2}{2\mu}\chi''+\frac12\mu\omega^2r^2\chi=E\chi$ on $r>0$, $\chi(0)=0$, $\chi$ normalisable. The odd extension $\chi(-r)=-\chi(r)$ is a normalisable solution of the one-dimensional oscillator on the whole line ($\chi,\chi'$ are continuous at 0, and $\chi''(0)=0$); conversely every odd 1D eigenstate restricts to a solution. The 1D levels are $(n+\frac12)\hbar\omega$ with parity $(-1)^n$, so $n=2k+1$ and
$$E=(2k+\tfrac32)\hbar\omega,\qquad k=0,1,2,\dots\quad(\tfrac32,\tfrac72,\tfrac{11}2,\dots)\hbar\omega .$$

**General $\ell$.** With $y=(\mu\omega/\hbar)^{1/2}r$ and $\varepsilon=2E/\hbar\omega$, (2) becomes $\chi_{yy}+\left(\varepsilon-y^2-\ell(\ell+1)/y^2\right)\chi=0$. For $\chi=fe^{-y^2/2}$, $\chi_{yy}=(f''-2yf'+(y^2-1)f)e^{-y^2/2}$, so
$$f''-2yf'+\left(\frac{2E}{\hbar\omega}-1-\frac{\ell(\ell+1)}{y^2}\right)f=0.\qquad(3)$$
With $f=Cy^\alpha$: $[\alpha(\alpha-1)-\ell(\ell+1)]y^{\alpha-2}+[\varepsilon-1-2\alpha]y^\alpha=0$ for all $y>0$, so $\alpha=\ell+1$ or $\alpha=-\ell$, and $\varepsilon=2\alpha+1$:

* $\alpha=\ell+1$: $f=Cy^{\ell+1}$, $E=(\ell+\frac32)\hbar\omega$. Here $R\propto r^\ell e^{-\mu\omega r^2/2\hbar}$: regular and normalisable, a genuine eigenstate.
* $\alpha=-\ell$: $f=Cy^{-\ell}$, formally $E=(\frac12-\ell)\hbar\omega$. Not acceptable: for $\ell\ge1$, $\int_0|\chi|^2dr\sim\int_0r^{-2\ell}dr$ diverges; for $\ell=0$, $\chi(0)\neq0$, $R\sim1/r$, which does not satisfy the equation at the origin.

So the energy eigenvalues are $E=(\ell+\frac32)\hbar\omega$.

### (c)
Put $f=\sum_{n\ge0}a_ny^{\sigma+n}$, $a_0\neq0$, in (3). The lowest power gives $\sigma(\sigma-1)=\ell(\ell+1)$, so $\sigma=\ell+1$ or $-\ell$. For either value, a solution with odd coefficients zero exists (below), so the two together span the solutions of the second-order equation; a non-zero $y^{-\ell}$ component is rejected as in (b). Take $\sigma=\ell+1$. The next power gives $2(\ell+1)a_1=0$, so $a_1=0$, and in general
$$(n+2)(n+2\ell+3)\,a_{n+2}=(2n+2\ell+3-\varepsilon)\,a_n ,\qquad(4)$$
so all odd coefficients vanish. (For $\sigma=-\ell$ the left factor is $(n+2)(n+1-2\ell)$, non-zero for even $n$, so that series also exists.)

*The series must terminate.* Suppose not, and write $b_m=a_{2m}$. By (4)
$$\frac{b_{m+1}}{b_m}=\frac{m+c}{(m+1)(m+\ell+\frac32)},\quad c=\tfrac14(2\ell+3-\varepsilon),$$
so $(m+1)b_{m+1}/b_m\to1$. Fix $\theta\in(\frac12,1)$. For $m\ge M$ the ratio is at least $\theta/(m+1)$; the $b_m$ then have one sign and $|b_m|\ge K\theta^m/m!$ with $K>0$. Hence $|f|\ge Ky^{\ell+1}e^{\theta y^2}-(\text{polynomial growth})$ and $|\chi|=|f|e^{-y^2/2}$ grows at least like $e^{(\theta-1/2)y^2}$: not normalisable.

*Terminating case.* The series stops exactly when $\varepsilon=2n+2\ell+3$ for some even $n=2k$:
$$E=\left(2k+\ell+\tfrac32\right)\hbar\omega,\qquad k=0,1,2,\dots$$
$$f(y)=y^{\ell+1}\sum_{m=0}^k b_my^{2m},\quad b_{m+1}=-\frac{(k-m)}{(m+1)(m+\ell+\frac32)}\,b_m,\qquad\text{i.e. } f\propto y^{\ell+1}L_k^{(\ell+1/2)}(y^2).$$
These are polynomials times $e^{-y^2/2}$ with $\chi(0)=0$, so all are normalisable eigenstates. $k=0$ gives the solutions of (b), $\ell=0$ gives its levels.

*Allowed $\ell$.* Write $E=(N+\frac32)\hbar\omega$, $N=0,1,2,\dots$ Then $\ell=N-2k\ge0$:
$$\ell=N,N-2,N-4,\dots,\ \text{ending at }0\ (N\text{ even})\text{ or }1\ (N\text{ odd}).$$
Check: the degeneracy is $\sum(2\ell+1)=\frac12(N+1)(N+2)$, as from Cartesian separation.

## Final answers
(b) $\ell=0$: $E=(2k+\frac32)\hbar\omega$. Equation (3). $f=Cy^{\ell+1}$, $E=(\ell+\frac32)\hbar\omega$ (the other formal power $y^{-\ell}$, $E=(\frac12-\ell)\hbar\omega$, is inadmissible). (c) $f=y^{\ell+1}\times$ (degree-$k$ polynomial in $y^2$), $E=(2k+\ell+\frac32)\hbar\omega=(N+\frac32)\hbar\omega$, $\ell=N,N-2,\dots,0$ or $1$.

## Check output
```
f'' - 2y f' + (2E/hbar w - 1 - l(l+1)/y^2) f = 0; powers l+1 and -l; E=(2k+l+3/2) hbar w; degeneracy (N+1)(N+2)/2
PASS q08
```

Confidence: high.

Exposure: none.
