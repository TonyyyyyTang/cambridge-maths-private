# IB/quantum-mechanics/sheet-1/q03: blind rework (Claude Opus 5.6)

The fine-structure constant is $\alpha=\dfrac{e^2}{4\pi\epsilon_0\hbar c}\approx\dfrac1{137}$, so $\dfrac{e^2}{4\pi\epsilon_0}=\alpha\hbar c$. The proton is treated as fixed.

**Orbits.** Force balance and quantised angular momentum are
$$\frac{m_ev^2}{r}=\frac{\alpha\hbar c}{r^2}\ \Rightarrow\ m_ev^2r=\alpha\hbar c,\qquad m_evr=n\hbar,\quad n=1,2,\dots$$
($n=0$ is excluded, since force balance requires $v\ne0$.) Dividing the first by the second,
$$v_n=\frac{\alpha c}{n},\qquad r_n=\frac{n\hbar}{m_ev_n}=\frac{n^2\hbar}{m_ec\,\alpha}.$$

**Energy.** The potential energy, with zero at infinity, is $-\alpha\hbar c/r=-m_ev^2$ by force balance. Hence
$$E_n=\tfrac12m_ev_n^2-m_ev_n^2=-\tfrac12m_ev_n^2=-\frac{m_ec^2\alpha^2}{2n^2}.$$

**Ground state.** With $n=1$,
$$r_0=\frac{\hbar}{m_ec\,\alpha}=\frac{\lambda_{\rm C}}\alpha\ (\approx5.29\times10^{-11}\,\mathrm m),\qquad v=\alpha c\approx\frac{c}{137}.$$
Relativistic corrections are of relative order $v^2/c^2=\alpha^2\approx5\times10^{-5}$, so neglecting them is justified. For $n>1$ the speed $\alpha c/n$ is smaller still.

**Photon energy.** In a decay $n\to n'<n$ the photon energy is (neglecting the atom's recoil)
$$E_\gamma=E_n-E_{n'}=\tfrac12m_ec^2\alpha^2\left(\frac1{n'^2}-\frac1{n^2}\right).$$
For given $n$ this is largest for $n'=1$, giving $\frac12m_ec^2\alpha^2(1-1/n^2)$. This increases with $n$, so over all excited states
$$E_{\max}=\tfrac12m_ec^2\alpha^2\approx13.6\ \mathrm{eV}.$$
This is the ionisation energy. It is the limit $n\to\infty$: every actual decay from a bound state gives slightly less.

**Minimum wavelength.** $E_\gamma=2\pi\hbar c/\lambda$, so
$$\lambda_{\min}=\frac{2\pi\hbar c}{E_{\max}}=\frac{4\pi\hbar}{m_ec\,\alpha^2}=\frac{4\pi\lambda_{\rm C}}{\alpha^2}=\frac{4\pi}{\alpha}\,r_0\approx9.1\times10^{-8}\,\mathrm m .$$
For decay from a particular level $n$ the minimum is $\frac{4\pi r_0}{\alpha}\left(1-\frac1{n^2}\right)^{-1}$, which is larger.

**Comparison.** $\lambda_{\min}/r_0=4\pi/\alpha\approx1.7\times10^3\gg1$, so $\lambda_{\min}\gg r_0$, and every emitted photon has a wavelength at least this long.

## Final results
- $v_n=\alpha c/n$, $r_n=n^2\lambda_{\rm C}/\alpha$, $E_n=-m_ec^2\alpha^2/2n^2$; $r_0=\lambda_{\rm C}/\alpha$, $v_1=\alpha c$.
- $E_{\max}=\frac12m_ec^2\alpha^2\approx13.6$ eV (supremum, $n\to\infty$ to $1$); from a fixed level $n$, $\frac12m_ec^2\alpha^2(1-1/n^2)$.
- $\lambda_{\min}=4\pi\lambda_{\rm C}/\alpha^2=4\pi r_0/\alpha\approx91$ nm $\approx1722\,r_0$.

## Check output
```
r0 5.2917721054674014e-11 CODATA a0 5.29177210544e-11
Emax/eV 13.605693122843585 lambda_min 9.112670505924774e-08 1/R_inf 9.112670505826365e-08
lambda_min/r0 1722.0451531746164 4pi/alpha 1722.0451531746162 v1/c 0.0072973525643
PASS
```
Confidence: high. Ambiguity: the question does not say whether the maximum is for a fixed $n$ or over all $n$; both are given.
