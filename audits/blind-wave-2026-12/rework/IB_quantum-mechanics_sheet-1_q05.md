# IB/quantum-mechanics/sheet-1/q05 — blind solution

Statement read as printed; no problem found. It is a discussion question, so there is no unique answer.

## What is observed
Electrons of momentum $p$ go through slits a distance $d$ apart and are detected on a screen at distance $L\gg d$.

1. **Localised hits.** Each electron produces one small spot, carrying the whole charge $-e$ and mass $m$. It never gives two half-electrons, and two detectors never share one electron.
2. **Random position.** Identically prepared electrons land in different places; only the distribution is reproducible.
3. **Interference.** After many hits, the density of spots shows fringes, with spacing $\lambda L/d$, $\lambda=h/p$. With only one slit open these two-slit fringes are absent (there is just the broad single-slit pattern).
4. **One at a time.** The same fringes build up when the beam is so weak that at most one electron is in the apparatus at any time.
5. **Which-way detection.** If the apparatus records which slit each electron used, it is always found at exactly one slit, and the fringes disappear.

## Why a particle model fails
Suppose each electron is a classical particle with a definite path, so that it passes through slit 1 or slit 2, and what it then does is unaffected by whether the other slit is open. These alternatives are exclusive, so the arrival densities (per electron sent) satisfy
$$P_{12}(y)=P_1(y)+P_2(y)\ \ge\ P_1(y).$$
Experiment gives instead, with amplitudes $\psi_1,\psi_2$ for the two slits,
$$P_{12}=|\psi_1+\psi_2|^2=P_1+P_2+2\sqrt{P_1P_2}\cos\delta(y),\qquad \delta\approx\frac{2\pi d\,y}{\lambda L}.$$
At a dark fringe $P_{12}\approx0<P_1$: opening a second slit *stops* electrons arriving at places they reached before. No additive rule for independent paths allows this. Forces between different electrons are not the explanation, because of 4. Classical mechanics also contains no length $h/p$ to fix the fringe spacing.

(Observations 1 and 5 are what a particle model does explain.)

## Why a wave model fails
Suppose the electron *is* a classical wave, with its charge and energy spread with density proportional to $|\psi|^2$. This explains 3, including $\lambda L/d$. But:

- The wave reaches the whole screen, so each electron should give a faint, spread-out, complete fringe pattern, and reducing the intensity should make the pattern fainter, not turn it into occasional full-strength spots. This contradicts 1.
- The wave goes through both slits, so detectors there should each find part of the charge. In fact one finds all of it and the other nothing.
- A linear deterministic wave equation with the same initial wave gives the same result each time, contradicting 2.
- To produce one spot, a wave spread over the screen would have to contract at once to a point; nothing in the wave equation does this.

So propagation is wave-like and detection is particle-like; neither classical picture contains both.

## Other simple models, and their problems

**(a) The electron is a small wave packet (a "lump" of wave).** To give fringes the packet must cover both slits, and the parts at the slits then separate over the screen; the "whole electron in one spot" problem returns. Free packets also spread: a Gaussian of initial width $s$ has width $s\sqrt{1+(\hbar t/2ms^2)^2}$, so an electron confined to $10^{-10}\,$m would be about $580\,$km wide after one second, yet electrons are always detected as compact whole objects.

**(b) Waves as a collective effect of many electrons (like water waves).** Then fringes should vanish in a weak beam. They do not (4).

**(c) A particle deflected by the slits in a complicated way.** A particle going through slit 1 would have to be deflected differently according to whether slit 2, far away on its own scale, is open. The rule must depend on $d$ and $p$ through $h/p$ and not on the material of the screen. This is a non-local force invented to give the answer.

**(d) A wave, but detectors absorb it in lumps at random, at a rate proportional to $|\psi|^2$.** This gives localised random spots with the right density. But if distant detectors fire independently, sometimes two fire for one electron and sometimes none, so charge and energy are conserved only on average. This is not seen. Preventing it requires the firing of one detector to switch off the wave everywhere else instantly.

**(e) A particle and a wave (pilot wave, de Broglie–Bohm).** The particle goes through one slit; a wave $\psi$ obeying Schrödinger's equation goes through both and guides it,
$$\dot x=\frac{\hbar}{m}\operatorname{Im}\frac{\psi'}{\psi}.$$
If initial positions are random with density $|\psi|^2$ then they have density $|\psi|^2$ at all times, since $\rho=|\psi|^2$ satisfies $\partial_t\rho+\partial_x(\rho\dot x)=0$ with $\rho\dot x=\frac{\hbar}{m}\operatorname{Im}(\bar\psi\psi')$ the probability current. This reproduces the fringes with single hits. Its problems: the wave acts on the particle but the particle does not act on the wave; the initial $|\psi|^2$ distribution is an extra assumption and the individual paths cannot be observed; for $N$ particles the wave lives in $3N$-dimensional space and the velocity of one particle depends instantly on the positions of distant ones, which is hard to reconcile with relativity. (Bell's theorem shows that, granted the usual assumptions such as freely chosen settings and single outcomes, some such non-locality is unavoidable in any theory agreeing with the observed correlations.)

**(f) The wave is only a probability amplitude (standard quantum mechanics).** $\psi$ evolves by Schrödinger's equation, probabilities are $|\psi|^2$, and after a measurement $\psi$ is replaced by a state concentrated at the result. This agrees with every experiment: with no path record we add amplitudes; if the two paths leave a detector in states $\chi_1,\chi_2$ the interference term is multiplied by $\langle\chi_1,\chi_2\rangle$, which is $0$ for a perfect which-way detector. The problem is conceptual: the collapse is not a consequence of Schrödinger's equation, and the theory does not say exactly what counts as a "measurement", since detectors are also made of atoms. It also gives no answer to "which slit did it go through?" when that is not measured. $\psi$ is not simply our ignorance of a definite slit, since that would give $P_1+P_2$.

**(g) Change or reinterpret the evolution.** If collapse is a real random physical process, new constants and a modified equation are needed (and collapse is again non-local). If collapse never happens, all outcomes occur in separate branches, and one must explain the meaning of the probabilities $|\psi|^2$.

## Final results
- Particle model: predicts $P_{12}=P_1+P_2$; refuted by fringes, especially by $P_{12}<P_1$ at dark fringes, which persist one electron at a time.
- Wave model: gives fringes of spacing $\lambda L/d$, $\lambda=h/p$, but not whole, localised, random hits, nor detection at a single slit.
- The data need wave-like (amplitude-adding) propagation with particle-like detection, $P=|\psi_1+\psi_2|^2$. Each simple model above either contradicts the data (a–d) or pays with non-locality, an unexplained collapse, or another conceptual cost (e–g).

## Check output
    50 keV wavelength (pm): 5.355, fringe spacing for d=1um, L=1m (um): 5.355
    measured spacing/ (lam L/d) = 0.9999987009478752
    min I12 = 9.055075672466413e-10  with I1 = 1
    width after 1 s (km): 578.8381798194462
    pilot wave: KS distance to |psi|^2 = 0.0049 (5% level 0.0096); fraction crossing axis = 0
    hits in equal windows: bright 1452 dark 56
    ALL OK

Confidence: high on the physics; the choice of alternative models is open-ended.
