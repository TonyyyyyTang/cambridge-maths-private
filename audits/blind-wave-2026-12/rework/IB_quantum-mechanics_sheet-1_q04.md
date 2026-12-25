# IB/quantum-mechanics/sheet-1/q04 — blind solution

**Radius.** For a particle of mass $M$ and charge $-e$ circling a fixed proton, the Bohr conditions
$$\frac{Mv^2}{r}=\frac{e^2}{4\pi\varepsilon_0r^2},\qquad Mvr=n\hbar$$
give (the first gives $Mv^2r=e^2/4\pi\varepsilon_0$, the second $M^2v^2r^2=n^2\hbar^2$; divide)
$$r_n=\frac{4\pi\varepsilon_0\hbar^2}{Me^2}\,n^2 .$$
So $r_1\propto1/M$. With $M=207m_e$,
$$r_1^{(\mu)}\approx\frac{r_1^{(e)}}{207}\approx\frac{5.29\times10^{-11}\,\text m}{207}\approx2.6\times10^{-13}\,\text m .$$

*Proton recoil.* The two-body problem replaces $M$ by the reduced mass $Mm_p/(M+m_p)$. With $m_p\approx1836m_e$ this is $\approx186m_e$ for the muon, against $0.9995m_e$ for the electron. The ratio is then
$$\frac{r_1^{(e)}}{r_1^{(\mu)}}=207\,\frac{1+m_e/m_p}{1+207m_e/m_p}\approx186,\qquad r_1^{(\mu)}\approx2.8\times10^{-13}\,\text m .$$
Either way muonic hydrogen is about 200 times smaller. (It is still a few hundred times larger than the proton, about $10^{-15}$ m. The binding energy is larger by the same factor, about 2.5 keV instead of 13.6 eV.)

**Fusion.** To fuse, nuclei must come within a few $10^{-15}$ m, against the Coulomb repulsion.

- *Closer approach.* Muonic hydrogen is neutral and about 200 times smaller, so the muon screens the proton's charge down to distances of about $10^{-13}$ m. Another nucleus feels no strong repulsion until it is that close. In a molecule or molecular ion bound by a muon, all lengths scale the same way: the nuclear separation is about $5\times10^{-13}$ m, instead of about $10^{-10}$ m.
- *Effect on the rate.* The nuclei must tunnel through the remaining barrier. From separation $R$ at negligible energy, with nuclear reduced mass $M_N$, the probability is roughly
$$\exp\Big[-\frac2\hbar\int_0^R\sqrt{2M_N\tfrac{e^2}{4\pi\varepsilon_0}\big(\tfrac1r-\tfrac1R\big)}\,dr\Big]=\exp\Big[-\frac{\pi}{\hbar}\sqrt{\frac{2M_Ne^2R}{4\pi\varepsilon_0}}\Big].$$
The exponent goes as $\sqrt R$, so it falls by a factor of about 14. For two protons at the H$_2$ separation 0.74 Å the factor is about $10^{-69}$; at 1/186 of this it is about $10^{-5}$. (An order-of-magnitude guide only.)

So fusion is enormously more likely in muonic hydrogen than in ordinary hydrogen, and it can happen without the very high temperatures normally needed to push nuclei together: in principle even at room temperature ("cold" fusion). For a given isotope pair the energy released per fusion is essentially unchanged; what changes is the rate.

**Muon-catalysed fusion (optional remark).** After a fusion the muon is usually freed and can bind another pair, so it acts as a catalyst; deuterium–tritium is the most favourable mixture (17.6 MeV per fusion), while p–p fusion itself remains very slow because it needs a weak interaction. The difficulties are that the muon lives only $2.2\times10^{-6}$ s, that in something under 1% of fusions it sticks to the helium nucleus produced and is lost, and that making a muon costs several GeV. The order of 100 fusions per muon yields about 2 GeV, so there is no net power so far. (These last figures are recalled, not derived.)

## Final results
- $r_1\propto1/\text{mass}$: muonic radius $\approx r_1^{(e)}/207\approx2.6\times10^{-13}$ m (fixed proton); with reduced mass, smaller by 186, $\approx2.8\times10^{-13}$ m.
- Nuclei can get about 200 times closer, so the fusion rate is hugely increased and high temperature is not needed.

## Statement remark
The proton is tacitly treated as fixed if "207" is quoted; since $207m_e\approx m_p/9$ the recoil correction is about 10%.

Confidence: high (figures in the muon-catalysis remark: medium).

## Check output (`IB_quantum-mechanics_sheet-1_q04_check.py`)
```
a0=5.2918e-11 m; fixed-proton muonic a=2.5564e-13 m, ratio 207.00
reduced mass: e 5.2947e-11 m, mu 2.8446e-13 m, ratio 186.13; E1(mu)=-2531.0 eV
numerical <r>/1.5 and most probable r (units a0): e (1.0005449917815827, 1.000449977501125) mu (0.00537553691322746, 0.005378763319898521) ratio 186.12931283562853
p-p ordinary H2, 0.74 A: 2G=159.2, exp(-2G)=1e-69
p-p muonic, 0.74 A/186: 2G=11.7, exp(-2G)=1e-5
d-t ordinary H2, 0.74 A: 2G=246.6, exp(-2G)=1e-107
d-t muonic, 0.74 A/186: 2G=18.1, exp(-2G)=1e-8
```
