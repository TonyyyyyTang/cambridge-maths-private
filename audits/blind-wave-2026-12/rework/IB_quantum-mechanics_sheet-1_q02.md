# IB/quantum-mechanics/sheet-1/q02: blind solution

**Energy per photon.** $E=h\nu=\dfrac{hc}{\lambda}=\dfrac{(6.63\times10^{-34})(3.00\times10^8)}{5\times10^{-7}}\approx4.0\times10^{-19}$ J ($\approx2.5$ eV).

**Photon flux.** $\dfrac{10^{-10}}{4.0\times10^{-19}}\approx2.5\times10^{8}\ \mathrm{m^{-2}\,s^{-1}}$.

**Area of the pupil.** The statement gives no area, so it must be estimated. A faint star is seen with a dark-adapted eye, whose pupil has diameter about 6 mm (range 5–8 mm): $A\approx\pi(3\times10^{-3})^2\approx3\times10^{-5}\ \mathrm{m^2}$.

**Number per second.**
$$N=\frac{\text{flux}\times A\,\lambda}{hc}\approx2.5\times10^8\times3\times10^{-5}\approx7\times10^{3}\sim10^4\ \text{photons per second}.$$
Pupil diameters of 5–8 mm give $5\times10^3$ to $1.3\times10^4$, so the estimate is reliable as an order of magnitude. A 2 mm daylight pupil would give about $8\times10^2$.

## Final results
- $E_\gamma\approx4.0\times10^{-19}$ J; flux $\approx2.5\times10^8$ photons m$^{-2}$ s$^{-1}$
- $N\approx7\times10^3$, i.e. of order $10^4$ photons per second (assumed pupil diameter 6 mm)

Confidence: high for the photon flux; the final figure is an order of magnitude because the pupil size is assumed.

## Check output (IB_quantum-mechanics_sheet-1_q02_check.py)
```
photon energy 3.972891714297857e-19 J = 2.479683968664005 eV; photon flux 251705828.3771355 /m^2/s
pupil diameter 2 mm: area 3.141592653589793e-06 m^2, photons/s 790.7571812953421
pupil diameter 5 mm: area 1.9634954084936207e-05 m^2, photons/s 4942.2323830958885
pupil diameter 6 mm: area 2.8274333882308137e-05 m^2, photons/s 7116.814631658079
pupil diameter 7 mm: area 3.848451000647497e-05 m^2, photons/s 9686.775470867942
pupil diameter 8 mm: area 5.0265482457436686e-05 m^2, photons/s 12652.114900725473
OK
```
