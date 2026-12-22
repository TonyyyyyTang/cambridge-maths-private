Blind audit rework from the packet only (Claude Opus 5.6 subagent, 2026-12-22).

# IB/quantum-mechanics/sheet-1/q01

Transcription: compared with page 1 of the archived PDF; ok. (The sheet header says physical constants are in the supplementary notes; I used $c=3.0\times10^8\ \mathrm{m\,s^{-1}}$ and $1\ \mathrm{eV}=1.602\times10^{-19}\ \mathrm J$.)

## Solution

Einstein: light of frequency $\nu=c/\lambda$ consists of photons of energy $h\nu$. One electron absorbs one photon, spends at least $W$ escaping from the surface, and leaves with (maximum) kinetic energy
$$K=\frac{hc}\lambda-W .$$
I take the quoted kinetic energies to be these maximum values.

Subtracting the two measurements eliminates $W$:
$$K_1-K_2=hc\left(\frac1{\lambda_1}-\frac1{\lambda_2}\right),\qquad \frac1{\lambda_1}-\frac1{\lambda_2}=\left(\tfrac{10}3-2\right)\times10^6=\tfrac43\times10^6\ \mathrm{m^{-1}} .$$
Hence
$$hc=\frac{1.6\ \mathrm{eV}}{\frac43\times10^6\ \mathrm{m^{-1}}}=1.2\times10^{-6}\ \mathrm{eV\,m},\qquad
h=\frac{1.2\times10^{-6}}{3.0\times10^8}=4.0\times10^{-15}\ \mathrm{eV\,s}\approx6.4\times10^{-34}\ \mathrm{J\,s}.$$
This is about 3% below the accepted $6.63\times10^{-34}\ \mathrm{J\,s}$, consistent with data given to one or two figures.

Then
$$W=\frac{hc}{\lambda_1}-K_1=4.0-2.1=1.9\ \mathrm{eV}\approx3.0\times10^{-19}\ \mathrm J,$$
and the second measurement agrees: $2.4-0.5=1.9\ \mathrm{eV}$. (Threshold wavelength $hc/W\approx6.3\times10^{-7}\ \mathrm m$, longer than both wavelengths used, as it must be.)

## Final answers
- $h\approx4.0\times10^{-15}\ \mathrm{eV\,s}\approx6.4\times10^{-34}\ \mathrm{J\,s}$ (equivalently $\hbar\approx1.0\times10^{-34}\ \mathrm{J\,s}$).
- $W\approx1.9\ \mathrm{eV}\approx3.0\times10^{-19}\ \mathrm J$.

## Check output
```
PASS h = 4.000e-15 eV s = 6.408e-34 J s; W = 1.900 eV = 3.044e-19 J
```

Confidence: high.

Exposure: none.
