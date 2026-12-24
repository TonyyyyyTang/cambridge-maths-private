Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-2/qx16

## Transcription
transcription: ok. Compared with page 1 (question 1) of the archived sheet at 150 dpi: every word, symbol, `r=a,b, b>a` (twice), `a<r<b`, `V=IR` and the italic *i.e.* match. The sheet has no printed conventions at its head.

## Setup
Ohm's law j = sigma E; steady state: E = -grad(phi), div j = 0 (from charge conservation with d(rho)/dt = 0). sigma uniform, so sigma div E = 0 and Laplace phi = 0 in the gap. The electrodes are equipotentials. The current is to flow from r=a to r=b, so the inner one is at the higher potential: phi(a) - phi(b) = V. Fix the additive constant by phi(b) = 0. (Long cylinders: end effects ignored, so phi has no z dependence; the boundary data are axisymmetric, and the Dirichlet solution is unique, so phi = phi(r).)

## Cylinders
(1/r)(r phi')' = 0 gives phi = A log r + B. phi(b)=0: phi = A log(r/b). phi(a)=V: A = -V/log(b/a).

    phi(r) = V log(b/r)/log(b/a).

j_r = -sigma phi' = sigma V/(r log(b/a)). Through radius r, unit length, area 2 pi r:

    I = 2 pi sigma V/log(b/a)     (independent of r, as conservation requires)
    R = V/I = log(b/a)/(2 pi sigma).

R is the resistance of a unit length; a length L has R/L.

## Spheres
(1/r^2)(r^2 phi')' = 0 gives phi = A/r + B. phi(b)=0: phi = A(1/r - 1/b); phi(a)=V: A = V ab/(b-a).

    phi(r) = V (1/r - 1/b)/(1/a - 1/b) = V a(b-r)/(r(b-a)).

j_r = sigma V ab/((b-a) r^2); through the whole sphere, area 4 pi r^2:

    I = 4 pi sigma V ab/(b-a),    R = (b-a)/(4 pi sigma ab) = (1/a - 1/b)/(4 pi sigma).

Here I and R are totals, not per unit length.

## Final answers
Cylinder: phi = V log(b/r)/log(b/a) (+const), I = 2 pi sigma V/log(b/a), R = log(b/a)/(2 pi sigma).
Sphere: phi = V a(b-r)/(r(b-a)) (+const), I = 4 pi sigma V ab/(b-a), R = (b-a)/(4 pi sigma ab).

## Check output
```
cylinder I = 2*pi*V*sigma/log(b/a)  R ok; shell sum ok; heat ok; BVP err 3.3e-13
sphere I = -4*pi*V*a*b*sigma/(a - b)  R ok; shell sum ok; heat ok; BVP err 2.1e-13
1 1
ALL PASS
```

## Confidence
Very high (independent checks: thin-shell series resistance, Joule heating V^2/R, numerical BVP, thin-gap limit).
