Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

transcription: ok (compared word for word with question 6 on page 1 of the 2014-15 sheet 1).

Notation: R_- is read as (-inf, 0]; 0 must be omitted since a conformal map onto C\(-inf,0) would make that set, which is not open, an image of an open set. Assume 0 < alpha <= 2 pi. Conformal: analytic, one-to-one, derivative non-zero (the last follows from being one-to-one, and is also visible below).

## f1
The circles |z|=1 and |z+i|=sqrt2 meet at z = +-1. Put Z = (1+z)/(1-z) = (1-|z|^2+2iy)/|1-z|^2, a Mobius map with inverse z=(Z-1)/(Z+1).
 |z| < 1 iff Re Z > 0. |z+i|^2 > 2 iff 2y > 1-|z|^2 iff Im Z > Re Z.
So U1 maps one-to-one onto the sector pi/4 < arg Z < pi/2.
s = Z^4 maps this one-to-one onto pi < arg s < 2 pi, the lower half-plane (arguments multiply by 4, moduli are bijective on (0,inf)); derivative 4Z^3 != 0.
w = (s+i)/(s-i) maps Im s < 0 one-to-one onto |w| < 1, since |s-i|^2-|s+i|^2 = -4 Im s, and the pole s=i is outside.
 f1(z) = [(1+z)^4 + i(1-z)^4]/[(1+z)^4 - i(1-z)^4].

## f2
s = sinh(pi z/2). With pi z/2 = a+ib, a<0, |b|<pi/2: Re s = sinh a cos b < 0.
One-to-one: sinh p = sinh q gives p = q+2k pi i (then k=0 as |Im(p-q)| < pi) or p = -q+(2k+1) pi i (impossible, Re p, Re q both negative).
Onto Re s<0: E^2-2sE-1=0 has roots with product -1; if |E|=1 then s=(E-1/E)/2 is imaginary, excluded, so one root has |E|<1. p = Log E has Re p<0 and sinh(Re p) cos(Im p) = Re s < 0, so cos(Im p)>0, |Im p|<pi/2.
w = (1+s)/(1-s) maps Re s<0 onto |w|<1 (|1-s|^2-|1+s|^2 = -4 Re s).
 f2(z) = (1+sinh(pi z/2))/(1-sinh(pi z/2)).
(Equivalent elementary chain: e^{pi z/2} to the right half-disc, rotation, (1+t)/(1-t) to a quadrant, squaring, Cayley map.)

## g1
Z=(1+z)/(1-z) maps |z|<1 one-to-one onto Re Z>0, i.e. |arg Z|<pi/2; squaring doubles the argument, so maps that one-to-one onto |arg|<pi, which is C\(-inf,0].
 g1(z) = ((1+z)/(1-z))^2.

## g2
With log z = ln|z| + i arg z, 0<arg z<alpha, g2(z) = (1/alpha) log z has imaginary part arg z/alpha in (0,1), real part (1/alpha) ln|z| taking every real value; inverse e^{alpha w}. Single step, analytic with derivative 1/(alpha z).

## Sketches required
f1: crescent U1 with corners +-1 and angles pi/4; sector between arg pi/4 and pi/2; lower half-plane; disc.
f2: half-strip; (each intermediate region of the chosen chain); disc.
g1: disc; right half-plane; plane cut along the non-positive real axis.
g2: sector and strip (one function, or via log to a strip of width alpha then scaling).

## Final answers
f1, f2, g1, g2 as displayed; they are unique only up to automorphisms of the domains.

## Check output
```
arg of (1+z)/(1-z) at z=i(sqrt2-1), in units of pi: 0.25000000000000006
f1, f2, g1, g2: containment, inverse and boundary checks ok
```

Confidence: very high (99%).
