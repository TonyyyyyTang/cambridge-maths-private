Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-2/qx19

## Transcription
transcription: ok. Compared with page 2 (question 8) of the archived sheet at 150 dpi: all words and symbols match, including the bold B(r), bold r and (1/2) mu_0 J^2. No printed conventions at the head of the sheet (page 1).

## Statements
Surface with unit normal n from side 1 to side 2, surface current density J (current per unit length):

    n.(B2 - B1) = 0,    n x (B2 - B1) = mu_0 J.

Force per unit area: F = J x (B1 + B2)/2, the average of the fields on the two sides.

(Origin. Pillbox with div B = 0 gives the first; a small loop across the surface with curl B = mu_0 j gives the second. The average: spread the current over 0<x<d with density j(x). On the scale d the layer is flat, and curl B = mu_0 j integrates to B(x) = B1 + (jump) times the fraction of current passed, u(x), going from 0 to 1. So the force is int j x B dx = J x int_0^1 (B1 + u(B2-B1)) du = J x (B1+B2)/2, for any profile with fixed direction.)

## Field
Cylindrical polars (r, phi, z), axis along z, surface current J e_phi at r=a, idealised as infinitely long. Symmetry under z-translation and rotation: components depend on r only.

- B_r: flux through a coaxial cylinder of radius r, length L (end contributions cancel) is 2 pi r L B_r = 0, so B_r = 0. 
- B_phi: Ampere on a circle of radius r in a plane z=const; no current has a z component, so 2 pi r B_phi = 0.
- B_z: a rectangle in an (r,z) plane not crossing r=a encloses no current, so B_z is constant in r<a and constant in r>a. The field tends to zero far from the cylinder, so the outside constant is 0. (Checked directly from Biot-Savart for the infinite cylinder: B_z(r) = (mu_0 J/2 pi) int_0^{2pi} (a^2 - a r cos p)/(a^2 + r^2 - 2 a r cos p) dp, which is mu_0 J for r<a and 0 for r>a.)
- Jump: n = e_r, side 1 inside. e_r x (0 - B_in e_z) = B_in e_phi = mu_0 J e_phi, so B_in = mu_0 J.

    B = mu_0 J e_z (r<a),   B = 0 (r>a).

Normal component: 0 on both sides, continuous.

## Force
F = J e_phi x (1/2)(mu_0 J + 0) e_z = (1/2) mu_0 J^2 e_r, since e_phi x e_z = e_r. Outward for either sign of J. 

## Final answers
B = mu_0 J e_z inside, 0 outside; F = (1/2) mu_0 J^2 e_r per unit area.

## Check output
```
Biot-Savart Bz(0.00)=1.000000000 expected 1
Biot-Savart Bz(0.40)=1.000000000 expected 1
Biot-Savart Bz(1.00)=1.000000000 expected 1
Biot-Savart Bz(1.25)=1.000000000 expected 1
Biot-Savart Bz(1.35)=-0.000000000 expected 0
Biot-Savart Bz(2.00)=0.000000000 expected 0
Biot-Savart Bz(7.00)=0.000000000 expected 0
half-length 10 Bz(0.5)=0.991686 Bz(3)=-0.007357
half-length 40 Bz(0.5)=0.999472 Bz(3)=-0.000523
half-length 160 Bz(0.5)=0.999967 Bz(3)=-0.000033
surface value 0.500000 (mean = 1/2)
shell profiles: force/area = mu0 J^2/2
ALL PASS
```

## Confidence
Very high.
