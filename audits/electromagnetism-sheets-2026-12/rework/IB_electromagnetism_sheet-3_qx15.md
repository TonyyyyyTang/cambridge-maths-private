Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-3/qx15 (2003-04 sheet 3, page 2, question 8)

## Transcription
transcription: ok. Compared word for word with the rendered page 2 (150 dpi): every formula, bracket, condition and the final relation agree. The sheet head (page 1) prints no conventions. No sketch is requested.

## Solution
**Maxwell in vacuum** (rho = 0, J = 0):
div E = 0, div B = 0, curl E = -dB/dt, curl B = mu0 eps0 dE/dt, with c^2 = 1/(mu0 eps0).

**Wave equation.** For a C^2 field, (curl curl F)_i = eps_ijk eps_klm d_j d_l F_m = d_i d_j F_j - d_j d_j F_i, so curl curl F = grad div F - lap F with lap acting on each cartesian component.
- curl of Faraday: -lap E = -d/dt(curl B) = -(1/c^2) E_tt.
- curl of Ampere-Maxwell: -lap B = (1/c^2) d/dt(curl E) = -(1/c^2) B_tt.
Cartesian basis vectors are constant, so every component f satisfies lap f = f_tt/c^2.

**Boundary conditions.** Inside a perfect conductor E = 0 (finite current), hence dB/dt = 0 and the wave part of B is 0. Tangential E and normal B are continuous across the surface, so just outside n x E = 0 and n.B = 0. The other two components are not constrained: they fix the surface charge n.E = sigma/eps0 and surface current n x B = mu0 K.

**Verification.** Put q = n pi/b, s = sin qy, C = cos qy, phi = kz - wt. The unlisted components E_y, E_z, B_x are zero.
- div E = d_x E_x = 0.
- div B = kAqC sin phi - qAkC sin phi = 0.
- curl E = (0, d_z E_x, -d_y E_x) = (0, wkA s cos phi, -wqA C sin phi); dB/dt = (0, -wkA s cos phi, +wqA C sin phi). Sum is 0.
- curl B: the y and z components vanish (B_x = 0, no x dependence). x component: d_y B_z - d_z B_y = -(q^2 + k^2) A s cos phi. Also (1/c^2) d_t E_x = -(w^2/c^2) A s cos phi. Equal for all y, z, t (n != 0, A != 0) if and only if

  w^2/c^2 = k^2 + n^2 pi^2/b^2.   (*)

- Boundary: normals are +-y-hat. Tangential E is (E_x, E_z) = (E_x, 0), normal B is B_y; both are proportional to sin(n pi y/b), which is 0 at y = 0 and at y = b as n is an integer. So all conditions hold. (E_y = 0: no surface charge. Surface current K = +-B_z/mu0 x-hat is what the walls supply.)

The fields depend on z, t through kz - wt, so for k, w > 0 the pattern travels in +z at speed w/k; the mean Poynting vector is w k A^2 s^2/(2 mu0) z-hat, along Oz. For n = 0 every component vanishes, so n is non-zero; n -> -n only changes the sign of A. Real k > 0 needs w > |n| pi c/b (cut-off).

**Wavelength.** lambda = 2 pi/k. Without plates a plane wave with frequency w has wavenumber w/c, so lambda_inf = 2 pi c/w. Divide (*) by 4 pi^2: 1/lambda_inf^2 = 1/lambda^2 + n^2/(4b^2), i.e. 1/lambda^2 = 1/lambda_inf^2 - n^2/(4b^2). QED

## Final answers
- Boundary conditions: tangential E = 0, normal B = 0.
- The fields are a solution exactly when w^2 = c^2(k^2 + n^2 pi^2/b^2), n != 0.
- 1/lambda^2 = 1/lambda_inf^2 - n^2/(4b^2).

## Check output
```
div E = div B = 0, Faraday: identically; Ampere-Maxwell residual = -A*(b**2*c**2*k**2 - b**2*omega**2 + pi**2*c**2*n**2)*sin(pi*n*y/b)*cos(k*z - omega*t)/(b**2*c**2)
wave equation for each component given omega^2/c^2 = k^2 + n^2 pi^2/b^2: ok
E_x = B_y = 0 on y=0,b: ok; n=0 fields: Matrix([[0, 0, 0]]) Matrix([[0, 0, 0]])
wavelength relation: ok
time-averaged Poynting vector: [0, 0, A**2*k*omega*sin(pi*n*y/b)**2/(2*mu_0)]
curl curl identity: ok
```

## Confidence
Very high; all results are exact and symbolically verified.
