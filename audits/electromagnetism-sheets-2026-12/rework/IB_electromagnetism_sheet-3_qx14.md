Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-3/qx14

**Transcription: ok.** Compared word for word with question 7, page 2 of the Lent 2004 sheet 3 PDF (150 dpi render). No conventions are printed at the head of page 1.

## Solution

Take vacuum between the planes, ω>0 (a time-independent field is not a wave), and
E = Re[E(z)e^{-iωt}], B = Re[B(z)e^{-iωt}] with complex amplitudes; "can exist" means not identically zero. Let k = ω/c.

**Boundary conditions.** E = 0 inside a perfect conductor and tangential E is continuous, so E_x = E_y = 0 at z=0,a. Also normal B: B_z = 0 there (the oscillating B vanishes inside, as curl E = iωB).

**Only if.**
- z-components of curl B = c^{-2}∂_tE and curl E = -∂_tB, with no x,y dependence: -iωE_z/c² = 0 and iωB_z = 0. So E_z = B_z = 0 (transverse).
- For E_x, E_y the wave equation (from Maxwell: ∇²E = c^{-2}∂_t²E) gives E'' + k²E = 0, so E = P cos kz + S sin kz with constant complex vectors P, S ⟂ e_z. Equivalently, two plane waves travelling in ±z.
- E(0)=0 gives P=0. E(a)=0 gives S sin ka = 0.
- If S=0 then E≡0 and iωB = curl E = 0, so B≡0: no field. So S≠0, sin ka = 0, ka = nπ; since k>0, a>0, n = 1,2,3,... and ω = nπc/a.

**If.** Let ω = nπc/a, k = nπ/a, C≠0 real:
E = C sin(kz) cos(ωt) e_x, B = -(C/c) cos(kz) sin(ωt) e_y.
- div E = div B = 0 (transverse, functions of z).
- curl E = ∂_zE_x e_y = kC cos kz cos ωt e_y; -∂_tB = (Cω/c) cos kz cos ωt e_y. Equal, as k=ω/c.
- curl B = -∂_zB_y e_x = -(Ck/c) sin kz sin ωt e_x; c^{-2}∂_tE = -(Cω/c²) sin kz sin ωt e_x. Equal.
- E_x = 0 at z=0 and z=a (sin nπ=0); B_z=0. The jump in tangential B is carried by surface currents.
- E_x = (C/2)[sin(kz-ωt) + sin(kz+ωt)]: a sum of two plane waves independent of x,y. ∎

n=0 is excluded: ω=0 would be static (e.g. uniform E_z), not a wave.

## Final answers
Non-trivial fields exist iff **ω = nπc/a, n=1,2,3,...**; mode E ∝ sin(nπz/a), B ∝ cos(nπz/a), both transverse.

## Check output
```
boundary determinant = sin(omega a/c): ok
Maxwell equations and boundary conditions for every n: ok
sum of two opposite plane waves: ok
omega a/(pi c) = [1. 2. 3. 4. 5. 6.]
all passed
```
Confidence: very high.
