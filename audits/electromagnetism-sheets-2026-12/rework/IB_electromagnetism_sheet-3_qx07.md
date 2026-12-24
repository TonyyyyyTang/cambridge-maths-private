Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-3/qx07

**transcription: ok** (compared word for word with PDF page 2 at 150 dpi; page 1 carries no conventions at its head).

## Solution

**Axes.** Since E^2 - c^2 B^2 != 0, E and B are not both zero. As E.B = 0 there are orthonormal vectors e_y, e_z with
E = E e_y, B = B e_z, E, B >= 0 (E = |E|, B = |B|): if both are non-zero take their unit vectors, which are orthogonal;
if one vanishes take e_y (or e_z) along the other and any unit vector perpendicular to it as the remaining one.
Put e_x = e_y x e_z, so the axes are right-handed. Rotating axes is a change of inertial frame, so nothing is lost.
E^2 != c^2B^2 says E != cB.

**Boost.** With F^{0i} = E_i/c, F^{12} = B_z etc., F' = L F L^T, where L is the boost of speed v along x
(gamma = (1-v^2/c^2)^{-1/2}, |v| < c). In general this gives
E'_x = E_x, E'_y = gamma(E_y - vB_z), E'_z = gamma(E_z + vB_y);
B'_x = B_x, B'_y = gamma(B_y + vE_z/c^2), B'_z = gamma(B_z - vE_y/c^2).
E.g. F'^{02} = L^0_0 F^{02} + L^0_1 F^{12} = gamma(E_y/c - (v/c)B_z), F'^{12} = L^1_0F^{02} + L^1_1F^{12} = gamma(B_z - vE_y/c^2).
Here only E_y = E and B_z = B are non-zero, so only E'_y = gamma(E - vB) and B'_z = gamma(B - vE/c^2) can be non-zero.

**Case E > cB.** (So E > 0.) v = c^2B/E satisfies 0 <= v < c. Then B' = 0 and
E'_y = gamma E(1 - c^2B^2/E^2) = E/gamma = sqrt(E^2 - c^2B^2) != 0.

**Case E < cB.** (So B > 0.) v = E/B satisfies 0 <= v < c. Then E' = 0 and
B'_z = gamma B(1 - E^2/(c^2B^2)) = B/gamma = sqrt(B^2 - E^2/c^2) != 0.

The fields are constant, hence have these values at every event of the new frame: the field vanishes everywhere, not at one point.

**Not both.** E^2 - c^2B^2 = -(c^2/2)F_{mu nu}F^{mu nu} is Lorentz invariant and non-zero, so no inertial frame has E = B = 0.
It also shows which alternative occurs: a frame with B = 0 needs E^2 - c^2B^2 > 0, a frame with E = 0 needs it < 0; so for given
fields exactly one of the two kinds of frame exists. (If one field is zero to begin with, v = 0.)

## Final answers
- E^2 > c^2B^2: v = c^2B/E along E x B, B' = 0, |E'| = sqrt(E^2 - c^2B^2).
- E^2 < c^2B^2: v = E/B along E x B, E' = 0, |B'| = sqrt(B^2 - E^2/c^2).
- Never both zero, by the invariant.

## Check output
```
boost formulae ok
invariants ok (x-boost)
case A ok: v = b*c**2/e  surviving field = sqrt(-b**2*c**2 + e**2)
case B ok: v = e/b  surviving field = sqrt(b**2 - e**2/c**2)
```
Confidence: very high.
