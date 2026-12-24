Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-1/qx05

transcription: ok (packet compared word for word with question 5 on page 1; the sheet head carries no conventions).

## Solution

**Symmetry.** If a symmetry x -> Mx + c preserves the field, then E(Mx + c) = M E(x), since E is a (polar) vector field.

1. Translations in the xy-plane (M = I, c = (c1, c2, 0)): E(x + c) = E(x), so E depends on z only.
2. Rotation by pi about the z-axis, M = diag(-1, -1, 1): this fixes each point (0, 0, z), so E(0,0,z) = M E(0,0,z), giving E_x = -E_x and E_y = -E_y. Hence E_x = E_y = 0 on the z-axis and, by 1, everywhere. So E = (0, 0, E(z)).
3. Reflection in the xy-plane, M = diag(1, 1, -1): (0, 0, E(-z)) = M (0, 0, E(z)) = (0, 0, -E(z)). So E(z) = -E(-z).

**Gauss.** Fix z > 0. Take the cylinder with axis parallel to the z-axis, cross-section of area A, and flat ends at heights z and -z. E is parallel to the curved side, so that side has no flux. The top (normal +z) gives A E(z); the bottom (normal -z) gives -A E(-z) = A E(z). The enclosed charge is

Q = A int_{-z}^{z} rho_0 e^{-k|s|} ds = 2 A rho_0 int_0^z e^{-ks} ds = (2 A rho_0/k)(1 - e^{-kz}).

Gauss's law, 2 A E(z) = Q/eps_0, gives E(z) = (rho_0/(eps_0 k))(1 - e^{-kz}).

## Final answers

E = (0, 0, E(z)), E odd, and for z > 0 E(z) = (rho_0/(eps_0 k))(1 - e^{-kz}), as printed. E is continuous with E(0) = 0, and tends to rho_0/(eps_0 k), i.e. (total charge per unit area)/(2 eps_0).

## Check output

```
pillbox flux gives the printed E(z): ok
div E = rho/eps0 for z>0 and z<0, E continuous at 0: ok
rotation by pi alone forces Ex = Ey = 0: ok
superposition of charged sheets agrees numerically: ok
```

Confidence: very high.
