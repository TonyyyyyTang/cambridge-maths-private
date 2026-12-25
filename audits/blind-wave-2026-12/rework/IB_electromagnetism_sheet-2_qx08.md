# IB_electromagnetism_sheet-2_qx08 — blind solution

**Statement.** The original page reads the same as the packet: the bar's mass is `m` in the text and `M` in the displayed equation. They are the same quantity, so I put M = m. (Harmless misprint.)

**Set-up.** Fixed end of the circuit at x = 0, rails along e_x at y = 0 and y = L, bar at x(t) > 0, B = B(t) e_z. Take the sense of positive I to be anticlockwise seen from above (right-handed about e_z); then positive I flows in the bar along +e_y.

**Current.** Flux through the circuit, with normal e_z: Φ = B(t) L x(t) (field due to I neglected). Faraday's law for the moving circuit:

E = ∮(E + v×B)·dl = −dΦ/dt = −L d(Bx)/dt.

This includes both the induced field (−L x Ḃ) and the motional part (−B L ẋ). All the resistance is R, in the bar, so E = IR and

I(t) = −(L/R) d(Bx)/dt   (positive = anticlockwise from above).

For constant B > 0 and ẋ > 0 the current is clockwise, as Lenz's law requires.

**Force.** Each element of the bar carries I dy e_y, so

F = ∫₀ᴸ I dy e_y × B e_z = B I L e_x.

(Along the bar, the forces on the charges due to E and the lattice give no net force on the neutral bar; only the magnetic force acts horizontally.)

**Equation of motion.** Horizontal motion, no friction, weight balanced by the rails:

m ẍ = B I L = −(B L²/R) d(Bx)/dt, i.e. ẍ = −(B L²/(mR)) d(Bx)/dt. ∎

**Constant B.** Put k = B²L²/(mR). Then ẍ = −kẋ, so ẋ = v₀e^{−kt} and, for B ≠ 0,

x(t) = x₀ + (v₀/k)(1 − e^{−kt}) = x₀ + (mR v₀/(B²L²)) [1 − exp(−B²L² t/(mR))], x₀ = x(0), v₀ = ẋ(0).

For B = 0 it is x = x₀ + v₀t (the limit k → 0).

**Sketch, v₀ > 0.** Starts at (0, x₀) with slope v₀; strictly increasing (ẋ > 0) and concave (ẍ < 0); flattens exponentially on the time-scale 1/k = mR/(B²L²) to the horizontal asymptote x = x₀ + mR v₀/(B²L²), never reached. The tangent at t = 0 meets the asymptote at t = 1/k.

```
x_inf |- - - - - - - - - - - - - - -
      |            . - ' ' '
      |       . '
      |    .'
x0    |  /
      +----------------------------- t
```

Energy check: the heat ∫₀^∞ I²R dt equals ½ m v₀².

**Remark.** x₀ and v₀ are values once B is steady. If B were switched on abruptly from 0 at t = 0 with the bar at x₀, integrating the ODE over the jump gives a change of velocity −L²B²x₀/(2mR); v₀ is the velocity just after it.

## Final results
- I = −(L/R) d(Bx)/dt, anticlockwise seen from above.
- F = B I L e_x = −(BL²/R) d(Bx)/dt e_x.
- ẍ = −(BL²/(mR)) d(Bx)/dt, with M = m.
- Constant B: x = x₀ + (mRv₀/(B²L²))(1 − e^{−B²L²t/(mR)}); increasing, concave, tends to x₀ + mRv₀/(B²L²).

## Check output
```
emf, current, force: OK
constant-B solution, limit, energy: OK
switch-on velocity 0.4549552880821892 0.4549583333333334
```
Confidence: high.
