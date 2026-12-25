# IB/fluid-dynamics/sheet-1/qx14 — blind rework

The original page (sheet 1, page 2, question 14*) agrees with the packet. The sheet says to treat water as incompressible and inviscid.

## Solution

```
 surface z=0  ______            ______
 slow V  -->        |  barge   |            (frame of the barge, flow steady)
                    |          | draught d
                    |__________|
 V ->               U  --->  --->           thin gap of depth e
 ======================================= canal bed
```

**At rest.** Let the draught be d0, the bottom area A and the weight W. The pressure on the flat bottom is hydrostatic, p = p_a + ρ g d0, and the net upward force is (p − p_a)A, so W = ρ g d0 A (Archimedes).

**Moving.** Use the frame of the barge, in which the flow is steady. Water far ahead approaches at the small speed V of the barge. If the canal depth is H and the gap is e, mass conservation gives VH = Ue, so e << H gives V << U. The barge is long, so the flow under nearly all of the bottom is uniform with speed U, and end effects are neglected.

The surface streamline ahead is at z = 0 with p = p_a and speed V. The oncoming stream is uniform, with hydrostatic pressure, so the Bernoulli quantity is the same on every streamline. For a point just under the bottom, at z = −d,

  p_a + ½ρV² = p + ½ρU² − ρ g d,

  p = p_a + ρ g d − ½ρ(U² − V²) ≈ p_a + ρ g d − ½ρU².

The pressures on the sides are horizontal, so vertical equilibrium is (p − p_a)A = W = ρ g d0 A. Hence

  ρ g d − ½ρU² = ρ g d0,  so  **d − d0 = U²/(2g)**.

The result does not depend on the weight, length or width of the barge, or on ρ. For U = 5 m/s and g = 9.81 m/s²,

  d − d0 = 25/19.62 ≈ **1.27 m** (1.25 m with g = 10).

**Remarks.**
- Keeping V replaces U² by U² − V². The relative change V²/U² = (e/H)² is negligible.
- The distinction between speed relative to the barge and speed relative to the bed is of the same small order, V/U.
- The sinkage is measured from the undisturbed level ahead. Viscosity in the gap and losses at the stern are neglected, so this is an estimate. The canal must be deep enough for the barge to sink this far without grounding.

## Final results
- Pressure under the bottom: p = p_a + ρ g d − ½ρU².
- Extra draught: U²/(2g) ≈ 1.27 m, about 1.3 m.

## Check output
```
U^2/2g = 1.27420998980632  with g=10: 1.25
d0=1.0 V=0.05: sinkage=1.2741 m, canal depth=2.297 m, gap=0.023 m
d0=1.0 V=0.3: sinkage=1.2696 m, canal depth=2.414 m, gap=0.145 m
d0=2.0 V=0.1: sinkage=1.2737 m, canal depth=3.341 m, gap=0.067 m
ALL OK
```

## Confidence
High for U²/(2g) ≈ 1.27 m as the intended estimate.
