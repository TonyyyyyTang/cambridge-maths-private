# IB Electromagnetism: whole-course audit, 2026-12-22

Claude Opus 5.6 auditing Codex (GPT) solutions, blind. Seed 20261206, 24 of 115 units.

| Measure | Rate |
|---|---|
| Substantive errors | 0/24 |
| Transcription errors | 0/24 |
| Minor issues | 8/24 |
| Of these, a step the question asks for is not carried out | 4/24 |

No full-course review is triggered. Repairs are pending; `report.yaml` has a drop-in fix for each question below.

## Questions to repair

- `IB/2005/P2/q17H` (requested step missing): All results are right (field equations, flux, force and its sign, equation of motion, terminal speed, energy balance, limit R -> 0). Two things the question asks for in the first paragraph are stated and not carried out. 1. "Show that this satisfies the expected equations". The solution says only "The field is $b(x,y,-2z)$ so its divergence and curl vanish, as required in current-free magnetostatics." No derivative i
- `IB/2010/P3/q17C` (requested step missing): All formulae and results are right: gamma^2 = omega^2/c^2 - k^2, the TM form with psi = 0 on the wall, the TE form b_perp = grad chi, b_z = -i gamma^2 chi/k, e_perp = -(omega/k) z^ x grad chi with d chi/dn = 0. Checked by hand and by substituting explicit product modes into all Maxwell components.
- `IB/2020/P1/q16D` (requested step missing): All results are right, including the treatment of the printed prefactor. The printed 1/(8 pi epsilon_0) is half the true interaction energy; a high-precision four-charge Coulomb sum divided by the 1/(4 pi epsilon_0) expression tends to 1. The stored solution says this correctly, explains the half share, and gives the neighbour energy both ways (-6k p^2/a^3 and -3k p^2/a^3). The gap is in the "show that" for the energ
- `IB/methods/sheet-3/qx12` (requested step missing): The question is a verification, and its one non-routine step is that the A-terms combine into v x B. The solution only narrates this: "Contracting the two alternating tensors in $\mathbf v\times(\nabla\times\mathbf A)$ gives exactly the last term in brackets." The contraction is never written and the identity is not even displayed as an equation. The statement is true (checked symbolically): [v x (curl A)]_i = v_j(d_
- `IB/2012/P3/q17B`: All results are right: wave equation, div E = 0, E_t = 0 at the walls, omega = (pi c/a) sqrt(l^2+m^2+n^2), l f0 + m g0 + n h0 = 0 (each recomputed symbolically). One small gap, in the requested proof that E_t is continuous. solution.tex says: "As its thickness tends to zero the time derivative of the magnetic flux tends to zero for bounded field derivatives, so the long-side electric circulations cancel." The loop in
- `IB/2015/P2/q6A`: All results are right (velocity, limit c, |x(t)|, small-time limit; recomputed symbolically) and the sketch is correct. One stated reason is not a valid one, in the requested comment on t -> infinity: "Its scaled slope $(1+s^2)^{-3/2}$ decreases for $s>0$, so the speed approaches $c$ from below and never reaches it at finite time." A positive decreasing slope shows only that the graph is increasing and concave. It im
- `IB/2016/P2/q6D`: All fields in (a), (b) and (c) are right. One gap in (b), inherited by (c): "Use the cylindrically symmetric field of the longitudinal shell currents with no external applied field. A circular contour of radius r ... gives 2 pi r B_theta = mu_0 I_enc. ... Thus B is zero in the first region, mu_0 I e_theta/(2 pi r) in the second, ...". The circular contour determines only B_theta, and only once B_theta is known to be 
- `IB/2019/P4/q7A`: All results are right (constraint, dispersion relation, B_0, the real fields, the Poynting vector and its meaning). There is one small gap in the existence argument the question asks for. "the divergence conditions require k.E_0 = k.B_0 = 0. Faraday gives omega B_0 = k x E_0. ... Thus omega^2 = c^2|k|^2, and any transverse E_0 gives a solution with B_0 = (k x E_0)/omega." The equations are used as necessary condition
