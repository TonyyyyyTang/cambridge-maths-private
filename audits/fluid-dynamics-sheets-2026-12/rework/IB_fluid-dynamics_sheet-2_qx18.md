Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/fluid-dynamics/sheet-2/qx18 (Hinch sheet 2, 2005, Q7)

## Transcription
Page 2 of the archived PDF rendered at 150 dpi and compared word for word (page 1 read for the sheet header). `transcription: ok`. No conventions are printed at the head of the sheet.

## Solution
**Irrotationality.** Treat the water as inviscid with constant density. It starts from rest, so by Kelvin's theorem (gravity conservative) the flow stays irrotational: u = grad(phi). Integrating rho(u_t + grad(u^2/2)) = -grad(p + rho g z), using omega = 0:

  phi_t + u^2/2 + p/rho + g z = F(t), the same F(t) at every point of the water at a given instant.

**Flow in the tube.** The tube is long, thin and of uniform cross-section A. Mass conservation makes the mean axial velocity independent of x at each instant, and the smooth thin tube makes it nearly uniform across the section: u = U(t). Hence phi = U(t) x + phi_0(t) for 0 <= x <= L, and phi(exit) - phi(orifice) = U L.

**Flow in the vessel.** Seen from outside the orifice region the flow is a sink of flux UA, so |phi - const| is of order UA/r at distance r. With tube diameter d this is at most of order U d near the orifice and much less at the free surface. So phi(orifice) - phi(surface) = O(U d), negligible against U L because d << L. The speed at the free surface is of order U A/S, with S the area of the surface, so its square is negligible against U^2.

**Bernoulli between the free surface (z = h) and the tube exit (z = 0).** Both are at atmospheric pressure p_a: the surface is open, and the jet leaves with parallel streamlines so its pressure is that of the air. (Height differences across the tube are O(d) << h.) Therefore

  phi_t(surface) + p_a/rho + g h = phi_t(exit) + U^2/2 + p_a/rho,

and phi_t(exit) - phi_t(surface) = L dU/dt approximately, giving

  L dU/dt + U^2/2 = g h, with U(0) = 0.

U(0) = 0: the acceleration after the plug is removed is finite (gh/L), so the velocity is continuous.

**Solution.** Put c = sqrt(2gh). Then 2L dU/dt = c^2 - U^2. While U < c,

  t = 2L * integral_0^U dV/(c^2 - V^2) = (2L/c) artanh(U/c),

so U = c tanh(ct/2L) = sqrt(2gh) tanh(t sqrt(2gh)/(2L)). This stays below c for all t, so the separation is valid throughout.

**Time.** As t -> infinity, U -> c. U/c = (e^2-1)/(e^2+1) = tanh 1 = 0.7616 iff ct/2L = 1 (tanh is strictly increasing), i.e. t = 2L/sqrt(2gh).

**Numbers.** L = 9 m, h = 1.8 m, g = 9.81 m s^-2: sqrt(2gh) = 5.94 m/s and t = 18/5.94 = 3.03 s, about 3 seconds (exactly 3 s with g = 10).

**Neglecting changes in h.** In time T = 2L/c the volume leaving is at most c T A = 2LA, so h falls by at most 2LA/S, small if the vessel is wide enough that LA << hS.

## Final answers
L U' + U^2/2 = gh; U = sqrt(2gh) tanh(t sqrt(2gh)/2L); T = 2L/sqrt(2gh) = 3.03 s.

## Check output
```
ODE, U(0)=0, initial acceleration gh/L: ok
tanh 1 = (e^2-1)/(e^2+1) = 0.76159416
g = 9.8  c = 5.9397 m/s, T = 2L/c = 3.0305 s
g = 9.81  c = 5.9427 m/s, T = 2L/c = 3.0289 s
g = 10.0  c = 6.0000 m/s, T = 2L/c = 3.0000 s
numerical time to reach 0.7616 c: 3.028913
with falling level, surface speed and entry length ~a: 3.0374 s
ALL OK
```

## Confidence
High. The only approximations are the ones the question invites (d << L, constant h, inviscid flow); the check with a falling level and an entry-length correction changes T by under 1%.
