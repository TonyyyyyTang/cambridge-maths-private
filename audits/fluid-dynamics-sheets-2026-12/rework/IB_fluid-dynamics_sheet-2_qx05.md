Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-24).

# IB/fluid-dynamics/sheet-2/qx05 (original question 5, page 1)

transcription: ok (compared word for word with the 150 dpi render of page 1; no conventions are printed at the head of the sheet).

## Solution

**Problem.** Take y=0 at the lower boundary, y=h at the upper. The flow (u(y,t),0) is parallel, so incompressibility holds and u.grad u = 0. There is no body force along the flow and no applied pressure gradient (fluid at rest initially, layer driven only by the plate). The x-momentum equation is

  u_t = nu u_yy, 0<y<h, t>0, nu = mu/rho,

with u(y,0)=0 for 0<y<=h (initial condition), u(0,t)=U and u(h,t)=0 for t>0 (no slip).

**Steady flow.** u''=0 with u(0)=U, u(h)=0: u_inf = U(1-y/h).

**Transient.** With u = u_inf - uhat: uhat_t = nu uhat_yy, uhat(0,t)=uhat(h,t)=0, uhat(y,0)=U(1-y/h).
Put uhat = Y(y)T(t): T'/(nu T) = Y''/Y = -lambda, a constant. Y(0)=Y(h)=0. If Y''=-lambda Y then lambda int Y^2 = int Y'^2 > 0 for Y nonzero (integrating by parts; Y'=0 would force Y=0), so lambda>0, Y = sin(sqrt(lambda) y), and Y(h)=0 gives lambda = n^2 pi^2/h^2, n>=1. T = exp(-n^2 pi^2 nu t/h^2). Superpose:

  uhat = sum b_n sin(n pi y/h) exp(-n^2 pi^2 nu t/h^2),
  b_n = (2/h) int_0^h U(1-y/h) sin(n pi y/h) dy
      = (2U/h) { [-(1-y/h)(h/n pi) cos(n pi y/h)]_0^h - (1/(n pi)) int_0^h cos(n pi y/h) dy } = (2U/h)(h/(n pi)) = 2U/(n pi).

So uhat = (2U/pi) sum_{n>=1} (1/n) sin(n pi y/h) exp(-n^2 pi^2 nu t/h^2).
For t>=t0>0 this and all termwise derivatives converge uniformly (Weierstrass M-test, the exponential beats any power of n), so it satisfies the PDE and boundary conditions; at t=0 it is the sine series of U(1-y/h), converging to it for 0<y<=h.

**Shear stress on y=0.** The normal pointing from the boundary into the fluid is +y, so the fluid exerts tau = mu u_y at y=0. Termwise differentiation is allowed for t>0:

  tau(t) = -mu U/h - (2 mu U/h) sum exp(-n^2 pi^2 nu t/h^2) = -(mu U/h)[1 + 2 S(t)], S = sum_{n>=1} exp(-n^2 s), s = pi^2 nu t/h^2.

- t -> 0+: for every N, S >= sum_{n<=N} exp(-n^2 s) -> N, so liminf S >= N for all N; S -> infinity and tau -> -infinity. (More precisely, by comparing with the integral, S ~ (1/2)sqrt(pi/s), so tau ~ -mu U/sqrt(pi nu t).)
- t>0: n^2>=n gives 0 < S <= e^{-s}/(1-e^{-s}) < infinity, so tau is finite.
- t -> infinity: the same bound tends to 0, so tau -> -mu U/h.

## Final answers
u_t=nu u_yy; u(y,0)=0; u(0,t)=U, u(h,t)=0; u_inf=U(1-y/h); uhat=(2U/pi) sum (1/n) sin(n pi y/h) exp(-n^2 pi^2 nu t/h^2); tau=-(mu U/h)[1+2 sum exp(-n^2 pi^2 nu t/h^2)], -> -infinity as t->0+, finite for t>0, -> -mu U/h.

## Check output
```
steady flow: ok
Fourier coefficient b_n = 2*U/(pi*n)
each mode solves the problem; its stress contribution = -2*U*mu*exp(-pi**2*n**2*nu*t/h**2)/h
t=0.01: max|series-PDE|=8.5e-06, wall stress series -5.641896, PDE -5.642557
t=0.05: max|series-PDE|=1.7e-06, wall stress series -2.523133, PDE -2.523192
t=0.2: max|series-PDE|=4.5e-07, wall stress series -1.278567, PDE -1.278574
t=1.0: max|series-PDE|=6.1e-09, wall stress series -1.000103, PDE -1.000103
t=0.01: |stress| = 5.641896, 1/sqrt(pi t) = 5.641896
t=0.0001: |stress| = 56.418958, 1/sqrt(pi t) = 56.418958
t=1e-06: |stress| = 564.189584, 1/sqrt(pi t) = 564.189584
t=3: |stress| - 1 = 2.76667577736589e-13
ALL CHECKS PASSED
```

Confidence: high.
