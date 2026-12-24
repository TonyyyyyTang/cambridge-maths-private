Blind audit rework (Claude Opus 5.6 fresh auditor subagent, 2026-12-23).

# IB/electromagnetism/sheet-3/qx09

**transcription: ok** (compared word for word with PDF page 2 at 150 dpi; page 1 carries no conventions at its head).

Convention needed: eta = diag(-1,1,1,1), x^0 = ct, F^{0i} = E_i/c, F^{ij} = eps_{ijk}B_k, j^mu = (rho c, J),
Maxwell: d_nu F^{mu nu} = mu0 j^mu, d_mu F_{nu rho} + d_nu F_{rho mu} + d_rho F_{mu nu} = 0.
(With eta of the opposite sign T_00 would be minus the energy density and the source term would change sign, so the printed signs fix this choice.)

## (a)
T^{mu nu} = d^mu Phi d^nu Phi - (1/2) eta^{mu nu} d_s Phi d^s Phi. Then
d_nu T^{mu nu} = (d_nu d^mu Phi) d^nu Phi + d^mu Phi (d_nu d^nu Phi) - (1/2) d^mu(d_s Phi d^s Phi).
eta is constant and partials commute, so the last term is -(d^mu d_s Phi) d^s Phi, cancelling the first. Hence
d_nu T^{mu nu} = d^mu Phi (d_nu d^nu Phi) = 0 by the wave equation.

## (b) Components
F_{0i} = -E_i/c, F_0^i = -E_i/c, F_{ij} = eps_{ijk}B_k.
F_{rs}F^{rs} = 2F_{0i}F^{0i} + F_{ij}F^{ij} = 2(B^2 - E^2/c^2), and F_{0r}F_0^r = E^2/c^2.
T_00 = mu0^{-1}[E^2/c^2 + (1/2)(B^2 - E^2/c^2)] = (1/2)(eps0 E^2 + B^2/mu0) = w, the energy density (1/(mu0 c^2) = eps0).
T_0i = mu0^{-1} F_{0j}F_i^j = -(1/(mu0 c)) E_j eps_{ijk}B_k = -(1/(mu0 c))(E x B)_i = -S_i/c (eta_{0i} = 0), S = E x B/mu0.
So T^{00} = w, T^{0i} = -T_{0i} = S_i/c.

## (b) Divergence
mu0 d_nu T^{mu nu} = F^{mu r} d_nu F^nu_r + F_{nu r} d^nu F^{mu r} - (1/2) F_{rs} d^mu F^{rs}.
First term: d_nu F^{nu r} = -d_nu F^{r nu} = -mu0 j^r, giving -mu0 F^mu_r j^r.
Second: by antisymmetry of F_{nu r},
F_{nu r} d^nu F^{mu r} = (1/2)F_{nu r}(d^nu F^{mu r} - d^r F^{mu nu}) = (1/2)F_{nu r}(d^nu F^{mu r} + d^r F^{nu mu});
Bianchi d^mu F^{r nu} + d^r F^{nu mu} + d^nu F^{mu r} = 0 turns the bracket into -d^mu F^{r nu} = d^mu F^{nu r}. So the second term is
(1/2)F_{nu r}d^mu F^{nu r}, cancelling the third. Hence d_nu T^{mu nu} = -F^mu_nu j^nu.

## (b) Time component
LHS: (1/c)dw/dt + (1/c) div S. RHS: -F^0_i j^i = -E.J/c (F^0_0 = 0). Times c:
dw/dt + div S = -E.J, Poynting's theorem: field energy in a volume falls by the outward flux of S and by the rate of work E.J done on the charges.

## Final answers
- (a) d_nu T^{mu nu} = d^mu Phi box Phi = 0.
- (b) T_00 = w = (eps0E^2 + B^2/mu0)/2; T_0i = -S_i/c (T^{0i} = S_i/c); d_nu T^{mu nu} = -F^mu_nu j^nu; mu = 0: dw/dt + div S = -E.J.

## Check output
```
(a) ok
T00=w, T0i=-S_i/c ok
sourced Maxwell eqs ok
div T = -F j ok
Poynting theorem = c*(mu=0) ok
```
Confidence: very high.
