# IB/methods/sheet-2/qx13 (blind solution)

**Convention.** For n<0, J_n=(-1)^n J_{|n|}, so j_{nk}=j_{|n|k}. The zero of J_n at 0 is not counted.

## Separation
Solve ψ_t=∇²ψ in r<1, ψ(1,θ,t)=0, ψ regular at r=0. Put ψ=R(r)Θ(θ)T(t):
T'/T = R''/R + R'/(rR) + Θ''/(r²Θ) = -λ (constant).
Then T=e^{-λt}, and Θ''/Θ must be constant; 2π-periodicity gives Θ=e^{inθ}, n∈Z. So
r²R''+rR'+(λr²-n²)R=0, R(1)=0, R regular at 0.
Multiplying (rR')'+(λr-n²/r)R=0 by R̄ and integrating (boundary terms vanish) gives
λ∫r|R|²dr = ∫(r|R'|²+n²|R|²/r)dr > 0 (it is zero only if R is constant, hence 0).
So λ is real and positive. With z=√λ r this is Bessel's equation of order n; Y_n is singular at 0, so R∝J_n(√λ r), and R(1)=0 gives √λ=j_{nk}. Superposing,

ψ=Σ_n Σ_k c_{nk} J_n(j_{nk}r) exp(inθ - j_{nk}² t).

By the completeness of e^{inθ} and, for each n, of the Sturm-Liouville eigenfunctions J_n(j_{nk}r) with weight r, any (square-integrable) ψ_0 can be matched at t=0. The solution is unique: a difference w has zero data and d/dt∫|w|²=-2∫|∇w|²≤0, so w=0.

## Coefficients
At t=0 multiply by e^{-imθ}J_m(j_{ml}r) r and integrate; ∫e^{i(n-m)θ}dθ=2πδ_{nm}, then the given integral applies:

c_{nk} = (1/(π[J_n'(j_{nk})]²)) ∫_0^{2π}∫_0^1 ψ_0(r,θ) J_n(j_{nk}r) e^{-inθ} r dr dθ, with [J_n'(j_{nk})]²=J_{n+1}(j_{nk})².

This holds for every integer n: the integrand J_nJ_n is unchanged under n→-n, as is J_n'², and [z^{-n}J_n]'=-z^{-n}J_{n+1} at a zero gives J_n'(j)=-J_{n+1}(j) for every n. For real ψ_0, c_{-n,k}=(-1)^n c̄_{nk}.

## When is ψ/ψ_0 a function of t alone?
Suppose ψ=T(t)ψ_0(r,θ), ψ_0≢0. Taking the (n,k) coefficient of both sides, c_{nk}e^{-j_{nk}²t}=T(t)c_{nk}. So T(t)=e^{-j_{nk}²t} for every (n,k) with c_{nk}≠0, i.e. all the excited modes have the same j_{nk}=j, and ψ_0 is an eigenfunction: ∇²ψ_0=-j²ψ_0, ψ_0=0 on r=1. For given n the zeros j_{n1}<j_{n2}<... are distinct, and J_m, J_n with |m|≠|n| have no common positive zero (Bourget's hypothesis, proved by Siegel; quoted). So only (±n,k) with one fixed |n| and one fixed k can occur:

**ψ_0=J_n(j_{nk}r)(A e^{inθ}+B e^{-inθ})**, equivalently J_n(j_{nk}r)(A' cos nθ+B' sin nθ), for a single n≥0 and k≥1 (for n=0: A J_0(j_{0k}r)).
Conversely each such ψ_0 gives Ψ=exp(-j_{nk}²t) wherever ψ_0≠0.

## Constant initial temperature
If ψ_0=Ψ_0, the θ-integral ∫e^{-inθ}dθ vanishes unless n=0. For n=0, [zJ_1]'=zJ_0 gives
∫_0^1 J_0(jr) r dr = j^{-2}[zJ_1(z)]_0^j = J_1(j)/j, j=j_{0k}, and J_0'=-J_1. Hence
c_{0k}=(2π Ψ_0/(π J_1(j_{0k})²))·J_1(j_{0k})/j_{0k} = **2Ψ_0/(j_{0k}J_1(j_{0k}))**,
which is non-zero for every k. So
ψ=2Ψ_0 Σ_k J_0(j_{0k}r)/(j_{0k}J_1(j_{0k})) · e^{-j_{0k}²t}.

## t→∞
Since j_{01}<j_{02}<..., the k=1 term dominates (the rest is smaller by O(e^{-(j_{02}²-j_{01}²)t})):
ψ ~ (2Ψ_0/(j_{01}J_1(j_{01}))) J_0(j_{01}r) e^{-j_{01}²t}, j_{01}≈2.405, i.e. ≈1.602Ψ_0 J_0(2.405r)e^{-5.78t}.
The temperature tends to 0, with fixed spatial shape **J_0(j_{01}r)**: axisymmetric, positive, greatest at the centre, decreasing monotonically to 0 at r=1, with no interior nodes. (For general ψ_0 the same shape appears whenever c_{01}≠0, as j_{01} is the smallest of all the j_{nk}.)

## Final results
- c_{nk}=(1/(π J_{n+1}(j_{nk})²))∫∫ψ_0 J_n(j_{nk}r)e^{-inθ} r dr dθ.
- Admissible ψ_0: a single radial mode J_n(j_{nk}r)(A cos nθ+B sin nθ); Ψ=e^{-j_{nk}²t}.
- c_{0k}=2Ψ_0/(j_{0k}J_1(j_{0k})), all others zero.
- Late-time structure ∝J_0(j_{01}r), decaying like e^{-j_{01}²t}.

Statement: no misprint. "Smallest zero" means positive zero, and j_{nk} for n<0 must be read as j_{|n|k}.

## Check output
```
reconstruction (1.1989921190897384+1.88252342390836e-17j) 1.199015827381119
t 0.05 max diff 3.1781647980011485e-06
t 0.3 max diff 1.162976435986618e-06
one-term rel. error at t=0.3 0.0005905282048583871 j01 2.404825557695773 c01 1.6019746969280468
smallest zeros n=0..3 [2.404825557695773, 3.8317059702075125, 5.135622301840683, 6.380161895923984]
OK
```

## Confidence
High. The only quoted deep fact is that Bessel functions of different orders share no positive zeros; without it the condition reads 'ψ_0 is a Dirichlet eigenfunction of the Laplacian'.
