# Whole-Course Cross-Model Audit Summary: IB Complex Methods

- **Auditor:** Gemini 4 via Antigravity (high-effort reasoning), cross-model to the Codex (GPT) solver
- **Date:** 2026-12-06 | **Seed:** `20261205` | **Sample:** 29 / 140 `ai-draft` units (20.7%: 1 / 1 sheet, 28 / 139 Tripos; includes shared IB Complex Analysis / Complex Methods Tripos questions)
- **Blindness:** Clean — all 29 blind reworks (`rework/<slug>.md`), all 29 dependency-free Python 3 verification scripts (`rework/<slug>_check.py`, all passing exit code `0`), and all 29 visual 200-DPI PDF transcription checks were completed and frozen before opening any stored `solution.tex`, metadata, or prior audit file.

## Error Rates & Verdict Breakdown

| Metric | Overall (`n = 29`) | Example Sheets (`n = 1`) | Tripos (`n = 28`) |
|---|---:|---:|---:|
| **Substantive error rate** | **0 / 29 (0.0%)** | 0 / 1 (0.0%) | 0 / 28 (0.0%) |
| **Transcription error rate** | **0 / 29 (0.0%)** | 0 / 1 (0.0%) | 0 / 28 (0.0%) |
| **Minor issue rate** | **8 / 29 (27.6%)** | 0 / 1 (0.0%) | 8 / 28 (28.6%) |
| **Unsure** | **0 / 29 (0.0%)** | 0 / 1 (0.0%) | 0 / 28 (0.0%) |
| **Agree (exact results & valid argument)** | **21 / 29 (72.4%)** | 1 / 1 (100.0%) | 20 / 28 (71.4%) |

- **Full-course review triggered?** **No** (`0 / 29` substantive errors). Mathematical accuracy across all 29 sampled units is spotless: every residue, contour orientation, branch cut, conformal bijection, Laurent expansion, Laplace/Fourier inversion, edge case (including classic traps: all five boundary values $t \in \{0, \pm 1, \pm 2\}$ in `2003/P4/q13E`, branch constant $-3\pi$ in `2008/P4/q15C`, real $1 < p \le 2$ branch choice in `2026/P3/q3C`, principal-branch jump avoidance in `2012/P1/q2A`, $\arctan(u/v)$ jump avoidance in `2019/P3/q4D`, branch gluing/inversion sign in `2020/P1/q12G`, implicit $a > 0$ in `2009/P4/q15D`, and $a \to 0$ limit in `2001/P4/q17F`), and the 1 stored solution diagram (`tripos/IB/2003/P4/q13E/figures/polynomial-image.png`) verified accurately.

## Questions Needing Attention (Ordered by Severity)

All 8 `minor` units have exact mathematical results; verbatim quotes from `solution.tex` and validated drop-in restricted-LaTeX replacements are in `report.yaml`.

### 1. Minor Justification / Hypothesis / Bookwork Issues (8 Tripos units)

1. **`IB/2021/P4/q12B`** *(minor — false hypothesis in derivative rule)*: Misstates the hypothesis for $\widehat{f'}(s) = s\widehat{f}(s) - f(0^+)$ as *"piecewise smoothness"* without requiring continuity of $f$ on $(0, \infty)$ (falsified by e.g. $f(t) = H(t-1)$), and omits the requested integration-by-parts derivation.
2. **`IB/2003/P4/q13E`** *(minor — restricted Residue Theorem + equationless Part (a))*: Parts (b)–(d) and `figures/polynomial-image.png` are completely exact, but Part (a) restricts Cauchy's residue theorem to meromorphic functions/poles (excluding isolated essential singularities), omits $f \not\equiv 0$ in the Argument Principle, and skips the winding-number definition, symbolic theorem statements, $f'/f = m/(z-a) + h'/h$, and chain-rule substitution.
3. **`IB/2019/P1/q13F`** *(minor — skipped requested derivations and double-pole derivative)*: Asserts $\operatorname{Res}_a f = g^{(k-1)}(a)/(k-1)!$ without the requested Taylor/Laurent derivation, omits parametrisation/concavity/integral evaluation in Jordan's lemma, and omits defining $\Gamma_R$, citing Cauchy's residue theorem, and showing the derivative of $e^{iz}z^3/(z+i)^2$ at $z = i$.
4. **`IB/2008/P1/q3C`** *(minor — omits core justification in bookwork "show that")*: 4-sentence unlabelled paragraph omits `(a)`/`(b)` labels, omits the two-curve setup in (a), and in (b) never introduces $(x,y)$, $(u,v)$, Jacobian $u_x v_y - u_y v_x$, Cauchy–Riemann equations, or $f(z+h) = f(z) + f'(z)h + o(|h|)$, merely asserting *"This is the real derivative"*.
5. **`IB/2017/P3/q4A`** *(minor — skips entire partial-fraction derivation on a "show that")*: All four rational coefficients ($\frac{37}{72}, -\frac{17}{32}, \frac{5}{288}, \frac{1}{24}$) are printed in the prompt, yet `solution.tex` asserts the partial-fraction decomposition with zero calculation (especially the repeated-pole coefficient $\frac{5}{288}$), restricts to *"real $s > 3$"* instead of $\operatorname{Re} s > 3$, and asserts uniqueness without checking exponential order.
6. **`IB/2004/P4/q4E`** *(minor — domain/branch gap + unchecked Identity Theorem hypotheses)*: Asserts principal $\log$ is analytic only on the right half-plane (without proof or defining $-\pi < \arg z < \pi$ or analyticity on $D'$), then invokes it on all of $D'$ in (iii) with unverified limits $\pm i\sqrt{r}$; omits checking $D \subseteq D'$ and openness/connectedness of $D'$ in (ii); drops `(i)`/`(ii)`/`(iii)` labels.
7. **`IB/2002/P4/q17B`** *(minor — over-compressed Section II "show that" proof)*: Part (a) skips $|e^{i\lambda z}| = e^{-\lambda R\sin\theta}$, reflection symmetry, exponential integration, and even the concluding limit $\to 0$; Part (b) omits naming Cauchy's theorem, computing $\int_{-\Gamma_r} dz/z = -i\pi$, writing the assembled contour equation, and taking $r \to 0^+$ before $R \to \infty$.
8. **`IB/2004/P2/q16A`** *(minor — omits $\varepsilon$–$\delta$ limit step and imprecise domain conclusion)*: Standalone Cauchy-theorem bookwork proof omits $0 < |h| < 1 - |z|$ and the explicit $\varepsilon$–$\delta$ / integral-modulus justification for $\int_0^1 (f(z+th) - f(z))\,dt \to 0$, and states *"$g$ is complex differentiable everywhere"* instead of *"everywhere in $\Omega$"*.

### 2. Minor `question.tex` Typography Notes & Style Observations (for a later pass)

- **Non-substantive `question.tex` markup quirks (2 units — mathematically exact and pass `tex_subset.render()`):**
  - `IB/2001/P4/q8F` line 7: trailing `\cdot` instead of full stop `.` at the end of the displayed equation.
  - `IB/2007/P1/q13F` line 9: hint opens with plain `[` outside `\emph{...}` and closes with math-mode `.\bigr]$}` inside `\emph{...}`.
- **Off-schedule phrasing / cross-course method:** `IB/2009/P2/q14D` uses Riemann-sphere local-coordinate phrasing without checks; `IB/2018/P4/q14A` solves part (b) via an IB Methods Green's function instead of the hinted variation of parameters; `IB/2019/P3/q4D` uses *"boundary traces"*.
- **Recurring `templates/STYLE.md` drift:** Missing part labels (5 units: `2008/P1/q3C`, `2003/P4/q13E`, `2002/P1/q16B`, `2004/P4/q4E`, `2002/P4/q17B`); American spellings `disk`/`counterclockwise`/`parameterization` (5 units) and unhyphenated `nonzero`/`nonpositive`/`noninteger` (10 units); Fraktur `\Re`/`\Im` instead of `\operatorname{Re}`/`\operatorname{Im}` (6 units); uncollected overlapping sums in `2019/P1/q2F` ($A_1$); conflicting symbol reuse in `2019/P1/q13F`; unused intermediate map retained in `2007/P2/q14F`.
