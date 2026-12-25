# Cross-Model Audit Summary: Claude-Written IB Geometry Units

- **Auditor:** Gemini (extra-high reasoning effort) via Antigravity, cross-model to the Claude Opus 5.5 (106 units) and Claude Opus 5.6 (16 units) solvers
- **Date:** 2026-12-25 | **Seed:** `20261223` | **Sample:** 25 / 122 Tripos units (20.49%: 0 / 0 sheet, 25 / 122 Tripos)
- **Blindness:** Clean — all 25 blind reworks (`rework/<slug>.md`) and all 25 standalone pure-Python verification scripts (`rework/<slug>_check.py`, all exiting `0`) were completed and verified before opening any stored `solution.tex`, `question.tex`, `STYLE.md`, schedule PDF, or reference report. Only the single permitted question figure `tripos/IB/2016/P3/q14F/figures/inscribed-quadrilateral.png` was opened in Phase A; `private/audits/geometry-course-2026-12/` was never opened.

## Error Rates & Verdict Breakdown

| Metric | Overall (`n = 25`) | Example Sheets (`n = 0`) | Tripos (`n = 25`) |
|---|---:|---:|---:|
| **Substantive error rate** | **0 / 25 (0.0%)** | 0 / 0 (—) | 0 / 25 (0.0%) |
| **Transcription error rate** | **0 / 25 (0.0%)** | 0 / 0 (—) | 0 / 25 (0.0%) |
| **Minor issue rate** | **0 / 25 (0.0%)** | 0 / 0 (—) | 0 / 25 (0.0%) |
| **Unsure** | **0 / 25 (0.0%)** | 0 / 0 (—) | 0 / 25 (0.0%) |
| **Agree (exact results & valid argument)** | **25 / 25 (100.0%)** | 0 / 0 (—) | 25 / 25 (100.0%) |

- **Full-course review triggered?** **No** (`0 / 25` substantive errors). Every stored answer, derivation, edge-case treatment, verbatim `question.tex` transcription, and diagram (`inscribed-quadrilateral.png`, `torus-sketch.png`, `helicoid-sketch.png`) is mathematically sound and faithful to the archived exam PDFs.
- **Hard traps handled cleanly by the stored solutions:**
  - `IB/2025/P4/q11E`: caught both the missing $\alpha+\beta+\gamma<\pi$ condition and the orientation obstruction for $SL_2(\mathbb{R})$ transitivity (splitting into anticlockwise-labelled, isosceles/equal-angle, and distinct-angle cases with an explicit counterexample).
  - `IB/2022/P3/q2F`: avoided the false converse of the regular level set theorem and rigorously separated both singular regimes ($b > 0$ isolated point vs $b < 0$ double cone) when $4a^3 + 27b^2 = 0$.
  - `IB/2021/P1/q2F`: disproved universal $f^{-1}(0)$ representation via closedness + the open unit disc, avoiding the orientability pitfall when $Df \ne 0$ is not required.
  - `IB/2016/P3/q14F`: selected the unique cross-ratio convention satisfying all assertions of part (c) and explained why the alternative convention fails.
  - `IB/2025/P3/q2E`: explicitly caught that $g^2 = I$ has no solutions $g \ne \pm I$ in $SL_2(\mathbb{R})$.
  - `IB/2003/P3/q14F`: proved $\operatorname{Stab}_G(\Delta) = \{I\}$ across all four families (including $(2,2,n)$ and $(2,3,3)$) and gave a complete Voronoi-cell convexity and flag-counting proof for the $(2,3,5)$ dodecahedron.
  - `IB/2022/P2/q11F`, `IB/2004/P3/q15G`, `IB/2005/P2/q12A`, `IB/2009/P2/q12G`, `IB/2009/P4/q12G`, `IB/2010/P4/q15F`, `IB/2023/P2/q11F`: all edge cases (surjective half-catenoid domain, non-circular $c_\lambda = O(\lambda)$, energy normalisation without $\frac12$ and weak monotonicity, finite $p,q \in \mathbb{C}$ in 2009/P2/q12G(i), Cartesian Euler–Lagrange avoiding $r=0$, differentiating $\nabla f(\gamma(t))=0$) were handled rigorously.

## Questions Needing Attention (Ordered by Severity)

### 1. Substantive, Transcription, Minor, and Unsure Issues
- **None** (`0 / 25` across all four categories). No stored solutions require mathematical repair.

### 2. Style, Schedule & Polish Observations (for an optional later style pass)

- **Schedule context:** `private/raw/schedules/schedules-2025-26.pdf` omits IB Geometry altogether (transition year between the 2024–25 24-lecture Lent Geometry course in `schedules-2024-25.pdf` p. 17 and the reinstated 2026–27 12-lecture Easter course in `schedules-fetched-2026-11-20.pdf` p. 19). Against the 2024–25 schedule under which these papers were set, all 25 solutions are essentially on-schedule:
  - **`IB/2023/P2/q11F`** *(low style)*: applies the Inverse Function Theorem directly to $\pi : \Sigma \to P$ between surfaces (Part II Differential Geometry phrasing) rather than to $\pi \circ \tau$ on $\mathbb{R}^2$ in a local chart (as `IB/2009/P4/q12G` does).
  - **`IB/2022/P2/q11F`** (and parenthetically `IB/2019/P2/q14E`): invokes Gauss's *Theorema Egregium*, starred on the 2024–25 schedule though directly prompted by `2022/P2/q11F`.
  - *(Curriculum note)*: 9 of the 25 units (`2019/P2/q14E`, `2021/P1/q2F`, `2022/P2/q11F`, `2018/P4/q15G`, `2015/P2/q14F`, `2020/P1/q2E`, `2009/P4/q12G`, `2023/P2/q11F`, `2022/P3/q2F`) cover embedded-surface / Gauss-map topics excluded from the 2026–27 12-lecture IB Geometry schedule.
- **Mildly compressed routine calculations:** `IB/2020/P1/q2E` skips displaying $\sigma_u, \sigma_v, n_u, n_v$ before $\sigma_u\times\sigma_v=(2+\cos v)n$ and $n_u\times n_v=\cos v\,n$; `IB/2003/P3/q4F` omits the 1-line check that $s_u$ is orthogonal/involutory of det $-1$; `IB/2009/P2/q12G` cites conformality of $\pi$ without a 2-line metric check; `IB/2023/P2/q11F` prints $E,F,G$ and $L,M,N$ separately rather than assembled $I, II$; `IB/2003/P3/q14F` leaves $n \ge 3$ implicit.
- **Notation & `templates/STYLE.md` drift:** Zero American spellings, zero `\textbf` headings, and 100% part-label alignment across all 25 units. Minor polish items: `IB/2009/P2/q12G` mixes $(x,y,z)$ with $\{x_3=0\}$ and $\{x_2=0\}$; `IB/2006/P3/q12H` writes `\C_\infty` where the question prints `\mathbf C_\infty`; `\dd` appears in 2 units vs plain `d` in 23; area notation varies (`\operatorname{area}`, `\operatorname{Area}`, `|\Delta|`); minor hyphenation drift (`nonempty` in `2015/P2/q14F`, `end point(s)` in `2016/P2/q14F` and `2025/P4/q11E`); and `2003/P3/q14F` / `2025/P4/q11E` are longer than timed scripts due to thorough proofs of hard subtleties.
