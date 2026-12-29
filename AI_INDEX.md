# Guide to the package

This package contains the paper *Rotating convection in which the time-averaged heat flux does not converge* ([`paper/main.pdf`](paper/main.pdf), 46 pages; source [`paper/main.tex`](paper/main.tex))
and its programs ([`package/`](package)).

Subject: three-dimensional rotating Boussinesq equations between two plates at fixed temperatures, horizontally periodic; layer depth and thermal diffusion time as units; `τ = 2Ωd²/ν`, Prandtl number `Pr`, Rayleigh number `R = R_* + μ` with `R_* = R_c(5,τ)` the neutral value at horizontal wavenumber 5. Threshold distances `d_i = (R - R_c(|q_i|,τ))/μ` of the three waves `q_1 = q_A`, `q_2 = q_C`, `q_3 = q_B`, `q_A + q_B + q_C = 0`.

- Theorem A (rigid plates, rectangle): for all `95 ≤ τ ≤ 105`, `5 ≤ Pr < ∞`, `0 < μ ≤ μ0` (one may take `μ0 = 10^-600`) the side lengths with `0.95 < d_1 < 0.96`, `1.04 < d_2 = d_3 < 1.05` form a nonempty open set. For each such cell a nonempty open set of initial states has running averages of the heat current whose set of limit points is one compact interval `[m_-, m_+]`, the same for the volume average `1 + <wθ>`, both plate fluxes and the thermal dissipation, with `m_- > 1`, `m_+ - m_- > 6.3·10^-6 μ` and `(m_+ - m_-)/(m_+ - 1) > 0.0200`.
- Heat currents of the three rolls: `Q_2 = Q_3` in every rectangle; `Q_1 < Q_2 = Q_3` in the cells of Theorem A. If all three wavelengths agree, the three rolls carry the same heat and the average heat current converges.
- Theorem B (switching): if `0.95 ≤ d_i ≤ 1.05`, three circles of rolls and connecting orbits form a compact, asymptotically stable set; an open set of solutions visits the circles in cyclic order for ever; the ratios of successive durations tend to `p_i = s_i/e_{i+1} > 3/2`; for a continuous translation-invariant observable the limit points of the average form the union of three segments with explicit vertices.
- Theorem C (triangular cells, `0.995 < d_2 < 1.005`): the same with `4·10^-6 μ` and `0.0152`.
- Theorem D: vanishing inertia; a local minimum of the neutral curve at `τ = 100`; stress-free plates (rectangles only for `τ < τ_x = 103.936129...`; the set of rolls is asymptotically stable among fields without mean horizontal motion, and stable but not attracting for the others).
- Proposition 1.1: for stress-free plates, rectangles and `τ > τ_x` (and at `τ_x` for `1/Pr ≥ 1/50`) the set of rolls and connections is not stable.
- Example: `Pr = 10`, `τ = 100`, `d = (0.955, 1.045, 1.045)`: the fraction tends to a number between `0.0604167` and `0.0604168` as `μ → 0`.

Not claimed: a prediction for a laboratory, for climate or for turbulent convection; side walls, noise, disturbances longer than the cell; a fixed cell for all small `μ`; data far from the cycle; novelty of the switching of rolls or of non-convergent averages along such cycles in ordinary differential equations.

Assurance: AI-assisted; computer-assisted proof (interval arithmetic by two separately written sets of programs that share the library Arb/FLINT); AI-assisted adversarial review; no human specialist. A reader with no part in the work then read the complete paper, found every theorem supported and recommended minor revision. The author made all requested changes. They include longer arguments for Proposition 1.1, Lemma 10.1 and parts of Appendix A, and they were not read by a further reader. Not peer reviewed; not formally verified. Details: [ASSURANCE.md](ASSURANCE.md).

Reading record: Clune's thesis (1993) has not been read; it is credited through Krupa's survey (1997). Clune and Knobloch (1993) was read in abstract only.

Version 0.1.1-candidate (corrects the search record of 0.1.0-candidate; theorems, proofs and programs unchanged), doi:[10.5281/zenodo.25756939](https://doi.org/10.5281/zenodo.25756939) (all versions: doi:[10.5281/zenodo.25748602](https://doi.org/10.5281/zenodo.25748602)); repository
https://github.com/ipitchford/rotating-convection-no-average-heat-flux; author: Anonymous (Evidence Press).

Start with [README.md](README.md), then [ASSURANCE.md](ASSURANCE.md) and [CLAIMS.json](CLAIMS.json).

## Where each step is

| Paper | Content |
|---|---|
| [Section 1](paper/sections/01-introduction.tex) | question, theorems, limits, credit, outline |
| [Section 2](paper/sections/02-neutral.tex) | neutral waves and cubic coefficients; the inequalities |
| [Section 3](paper/sections/03-verification.tex) | proof of the inequalities in interval arithmetic |
| [Section 4](paper/sections/04-cells.tex) | admissible cells |
| [Section 5](paper/sections/05-evolution.tex) | evolution and uniform decay |
| [Section 6](paper/sections/06-reduction.tex) | the invariant graph and the reduced equations |
| [Section 7](paper/sections/07-cycle.tex) | the cycle |
| [Section 8](paper/sections/08-attraction.tex) | long visits, attraction, switching |
| [Section 9](paper/sections/09-averages.tex) | averages and the heat current |
| [Section 10](paper/sections/10-variants.tex) | further cases; instability beyond the restriction |
| [Appendix A](paper/sections/11-explicit.tex), [Appendix B](paper/sections/12-programs.tex) | explicit range of `μ`; the programs |

## Files

| File | Role |
|---|---|
| [`short_check.py`](short_check.py) | runs fifteen of the sixteen programs again and compares the output |
| [`package/README.md`](package/README.md) | which program proves which statement |
| [`package/run.py`](package/run.py) | runs all programs and compares the output with the recorded one |
| [`package/first/strip.py`](package/first/strip.py), [`package/second/certify.py`](package/second/certify.py) | the main inequalities, by two methods |
| [`package/first/rectangle.py`](package/first/rectangle.py), [`package/second/rect.py`](package/second/rect.py) | the additional modes of a rectangle, by two methods |
| [`package/figure/figure.py`](package/figure/figure.py) | draws Figure 1; not part of the proof |
| [`paper/refs.bib`](paper/refs.bib) | bibliography |
| [`PROVENANCE.md`](PROVENANCE.md), [`RESEARCH_GATES.json`](RESEARCH_GATES.json) | provenance; comparison with earlier work |
| [`ENVIRONMENT.md`](ENVIRONMENT.md), [`REPLAY_RECEIPT.md`](REPLAY_RECEIPT.md) | environment and runs |
| [`LICENSE`](LICENSE), [`licences/FONTS.txt`](licences/FONTS.txt) | CC0-1.0 for everything; font licences |
| [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) | citation and archive metadata |
| [`.github/workflows/verify.yml`](.github/workflows/verify.yml) | research CI on Linux |
| [`SHA256SUMS`](SHA256SUMS) | checksums |

## Run

`python3 -I -B short_check.py NEW_DIRECTORY` (python-flint 0.9.0) ends with `SHORT CHECK PASSED`. `python3 -B package/run.py NEW_DIRECTORY --workers 2` runs everything and ends with `ALL PROGRAMS PASSED`. The programs prove the inequalities for the vertical profiles; they do not check the analysis.
