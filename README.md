# Rotating convection in which the time-averaged heat flux does not converge

Release name: `rotating-convection-no-average-heat-flux` · version 0.1.1-candidate · author: Anonymous (Evidence Press) ·
doi:[10.5281/zenodo.25756939](https://doi.org/10.5281/zenodo.25756939) (all versions: doi:[10.5281/zenodo.25748602](https://doi.org/10.5281/zenodo.25748602)) · unrefereed: **not peer reviewed**.

How much heat passes, on average, through a warmed and rotating layer of fluid if one measures for ever? One expects a number. This paper gives an exact case in which there is none: the running average of the heat current rises and falls
for ever between two different values. Rolls of fluid in three directions replace one another in a fixed order, and each spell eventually lasts longer than the one before. One of the three carries less heat, so the average keeps being pulled. The mechanism requires no chaotic motion.

## What this release proves

The setting is the three-dimensional rotating Boussinesq equations between two plates at fixed temperatures, in a horizontally periodic cell. The excess μ of the Rayleigh number over a reference threshold is positive and extremely small, and the side lengths of the cell are tuned to μ.

- **Theorem A (heat current in a rectangle).** For rigid plates, every finite Prandtl number at least 5, every rotation coefficient between 95 and 105 and all sufficiently small μ, there is a nonempty open set of cells, and for each cell a nonempty open set of initial states, for which the running average of the heat current has
  a whole interval of limit points. The interval is wider than 6.3·10⁻⁶ μ and wider than 2% of the largest limiting part of the heat that the motion carries. It is the same at the lower plate, at the upper plate, for the volume average and for the thermal dissipation. In one example the fraction tends to about 6.04% as μ → 0.
- **Theorem B (switching).** For rigid plates, the rolls and the connections between them form an asymptotically stable set in the full phase space. For an open set of initial states the solution visits the three families in cyclic order for ever; the ratios of successive durations tend to limits above 3/2; and the exact set of limit points of the average is given for every continuous observable that does not change under horizontal translations.
- **Theorem C.** A similar result for general nearly hexagonal cells.
- **Theorem D (further cases).** Vanishing inertia, a minimum of the neutral curve, and stress-free plates. For stress-free plates there is a restriction on the rotation in rectangles, and the set of rolls attracts only states without mean horizontal motion; for other states it is stable but not attracting. The statements on the heat current hold for them too.
- **Proposition 1.1.** Beyond that restriction the cycle of rolls is unstable in the rectangle.

All Fourier modes of the cell may be present in the initial state, and no symmetry is imposed.

**The proof is computer-assisted.** Inequalities for the vertical profiles are proved in interval (ball) arithmetic by two separately written sets of programs. Both rest on the same library for this arithmetic (Arb/FLINT). The rest is written mathematics that no program checks.

## What it does not claim

- A prediction for a laboratory layer, for the climate or for turbulent convection. The regime is extremely close to the onset of motion, where the motion carries little heat compared with conduction. All percentages refer to the part of the heat that the motion carries.
- Anything about side walls, noise, or disturbances longer than the cell. Any of these may restore a well-defined average.
- Anything for a cell that stays fixed while μ → 0: the cell has to be tuned more finely as μ decreases. The explicit range μ ≤ 10⁻⁶⁰⁰ only shows that the smallness can be made effective.
- That the switching of rolls, or the failure of averages along such cycles in ordinary differential equations, is new. Both were known; Section 1.5 of the paper gives the credit.
- Anything about solutions that start far from the cycle.

## Assurance

The work is AI-assisted: the proof, the paper and the programs were developed with AI systems. It was checked by AI-assisted adversarial review. A reader with no part in the work then read the complete paper, found every theorem supported and recommended minor revision. The author made all requested changes. They include longer arguments for Proposition 1.1, Lemma 10.1 and parts of Appendix A, and they were not read by a further reader. No
human specialist has read it. **Not peer reviewed; not formally verified.** Clune's thesis of 1993, to which the switching cycle for rigid plates is credited, has not been read. Details: [ASSURANCE.md](ASSURANCE.md).

## Change since version 0.1.0-candidate

Version 0.1.0-candidate (doi:10.5281/zenodo.25748603) contains an incorrect search record. Its file RESEARCH_GATES.json lists ten phrases as search queries, dates them 29 December 2026 and names every service against each of them. None of the ten was sent to any service. They describe topics and were written when the file was compiled. The comparison with earlier work rested on other searches made on the same day.

In this version the file lists as queries only strings that were matched with a logged call that sent them, each with its time, the one service that received it and what the search returned. The other statements about searches, reading and review were compared with the logs and the review reports. These were changed. All searches for this paper were made on 29 December 2026, and lists of citing papers in Semantic Scholar were used as well. For the survey of Krupa the record now names only the parts whose reading is documented. Two standard references, Henry (1981) and Johansson (2017), were not read again for the comparison. The review made before the paper was written covered nearly hexagonal cells only; the description of the archive and CITATION.cff did not say so. The notes on limitations no longer refer to the list of searches.

The theorems, the proofs and the programs are unchanged. Every file in package/ is identical to version 0.1.0-candidate, and the text of the paper differs only in the version and the DOI.

## Repeating the programs

With Python 3.13, on macOS or Linux:

```
python3 -m venv ../env
../env/bin/pip install python-flint==0.9.0
../env/bin/python -I -B short_check.py ../short-run
../env/bin/python -B package/run.py ../full-run --workers 2
```

`short_check.py` runs fifteen of the sixteen programs in about two minutes and ends with `SHORT CHECK PASSED`. `package/run.py` runs all sixteen. That takes about 25 minutes with two processes, or 35 minutes with one, and ends with `ALL PROGRAMS PASSED`.
Both compare the output with the recorded one, and both must end with exit status 0. To check the files, run `shasum -a 256 -c SHA256SUMS` in the top folder.

## Contents

| Path | What it is |
|---|---|
| `paper/main.pdf` | The paper (46 pages) |
| `paper/main.tex`, `paper/macros.tex`, `paper/sections/`, `paper/figures/`, `paper/refs.bib`, `paper/main.bbl` | LaTeX source, figure and bibliography |
| `package/` | The two sets of programs, their recorded output, and the program that draws the figure |
| `short_check.py` | Runs fifteen of the sixteen programs again and compares the output |
| `ASSURANCE.md` | What rests on what, the review record, and what is not checked |
| `CLAIMS.json` | The claims, their scope and what is not claimed, in machine-readable form |
| `PROVENANCE.md` | How the files were made, and the changes at publication |
| `RESEARCH_GATES.json` | Comparison with earlier work, how far the main sources were read, and limitations (machine-readable) |
| `ENVIRONMENT.md`, `REPLAY_RECEIPT.md` | Environment, and runs before release |
| `AI_INDEX.md` | Guide for machine readers |
| `LICENSE`, `licences/FONTS.txt` | Licences |
| `CITATION.cff`, `.zenodo.json` | Citation and archive metadata |
| `.github/workflows/verify.yml` | Research CI: checksums and the fifteen short programs on Linux |
| `SHA256SUMS`, `package/SHA256SUMS` | SHA-256 checksums of every other file; the list of the package |

## Licence

Everything here, the programs included, is dedicated to the public domain under CC0-1.0 (`LICENSE`). The fonts embedded in the PDF keep their own
licences (`licences/FONTS.txt`). Cited works keep their own rights.

## Citation

Anonymous (2026). *Rotating convection in which the time-averaged heat flux does not converge.* Evidence Press, version 0.1.1-candidate (unrefereed). Zenodo. doi:[10.5281/zenodo.25756939](https://doi.org/10.5281/zenodo.25756939).
Repository: https://github.com/ipitchford/rotating-convection-no-average-heat-flux. Page: https://evidencepress.org/releases/rotating-convection-no-average-heat-flux/.
