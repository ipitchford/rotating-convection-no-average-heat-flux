# Programs for "Rotating convection in which the time-averaged heat flux does not converge"

The programs prove the numerical inequalities used in the paper. There are two
sets, written separately and with different methods. They share no code. Both
rest on the ball arithmetic of the same library, Arb/FLINT, through
python-flint, so an error in that library could affect both. The programs do
not check the analysis in the paper.

## Running

Python 3.13.5 with the version of python-flint in `requirements.txt`:

    python -m venv env
    env/bin/pip install python-flint==0.9.0
    env/bin/python -B run.py NEW_DIRECTORY

`run.py` checks the files against `SHA256SUMS`, runs everything, and compares
the output with `expected/`. It ends with `ALL PROGRAMS PASSED` and exit status
0, or with `FAILED` and exit status 1.

The run takes about 35 minutes on one core of an Apple M-series computer.
Almost all of this is `second/certify.py strip`; everything else takes less
than two minutes. `--workers 2` divides that program among two processes
(about 25 minutes). Memory use is below 100 MB for each process.

## Which program proves what

Numbers refer to the paper.

| Statement | `first/` | `second/` |
|---|---|---|
| Table 1, row 1, and (2.14): rigid plates, k = 5, all rotation coefficients 95 to 105, all Prandtl numbers from 5 | `strip.py` | `certify.py strip 10000 N` |
| Table 1, row 2, and (2.14): rigid plates at the minimum, rotation 100 | `minimum.py`, `shooting.py` | `certify.py minimum` |
| Table 1, row 3, (2.14) and b + c > 2.8: stress-free plates | `slip.py` | `certify.py slip 500 1` |
| Last statement of Proposition 2.4 | `strip.py`, `centre.py` | `certify.py example` |
| Proposition 2.5: thresholds of the additional modes | `rectangle.py` | `rect.py all` |
| Table 2, rectangular cell | `centre.py`, `shooting.py` | `rect.py all` |
| Table 2, triangular cell | `centre.py`, `shooting.py` | `certify.py example` |
| (10.4) | `tie.py` | `rect.py all` |
| Elementary comparisons in Sections 2 to 10 and Appendix A | `constants.py`, `rectangle.py` | `certify.py arithmetic`, `rect.py all` (in part) |

Methods: `strip.py` bounds the residuals of polynomial trial functions
(Section 3.1); `shooting.py` uses Taylor series with bounded tails (3.2);
`slip.py` and `tie.py` use closed formulas (3.3); `rectangle.py` uses signs of
a boundary determinant (3.4); `second/` uses the exact exponents of the
differential equations (3.5).

Both sets test the bounds stated in the paper. The second set does not repeat the
residual bounds of the first method or all elementary comparisons.

The tests use ball arithmetic or exact rational arithmetic. Floating point also
guides pivot selection and initial guesses, and it appears in diagnostic output.
The ranges printed at the end of `certify.py strip` are sharper than the bounds
tested. The paper quotes them, rounded, as a summary of the recorded run. They are
not tested separately and are not used in the proof. `run.py` compares printed
numbers with the recorded ones to a relative error of 1e-6 and ignores printed
error radii; the inequalities are tested inside the programs.

## Control cases

Tests that cannot fail prove nothing. The programs are therefore also applied
to 27 cases in which a statement is false, data have been changed on purpose, or
an enclosure is deliberately too coarse. Each has to be refused. A refusal means
that the program did not prove the statement; for an enclosure that is too coarse
it does not mean that the inequality is false. The cases are 3 in
`first/controls.py`, 6 in `first/rectangle.py`, 2 in `first/tie.py`, 10 in
`certify.py controls` and 6 in `rect.py controls`. `run.py` counts them. All tests are explicit comparisons that raise an error.
No `assert` statement is used, so the option `-O` has no effect on them.

## Figure

`figure/figure.py` draws Figure 1 in floating-point arithmetic. It needs numpy,
scipy and matplotlib, is not part of the proof, and is not run by `run.py`.

## Licence

Text, programs and data are released under CC0 1.0; see `LICENSE`.
