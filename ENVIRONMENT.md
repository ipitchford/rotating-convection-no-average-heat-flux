# Environment

- The programs that belong to the proof need Python and python-flint, which contains the ball arithmetic of Arb/FLINT. The recorded output was made with Python 3.13.5, python-flint 0.9.0 and FLINT 3.6.0 on macOS (arm64).
- `package/figure/figure.py` draws Figure 1. It also needs NumPy, SciPy and Matplotlib (versions in `package/requirements.txt`), and it is not part of the proof.
- Time on an Apple M-series computer: `short_check.py` about two minutes; `package/run.py` about 35 minutes with one process and 25 minutes with `--workers 2`. Memory: below 100 MB for each process. No network access is needed after the package is installed. This is not a locked container.

## Comparison of output

Each program tests its inequalities itself, between balls, and stops with an error if one of them is not proved. The comparison with the recorded output is an additional check: words must agree, and printed numbers must agree to a relative difference of 1e-6. Printed radii, versions and times are not compared.
