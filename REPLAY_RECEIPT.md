# Replay receipt

All runs were made by the producer. They concern the programs in `package/` and are not an independent reproduction. No program checks the analysis in the paper.

| Run | System | Result |
|---|---|---|
| The run whose output is stored in `package/expected/`, all sixteen programs | macOS, arm64, Python 3.13.5, python-flint 0.9.0, FLINT 3.6.0 | stored output |
| The fifteen short programs, during the review of the paper | macOS, arm64, Python 3.14.7, python-flint 0.9.0, FLINT 3.6.0 | output agreed |
| `package/run.py`, all sixteen programs, on the final files of `package/`, which are shipped unchanged | macOS, arm64, Python 3.13.5, python-flint 0.9.0, FLINT 3.6.0 | 2026-12-29, 17 minutes with two processes: all passed, 27 control cases refused, output agreed |
| `short_check.py`, fifteen programs, on the files unpacked from the ZIP of version 0.1.0-candidate, in which `package/` and `short_check.py` are identical to the files here | the same | made before that version was published; the result is in its release notes on GitHub |
| Digests and `short_check.py` (fifteen programs, without `second/certify.py strip`) by the research CI | Linux, x86-64, CPython 3.13, python-flint 0.9.0 | on every push |
