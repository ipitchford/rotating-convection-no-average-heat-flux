"""Run package/run.py without its longest program and compare the output with package/expected.

Usage: python3 -I -B short_check.py NEW_DIRECTORY      (needs python-flint)

package/run.py runs sixteen programs. Fifteen of them take less than two minutes together. The sixteenth,
second/certify.py strip, takes 25 to 35 minutes; it proves the inequalities for rigid plates on the whole strip of
rotation coefficients a second time. The first proof of the same inequalities, first/strip.py, is among the fifteen.
This script leaves the sixteenth program out and uses run.py unchanged for all others. For the complete check use
package/run.py itself.
"""
import importlib.util
import sys
from pathlib import Path

LEFT_OUT = 'second-strip'


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    path = Path(sys.argv[1]).resolve()
    spec = importlib.util.spec_from_file_location('run', Path(__file__).resolve().parent / 'package/run.py')
    run = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(run)
    jobs = [j for j in run.JOBS if j[0] != LEFT_OUT]
    if len(run.JOBS) != 16 or len(jobs) != 15:
        sys.exit('the list of programs in package/run.py has changed')
    run.JOBS = jobs
    run.print = lambda *a, **k: None if str(a[0]).startswith('ALL PROGRAMS') else print(*a, **k)
    sys.argv = ['run.py', str(path)]
    run.main()
    print('SHORT CHECK PASSED: 15 of 16 programs; second/certify.py strip was not run', flush=True)


if __name__ == '__main__':
    main()
