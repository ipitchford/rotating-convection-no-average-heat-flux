"""Run every program, test every inequality, and compare with expected/.

Usage:  python -B run.py NEW_DIRECTORY [--workers N] [--record]

Each program tests its inequalities itself and stops with a nonzero status if
one of them cannot be proved, or if a control case that has to be refused is accepted.
run.py stops with status 1 as soon as this happens, if a final line is missing,
or if an output differs from the recorded one. --record writes the outputs
without comparing them. The number of workers concerns one program only
(second/certify.py strip).
"""
import argparse
import hashlib
import math
import os
import pathlib
import re
import subprocess
import sys
import time

here = pathlib.Path(__file__).resolve().parent

# output name, program, arguments, required text, number of refused control cases
JOBS = [
    ("first-constants", "first/constants.py", [], "PASS constants", 0),
    ("first-slip", "first/slip.py", [], "PASS", 0),
    ("first-centre", "first/centre.py", [], "PASS", 0),
    ("first-minimum", "first/minimum.py", [], "PASS", 0),
    ("first-tie", "first/tie.py", [], "PASS tie", 2),
    ("first-rectangle", "first/rectangle.py", [], "PASS rectangle", 6),
    ("first-strip", "first/strip.py", [], "PASS", 0),
    ("first-controls", "first/controls.py", [], "rejected as required: ratio", 3),
    ("second-arithmetic", "second/certify.py", ["arithmetic"], "arithmetic: ALL TESTS PASSED", 0),
    ("second-example", "second/certify.py", ["example"], "central example: ALL TESTS PASSED", 0),
    ("second-minimum", "second/certify.py", ["minimum"], "rigid minimum: ALL TESTS PASSED", 0),
    ("second-slip", "second/certify.py", ["slip", "500", "1"], "ALL TESTS PASSED", 0),
    ("second-controls", "second/certify.py", ["controls"], "damage controls: ALL REJECTED", 10),
    ("second-rectangle", "second/rect.py", ["all"], "rectangle inequalities: ALL TESTS PASSED", 0),
    ("second-rectangle-controls", "second/rect.py", ["controls"], "controls: ALL REJECTED", 6),
    ("second-strip", "second/certify.py", ["strip", "10000", "WORKERS"], "ALL TESTS PASSED", 0),
]
number = re.compile(r"[-+]?\d+\.?\d*(?:e[-+]?\d+)?")


def fail(text):
    print("FAILED:", text, flush=True)
    raise SystemExit(1)


def checksums():
    for line in (here/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        if hashlib.sha256((here/name).read_bytes()).hexdigest() != digest:
            fail("checksum of " + name)
    print("checksums agree", flush=True)


def content(text):
    """Drop versions, times and progress lines."""
    skip = ("python ", "Python, ", "wall ")
    return [line.strip() for line in text.splitlines()
            if line.strip() and not line.startswith(skip)
            and not re.fullmatch(r"\s*\d+/\d+ \d+s", line)]


def compare(name, text):
    """Words must agree; numbers must agree to a relative error of 1e-6.
    Error radii, printed after +/-, are not compared: the programs test them."""
    old = content((here/"expected"/(name+".txt")).read_text(encoding="utf-8"))
    new = content(text)
    if len(old) != len(new):
        fail(name + ": different number of lines")
    for a, b in zip(old, new):
        if a == b:
            continue
        a, b = (re.sub(r"\+/- [^\s\])]+", "", x) for x in (a, b))
        if number.sub("#", a) != number.sub("#", b):
            fail(f"{name}: '{a}' and '{b}' differ")
        for x, y in zip(number.findall(a), number.findall(b)):
            if not math.isclose(float(x), float(y), rel_tol=1e-6, abs_tol=1e-12):
                fail(f"{name}: {x} and {y} differ")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory", type=pathlib.Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    if options.workers < 1:
        fail("number of workers")
    if not options.record:
        checksums()
    target = options.directory.resolve()
    target.mkdir(parents=True)          # fails if the directory exists
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONOPTIMIZE", None)
    start = time.time()
    for name, program, arguments, final, controls in JOBS:
        arguments = [str(options.workers) if a == "WORKERS" else a for a in arguments]
        begin = time.time()
        done = subprocess.run([sys.executable, "-B", "-s", str(here/program), *arguments],
                              cwd=target, env=env, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (target/(name+".txt")).write_text(done.stdout, encoding="utf-8")
        if done.returncode != 0:
            print(done.stdout[-2000:])
            fail(name + ": exit status " + str(done.returncode))
        if final not in done.stdout:
            fail(name + ": final line missing")
        if len(re.findall(r"^rejected", done.stdout, re.I | re.M)) != controls:
            fail(name + ": number of refused control cases")
        if not options.record:
            compare(name, done.stdout)
        print(f"{name:27s} passed  {time.time()-begin:7.1f} s", flush=True)
    print(f"ALL PROGRAMS PASSED, {sum(j[4] for j in JOBS)} control cases refused, "
          f"{time.time()-start:.0f} s")


if __name__ == "__main__":
    main()
