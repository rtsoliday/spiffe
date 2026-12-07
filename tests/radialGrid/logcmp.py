#!/usr/bin/env python3
"""Compare two spiffe status logs numerically.

Lines must match textually apart from the numbers they contain; numbers must agree
to the given relative tolerance, or be smaller than the given absolute floor.
"""
import re, sys

NUM = re.compile(r"-?\d+\.\d+(?:[eE][-+]?\d+)?")
SKIP = re.compile(r"^Link date:"
                  r"|^ *(r_transition|nr_interval)\[[0-9]+\] ="
                  r"|^ +(-?[0-9][0-9.e+-]*, *)+$"
                  r"|^ *(nr|rmax) = "
                  r"|^radial grid (has|defined) "
                  r"|^  region ")

rtol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-5
afloor = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-20

def load(path):
    return [l for l in open(path) if not SKIP.search(l)]

a, b = load(sys.argv[1]), load(sys.argv[2])
if len(a) != len(b):
    print("line counts differ: %d vs %d" % (len(a), len(b)))
    sys.exit(1)

bad = 0
for i, (la, lb) in enumerate(zip(a, b), 1):
    na, nb = NUM.findall(la), NUM.findall(lb)
    if NUM.sub("#", la) != NUM.sub("#", lb) or len(na) != len(nb):
        print("line %d text differs:\n  %s  %s" % (i, la, lb)); bad += 1
        continue
    for xa, xb in zip(na, nb):
        fa, fb = float(xa), float(xb)
        if abs(fa - fb) <= afloor:
            continue
        if abs(fa - fb) > rtol * max(abs(fa), abs(fb)):
            print("line %d: %s vs %s" % (i, xa, xb)); bad += 1
            break
    if bad > 10:
        break
sys.exit(1 if bad else 0)
