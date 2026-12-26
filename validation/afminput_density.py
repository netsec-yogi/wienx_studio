#!/usr/bin/env python3
"""Largest difference between two density files of spin down, for each atom and for the plane waves.

usage: afminput_density.py EXPECTED MADE

The test of the rules of afminput that needs no second program: dstart builds the densities of both spins of an
antiferromagnetic start from the same atoms, so case.clmdn of dstart has to be what clmcopy makes of case.clmup.
The plane waves agree less well than the spheres, and that is not the rules: dstart calculates the stars up to the
first one beyond its smaller cutoff, and of two stars of the same length that the operation between the spins
exchanges it may keep one and not the other; the neutrality factor of each spin then differs in the sixth digit.
"""
import re
import sys

NUMBER = re.compile(r"[-+ ]\d\.\d{12}E[-+]\d\d")


def parts(path):
    text = open(path).read()
    head, _, waves = text.partition("NUMBER OF PW")
    atoms = re.split(r"\n\s+ATOM\s*NUMBER\s*=?", "\n" + head)[1:]
    return ([[float(x) for x in NUMBER.findall(a)] for a in atoms],
            [float(x) for line in waves.splitlines()[1:] for x in NUMBER.findall(line[18:56])])


a, aw = parts(sys.argv[1])
b, bw = parts(sys.argv[2])
out, worst = [], 0.0
for i, (x, y) in enumerate(zip(a, b)):
    d = max((abs(p - q) for p, q in zip(x, y)), default=0.0) if len(x) == len(y) else float("inf")
    worst = max(worst, d / max(map(abs, x)))
    out.append(f"atom {i + 1}: {d:.1e} of {max(map(abs, x)):.1e}")
if aw:
    d = max(abs(p - q) for p, q in zip(aw, bw)) if len(aw) == len(bw) else float("inf")
    out.append(f"plane waves: {d:.1e} of {max(map(abs, aw)):.1e}")
print(("spheres agree" if worst < 1e-9 else "SPHERES DIFFER") + " (" + "; ".join(out) + ")")
